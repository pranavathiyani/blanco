"""STRING PPI graph construction.

Loads the species-level STRING `protein.links.full` file as both a NetworkX
graph (for inspection/traversal) and a scipy sparse adjacency matrix (for RWR).

Returns a `Network` object holding both views plus the protein-id index that
maps STRING IDs <-> matrix row/column positions. The methods layer uses the
sparse view; the benchmark and notebook layers use the NetworkX view.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import scipy.sparse as sp

from blanco import data

logger = logging.getLogger(__name__)

ALL_CHANNELS = (
    "neighborhood",
    "fusion",
    "cooccurence",
    "coexpression",
    "experimental",
    "database",
    "textmining",
)


@dataclass
class Network:
    """Bundle: NetworkX graph + sparse adjacency + protein index."""

    graph: nx.Graph
    adjacency: sp.csr_matrix      # symmetric, normalized to [0, 1]
    proteins: list[str]            # row/col order
    index: dict[str, int]          # protein_id -> matrix row

    def node_index(self, protein_id: str) -> int | None:
        return self.index.get(protein_id)

    @property
    def n(self) -> int:
        return len(self.proteins)


def load_links(
    species: str,
    *,
    min_combined_score: int = 700,
    channels: tuple[str, ...] | None = None,
) -> pd.DataFrame:
    """Load filtered STRING links as a DataFrame of edges."""
    path = data.sources_for(species)["string_links"].local_path(data.cache_dir())
    if not path.exists():
        raise FileNotFoundError(f"{path} missing. Run `blanco fetch --species {species}` first.")
    with data.open_gz(path) as fh:
        df = pd.read_csv(fh, sep=" ")
    df = df[df["combined_score"] >= min_combined_score]
    if channels is not None:
        unknown = set(channels) - set(ALL_CHANNELS)
        if unknown:
            raise ValueError(f"Unknown STRING channels: {sorted(unknown)}")
        cols: list[str] = []
        for ch in channels:
            cols.append(ch)
            transferred = f"{ch}_transferred"
            if transferred in df.columns:
                cols.append(transferred)
        df = df[df[cols].max(axis=1) >= min_combined_score]
    return df.reset_index(drop=True)


def build(
    species: str,
    *,
    min_combined_score: int = 700,
    channels: tuple[str, ...] | None = None,
) -> Network:
    """Build a Network (graph + sparse adjacency + index) for one species."""
    edges = load_links(species, min_combined_score=min_combined_score, channels=channels)

    # Index proteins
    proteins = sorted(set(edges["protein1"]).union(edges["protein2"]))
    index = {p: i for i, p in enumerate(proteins)}
    n = len(proteins)

    # NetworkX view
    g = nx.Graph()
    g.add_nodes_from(proteins)
    g.add_weighted_edges_from(
        edges[["protein1", "protein2", "combined_score"]].itertuples(index=False, name=None)
    )

    # Sparse adjacency, weight normalized to [0,1]
    rows = edges["protein1"].map(index).to_numpy()
    cols = edges["protein2"].map(index).to_numpy()
    weights = edges["combined_score"].to_numpy(dtype=np.float64) / 1000.0
    # Symmetrize
    data_arr = np.concatenate([weights, weights])
    row_idx = np.concatenate([rows, cols])
    col_idx = np.concatenate([cols, rows])
    adjacency = sp.csr_matrix((data_arr, (row_idx, col_idx)), shape=(n, n))

    logger.info(
        "Built STRING graph for %s: %d nodes, %d edges (min_score=%d, channels=%s)",
        species, n, g.number_of_edges(), min_combined_score, channels or "all",
    )
    return Network(graph=g, adjacency=adjacency, proteins=proteins, index=index)
