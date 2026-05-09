"""
BLANCO core — bidirectional ARO ↔ GO label propagation over a STRING network.

v0.1 assumptions (must be validated before running on real data):
- STRING K. pneumoniae PPI provides the graph (taxid 573 or strain-specific).
- ARO terms come from CARD RGI output for the same proteome.
- GO terms come from UniProt GOA for the same proteome.
- Label propagation uses STRING combined_score as edge weight, normalized to [0,1].

Not implemented yet — this is a skeleton to anchor the API.
"""

from dataclasses import dataclass


@dataclass
class GeneAnnotation:
    gene_id: str
    aro_terms: set[str]
    go_terms: set[str]
    aro_source: str  # "observed" or "propagated"
    go_source: str   # "observed" or "propagated"
    confidence: float  # propagation score, 1.0 if observed


def load_string_network(path: str):
    """Load STRING PPI flat file into a weighted graph. NOT IMPLEMENTED."""
    raise NotImplementedError


def load_observed_annotations(card_rgi_path: str, goa_path: str):
    """Load seed ARO terms from CARD RGI and seed GO terms from UniProt GOA. NOT IMPLEMENTED."""
    raise NotImplementedError


def propagate(graph, observed: dict[str, GeneAnnotation], n_iter: int = 10):
    """
    Bidirectional label propagation.
    For each unannotated node, aggregate neighbor labels weighted by edge score.
    Run for both ARO and GO independently in v0.1.
    NOT IMPLEMENTED.
    """
    raise NotImplementedError


if __name__ == "__main__":
    print("BLANCO v0.1 — skeleton only. See README.md for status.")
