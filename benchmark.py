"""Validation harness for BLANCO.

Two benchmarks:

1. Leave-one-out GO recovery on E. coli.
   For each protein P with >=1 observed GO term, hide P's GO terms from
   the seed set. Run the chosen method. Score P's hidden terms by their
   predicted scores. Aggregate precision@k, recall@k, MRR across proteins.

2. Regulon recovery (positive controls).
   Known E. coli stress/efflux regulons (marRAB, soxRS, acrAB-tolC). Seed
   the method with one regulon member's annotations and check whether
   peers in the regulon land in top predicted positions.

Both call into methods.METHODS so 'rwr' and 'hypergeometric' are evaluated
on identical footing. `benchmark.compare()` runs both and emits the
paper's head-to-head table.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from blanco import inputs, methods, network

logger = logging.getLogger(__name__)


POSITIVE_CONTROLS: dict[str, list[str]] = {
    "marRAB": ["marA", "marB", "marR"],
    "soxRS": ["soxR", "soxS"],
    "acrAB-tolC": ["acrA", "acrB", "tolC", "acrR"],
}


@dataclass
class LooMetrics:
    method: str
    species: str
    n_proteins: int
    precision_at_5: float
    recall_at_10: float
    mrr: float
    per_protein: pd.DataFrame


def _rank_of(target: str, ranked: list[str]) -> int | None:
    """Return 1-indexed rank of target in ranked list, or None if absent."""
    try:
        return ranked.index(target) + 1
    except ValueError:
        return None


def leave_one_out(
    species: str = "ecoli",
    *,
    method: str = "rwr",
    aro_source: str = "card",
    rgi_path: Path | None = None,
    card_aro_index: Path | None = None,
    goa_path: Path | None = None,
    evidence: str = "experimental",
    min_combined_score: int = 700,
    channels: tuple[str, ...] | None = None,
    k_precision: int = 5,
    k_recall: int = 10,
    max_proteins: int | None = None,
    **method_kwargs,
) -> LooMetrics:
    """LOO GO recovery for the chosen method."""
    seeds = inputs.build_seeds(
        species, aro_source=aro_source, rgi_path=rgi_path,
        card_aro_index=card_aro_index, goa_path=goa_path, evidence=evidence,
    )
    net = network.build(species, min_combined_score=min_combined_score, channels=channels)
    method_fn = methods.get(method)

    proteins_with_go = [p for p, terms in seeds.go.items() if terms and net.node_index(p) is not None]
    if max_proteins:
        proteins_with_go = proteins_with_go[:max_proteins]
    if not proteins_with_go:
        raise RuntimeError("No GO-annotated proteins in the graph; nothing to evaluate.")

    rows = []
    for p in proteins_with_go:
        held_out = seeds.go[p]
        # Build a deep-ish copy with p's GO terms removed (other proteins keep theirs)
        modified_go = {q: terms for q, terms in seeds.go.items() if q != p}
        # Re-run propagation on the modified seed set
        scores = method_fn(net, modified_go, **method_kwargs)

        # Collect p's predicted GO scores across all terms
        pred: dict[str, float] = {}
        for term, prot_scores in scores.items():
            s = prot_scores.get(p)
            if s is not None and s > 0:
                pred[term] = s
        ranked_terms = sorted(pred, key=lambda t: pred[t], reverse=True)

        recovered_ranks: list[int] = []
        for ho in held_out:
            r = _rank_of(ho, ranked_terms)
            if r is not None:
                recovered_ranks.append(r)

        n_held = len(held_out)
        top_k_pred = set(ranked_terms[:k_precision])
        prec5 = len(top_k_pred & held_out) / k_precision if k_precision > 0 else 0.0
        top_r = set(ranked_terms[:k_recall])
        rec10 = len(top_r & held_out) / n_held if n_held > 0 else 0.0
        mrr = (1.0 / min(recovered_ranks)) if recovered_ranks else 0.0
        rows.append({
            "protein": p,
            "n_held_out": n_held,
            "n_recovered": len(recovered_ranks),
            "precision@5": prec5,
            "recall@10": rec10,
            "mrr": mrr,
        })

    per_protein = pd.DataFrame(rows)
    return LooMetrics(
        method=method,
        species=species,
        n_proteins=len(per_protein),
        precision_at_5=per_protein["precision@5"].mean(),
        recall_at_10=per_protein["recall@10"].mean(),
        mrr=per_protein["mrr"].mean(),
        per_protein=per_protein,
    )


def compare(
    species: str = "ecoli",
    *,
    methods_to_compare: tuple[str, ...] = ("rwr", "hypergeometric"),
    **kwargs,
) -> pd.DataFrame:
    """Head-to-head LOO table. Returns a DataFrame for the paper."""
    rows = []
    for m in methods_to_compare:
        try:
            metrics = leave_one_out(species, method=m, **kwargs)
            rows.append({
                "method": m,
                "n_proteins": metrics.n_proteins,
                "precision@5": metrics.precision_at_5,
                "recall@10": metrics.recall_at_10,
                "mrr": metrics.mrr,
            })
        except Exception as exc:
            logger.error("Method %s failed: %s", m, exc)
            rows.append({"method": m, "error": str(exc)})
    return pd.DataFrame(rows)


def regulon_recovery(
    regulon: str,
    species: str = "ecoli",
    *,
    method: str = "rwr",
    **kwargs,
) -> pd.DataFrame:
    """STUB. Seed with one member, check coverage of the rest.

    Implementation pending mapping of regulon member gene names (marA, etc.)
    to STRING protein IDs — handled via the aliases table.
    """
    if regulon not in POSITIVE_CONTROLS:
        raise KeyError(f"Unknown regulon {regulon!r}. Known: {sorted(POSITIVE_CONTROLS)}")
    raise NotImplementedError("Regulon recovery pending mapping helper.")
