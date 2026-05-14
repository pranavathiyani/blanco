"""Hypergeometric neighborhood enrichment — baseline method.

For each label L, for each candidate protein P (non-seed), compute the
hypergeometric p-value for "P's neighborhood is enriched in L-seeds." We
convert -log10(q) into a [0,1] score so the output shape matches RWR and
the annotation layer can treat methods interchangeably.

This is intentionally cruder than RWR — it's the baseline that justifies
why we use propagation in the paper. We don't optimize it.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from blanco.network import Network

logger = logging.getLogger(__name__)


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg q-values for a 1D array of p-values."""
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * n / (np.arange(1, n + 1))
    # Enforce monotonicity from the high end
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty_like(q)
    out[order] = q
    return out


def propagate(
    network: Network,
    seeds: dict[str, set[str]],
    *,
    q_threshold: float = 0.05,
    **kwargs,
) -> dict[str, dict[str, float]]:
    """Hypergeometric neighborhood enrichment.

    For each protein P and term L, ask whether P's neighborhood is enriched
    in L-seeds against the background = all annotated proteins.
    Score = clipped(-log10(q_value)) / 10, so q=1e-10 -> score=1.0.
    """
    g = network.graph

    # Background = all proteins carrying any annotation
    background = set(seeds.keys()) & set(g.nodes())
    N = len(background)
    if N == 0:
        return {}

    # Invert seeds: term -> set of seed proteins
    term_members: dict[str, set[str]] = {}
    for protein, terms in seeds.items():
        if protein not in background:
            continue
        for t in terms:
            term_members.setdefault(t, set()).add(protein)

    results: dict[str, dict[str, float]] = {}

    # For each protein, neighborhood is fixed -> reuse across terms
    neighborhoods: dict[str, set[str]] = {}
    for p in g.nodes():
        neighborhoods[p] = set(g.neighbors(p)) & background

    for term, members in term_members.items():
        M = len(members)
        if M == 0:
            continue
        # Collect (protein, p_value) for non-seeds
        candidates = [p for p in g.nodes() if p not in members and p in background]
        if not candidates:
            results[term] = {}
            continue
        pvals = np.empty(len(candidates), dtype=np.float64)
        ks = np.empty(len(candidates), dtype=np.int64)
        Ks = np.empty(len(candidates), dtype=np.int64)
        for idx, p in enumerate(candidates):
            nbh = neighborhoods[p]
            K = len(nbh)
            k = len(nbh & members)
            Ks[idx] = K
            ks[idx] = k
            if K == 0 or k == 0:
                pvals[idx] = 1.0
            else:
                pvals[idx] = hypergeom.sf(k - 1, N, M, K)
        qvals = _bh_fdr(pvals)
        # Score: -log10(q) clipped to [0, 10], then normalized to [0, 1]
        scores = np.clip(-np.log10(np.clip(qvals, 1e-10, 1.0)), 0, 10) / 10.0
        term_results: dict[str, float] = {}
        for p, q, s in zip(candidates, qvals, scores):
            if q > q_threshold:
                continue
            term_results[p] = float(s)
        results[term] = term_results

    logger.info("Hypergeometric: scored %d terms", len(results))
    return results
