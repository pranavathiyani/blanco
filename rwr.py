"""Random Walk with Restart (RWR) over the STRING PPI graph.

For each label L with seed set S_L (proteins observed to carry L), compute
the stationary distribution of a walker that:
    - starts uniformly at seeds in S_L,
    - with probability (1-alpha), steps to a column-stochastic neighbor,
    - with probability alpha, restarts to the seed distribution.

Solved iteratively to convergence (faster than closed-form for sparse graphs
when only a subset of labels is queried). Returns score in [0, 1] per node
per label.

References
----------
- Köhler et al. (2008) "Walking the interactome for prioritization of
  candidate disease genes." AJHG.
- Many AMR-network papers since (e.g. DIAMOnD, network-based GWAS).
"""

from __future__ import annotations

import logging

import numpy as np
import scipy.sparse as sp

from blanco.network import Network

logger = logging.getLogger(__name__)


def _column_stochastic(adjacency: sp.csr_matrix) -> sp.csr_matrix:
    """Return a column-stochastic transition matrix. Isolated nodes -> uniform."""
    col_sums = np.asarray(adjacency.sum(axis=0)).flatten()
    # Avoid division by zero; isolated columns get uniform self-loop probability
    inv = np.zeros_like(col_sums)
    nonzero = col_sums > 0
    inv[nonzero] = 1.0 / col_sums[nonzero]
    d_inv = sp.diags(inv)
    return adjacency @ d_inv


def _rwr_one_label(
    transition: sp.csr_matrix,
    seed_vec: np.ndarray,
    *,
    alpha: float,
    tol: float,
    max_iter: int,
) -> np.ndarray:
    """Iterative RWR for one label's seed distribution. Returns score per node."""
    p = seed_vec.copy()
    restart = alpha * seed_vec
    for it in range(max_iter):
        p_new = (1.0 - alpha) * (transition @ p) + restart
        delta = np.abs(p_new - p).sum()
        p = p_new
        if delta < tol:
            logger.debug("RWR converged in %d iterations (delta=%.2e)", it + 1, delta)
            break
    else:
        logger.warning("RWR hit max_iter=%d (delta=%.2e)", max_iter, delta)
    return p


def propagate(
    network: Network,
    seeds: dict[str, set[str]],
    *,
    alpha: float = 0.3,
    tol: float = 1e-8,
    max_iter: int = 100,
    score_floor: float = 0.0,
) -> dict[str, dict[str, float]]:
    """Run RWR for every term across the network.

    Parameters
    ----------
    network : Network
        Sparse adjacency + protein index.
    seeds : dict[protein_id, set[term_id]]
        Observed annotations.
    alpha : float
        Restart probability. 0.3 is a common default; 0.5 emphasizes locality.
    tol : float
        L1 convergence tolerance.
    max_iter : int
        Iteration cap.
    score_floor : float
        Drop scores below this from the output (saves memory).

    Returns
    -------
    dict[term_id, dict[protein_id, float]]
        For each term, propagation score per non-seed protein.
    """
    transition = _column_stochastic(network.adjacency)

    # Invert seeds: term -> set of protein indices
    term_to_seed_idx: dict[str, list[int]] = {}
    for protein, terms in seeds.items():
        i = network.node_index(protein)
        if i is None:
            continue
        for t in terms:
            term_to_seed_idx.setdefault(t, []).append(i)

    proteins = network.proteins
    n = network.n
    results: dict[str, dict[str, float]] = {}

    for term, seed_indices in term_to_seed_idx.items():
        seed_vec = np.zeros(n, dtype=np.float64)
        seed_vec[seed_indices] = 1.0 / len(seed_indices)
        scores = _rwr_one_label(transition, seed_vec, alpha=alpha, tol=tol, max_iter=max_iter)

        seed_set = set(seed_indices)
        term_results: dict[str, float] = {}
        for i, s in enumerate(scores):
            if i in seed_set:
                continue
            if s <= score_floor:
                continue
            term_results[proteins[i]] = float(s)
        results[term] = term_results

    logger.info("RWR: propagated %d terms across %d proteins", len(results), n)
    return results
