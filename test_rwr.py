"""Tests for the RWR method on tiny synthetic networks."""

from __future__ import annotations

import networkx as nx
import numpy as np
import scipy.sparse as sp

from blanco.methods import rwr
from blanco.network import Network


def _toy_network(edges, weight=1.0):
    """Build a Network from a list of (u, v) tuples."""
    g = nx.Graph()
    for u, v in edges:
        g.add_edge(u, v, weight=weight)
    proteins = sorted(g.nodes())
    index = {p: i for i, p in enumerate(proteins)}
    n = len(proteins)
    rows = [index[u] for u, _ in edges] + [index[v] for _, v in edges]
    cols = [index[v] for _, v in edges] + [index[u] for u, _ in edges]
    data = [weight] * (2 * len(edges))
    adj = sp.csr_matrix((data, (rows, cols)), shape=(n, n))
    return Network(graph=g, adjacency=adj, proteins=proteins, index=index)


def test_rwr_propagates_to_neighbor():
    """A→B with B seeded: A should receive nonzero score for B's label."""
    net = _toy_network([("A", "B")])
    scores = rwr.propagate(net, {"B": {"T1"}}, alpha=0.3)
    assert "T1" in scores
    assert scores["T1"].get("A", 0.0) > 0.0


def test_rwr_higher_for_closer_neighbor():
    """In A-B-C, B seeded with T1: A and C are both 1-hop, equal score."""
    net = _toy_network([("A", "B"), ("B", "C")])
    scores = rwr.propagate(net, {"B": {"T1"}}, alpha=0.3)
    assert scores["T1"]["A"] == pytest.approx(scores["T1"]["C"], rel=1e-6)


def test_rwr_seeds_excluded_from_output():
    net = _toy_network([("A", "B"), ("B", "C")])
    scores = rwr.propagate(net, {"B": {"T1"}}, alpha=0.3)
    assert "B" not in scores["T1"]


def test_rwr_two_hop_lower_than_one_hop():
    """A-B-C, A seeded: C (2-hop) should score less than B (1-hop)."""
    net = _toy_network([("A", "B"), ("B", "C")])
    scores = rwr.propagate(net, {"A": {"T1"}}, alpha=0.3)
    assert scores["T1"]["B"] > scores["T1"]["C"]


def test_rwr_disconnected_component_gets_zero():
    """A-B is one component; C-D is another. Seeding A should give C, D zero."""
    net = _toy_network([("A", "B"), ("C", "D")])
    scores = rwr.propagate(net, {"A": {"T1"}}, alpha=0.3)
    # C and D should get 0 (not propagated from disconnected component)
    assert scores["T1"].get("C", 0.0) == 0.0
    assert scores["T1"].get("D", 0.0) == 0.0


# pytest needs to be imported for approx
import pytest  # noqa: E402
