"""BLANCO propagation methods.

Each method exposes a `propagate(network, seeds, **kwargs)` function returning
a `dict[term_id, dict[protein_id, float]]` — for each term, the score every
non-seed protein receives. The annotation layer flips this into per-gene
cards.

Registry pattern: add `methods/<name>.py` with a `propagate` function and
register it in METHODS below. The `--method` CLI flag picks one.
"""

from __future__ import annotations

from blanco.methods import enrichment, rwr

METHODS = {
    "rwr": rwr.propagate,
    "hypergeometric": enrichment.propagate,
}


def get(name: str):
    """Resolve a method name to its propagate function."""
    if name not in METHODS:
        raise KeyError(f"Unknown method {name!r}. Known: {sorted(METHODS)}")
    return METHODS[name]


__all__ = ["METHODS", "get", "rwr", "enrichment"]
