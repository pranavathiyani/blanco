"""BLANCO: cross-ontology AMR annotation via network propagation.

Public API
----------
    annotate(...)                  Per-gene ARO/GO annotation cards for a proteome.
    GeneAnnotation                 Result dataclass.
    methods.rwr.propagate(...)     Primary method (random walk with restart).
    methods.enrichment.enrich(...) Baseline method (hypergeometric).

Typical usage
-------------
    >>> import blanco
    >>> blanco.data.fetch_all(species="ecoli")
    >>> cards = blanco.annotate(species="ecoli", aro_source="card", method="rwr")
    >>> cards["b3296"].propagated_go    # acrB's transferred GO terms with scores
"""

from __future__ import annotations

__version__ = "0.1.0.dev0"

from blanco import annotation, benchmark, data, inputs, methods, network
from blanco.annotation import GeneAnnotation, annotate

__all__ = [
    "__version__",
    "GeneAnnotation",
    "annotate",
    "annotation",
    "benchmark",
    "data",
    "inputs",
    "methods",
    "network",
]
