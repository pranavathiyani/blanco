"""Per-gene annotation cards.

The headline API. Given a species, ARO seeds, and GO seeds, run propagation
in both directions and return one `GeneAnnotation` per protein. Per-term
scores are preserved so downstream users can threshold as they like.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from blanco import inputs, methods, network

logger = logging.getLogger(__name__)


@dataclass
class GeneAnnotation:
    """One protein's full annotation card.

    Attributes
    ----------
    gene_id : str
        STRING protein ID (e.g. '511145.b3296' for acrB in E. coli K-12).
    species : str
        BLANCO species key ('ecoli', 'kpneumoniae').
    observed_aro : dict[aro_id, dict]
        Terms observed from the seed source, with provenance.
    observed_go : dict[go_id, dict]
        Terms observed from GOA, with evidence code and reference.
    propagated_aro : dict[aro_id, float]
        Terms transferred in by the method, with per-term score in [0, 1].
    propagated_go : dict[go_id, float]
        As above for GO.
    """

    gene_id: str
    species: str
    observed_aro: dict[str, dict] = field(default_factory=dict)
    observed_go: dict[str, dict] = field(default_factory=dict)
    propagated_aro: dict[str, float] = field(default_factory=dict)
    propagated_go: dict[str, float] = field(default_factory=dict)

    def all_aro(self, score_threshold: float = 0.0) -> dict[str, float]:
        """Union of observed (score=1.0) and propagated (>=threshold) ARO terms."""
        out = {a: 1.0 for a in self.observed_aro}
        for a, s in self.propagated_aro.items():
            if s >= score_threshold:
                out.setdefault(a, s)
        return out

    def all_go(self, score_threshold: float = 0.0) -> dict[str, float]:
        out = {g: 1.0 for g in self.observed_go}
        for g, s in self.propagated_go.items():
            if s >= score_threshold:
                out.setdefault(g, s)
        return out


def annotate(
    species: str,
    *,
    aro_source: str = "card",
    rgi_path: Path | None = None,
    card_aro_index: Path | None = None,
    goa_path: Path | None = None,
    evidence: str = "experimental",
    strict_only: bool = True,
    method: str = "rwr",
    min_combined_score: int = 700,
    channels: tuple[str, ...] | None = None,
    score_threshold: float = 0.0,
    **method_kwargs,
) -> dict[str, GeneAnnotation]:
    """Generate annotation cards for every protein in the species' STRING graph.

    Parameters
    ----------
    species : 'ecoli' or 'kpneumoniae'
    aro_source : 'card' or 'rgi'
    rgi_path : path to RGI TSV if aro_source == 'rgi'
    card_aro_index : path to CARD aro_index.tsv if aro_source == 'card'
    goa_path : optional override; defaults to the auto-fetched GOA
    evidence : 'experimental', 'curated', or 'all'
    method : 'rwr' (default) or 'hypergeometric'
    min_combined_score : STRING cutoff
    channels : optional STRING channel restriction
    score_threshold : drop propagated terms below this score
    **method_kwargs : forwarded to the method's propagate() call
                      (e.g. alpha=0.3 for RWR, q_threshold=0.05 for hypergeometric)
    """
    seeds = inputs.build_seeds(
        species,
        aro_source=aro_source,
        rgi_path=rgi_path,
        card_aro_index=card_aro_index,
        goa_path=goa_path,
        evidence=evidence,
        strict_only=strict_only,
    )

    net = network.build(species, min_combined_score=min_combined_score, channels=channels)
    method_fn = methods.get(method)

    logger.info("Propagating ARO terms via %s", method)
    aro_scores = method_fn(net, seeds.aro, **method_kwargs)
    logger.info("Propagating GO terms via %s", method)
    go_scores = method_fn(net, seeds.go, **method_kwargs)

    # Invert {term -> {protein -> score}} into {protein -> {term -> score}}
    per_gene_aro: dict[str, dict[str, float]] = {}
    for aro_id, prot_scores in aro_scores.items():
        for prot, s in prot_scores.items():
            if s < score_threshold:
                continue
            per_gene_aro.setdefault(prot, {})[aro_id] = s
    per_gene_go: dict[str, dict[str, float]] = {}
    for go_id, prot_scores in go_scores.items():
        for prot, s in prot_scores.items():
            if s < score_threshold:
                continue
            per_gene_go.setdefault(prot, {})[go_id] = s

    # Build cards for every protein touched by network OR seeds
    all_proteins = set(net.proteins) | set(seeds.aro) | set(seeds.go)
    cards: dict[str, GeneAnnotation] = {}
    for prot in all_proteins:
        obs_aro = {
            a: seeds.aro_evidence.get((prot, a), {}) for a in seeds.aro.get(prot, set())
        }
        obs_go = {
            g: seeds.go_evidence.get((prot, g), {}) for g in seeds.go.get(prot, set())
        }
        cards[prot] = GeneAnnotation(
            gene_id=prot,
            species=species,
            observed_aro=obs_aro,
            observed_go=obs_go,
            propagated_aro=per_gene_aro.get(prot, {}),
            propagated_go=per_gene_go.get(prot, {}),
        )
    return cards


def to_dataframe(cards: dict[str, GeneAnnotation]) -> pd.DataFrame:
    """Flatten cards to one-row-per-(gene, term) TSV-friendly table."""
    rows = []
    for prot, card in cards.items():
        for a, meta in card.observed_aro.items():
            rows.append({"gene_id": prot, "species": card.species, "ontology": "ARO",
                         "term_id": a, "status": "observed", "score": 1.0,
                         "evidence": str(meta)})
        for a, s in card.propagated_aro.items():
            rows.append({"gene_id": prot, "species": card.species, "ontology": "ARO",
                         "term_id": a, "status": "propagated", "score": s, "evidence": ""})
        for g, meta in card.observed_go.items():
            rows.append({"gene_id": prot, "species": card.species, "ontology": "GO",
                         "term_id": g, "status": "observed", "score": 1.0,
                         "evidence": str(meta)})
        for g, s in card.propagated_go.items():
            rows.append({"gene_id": prot, "species": card.species, "ontology": "GO",
                         "term_id": g, "status": "propagated", "score": s, "evidence": ""})
    return pd.DataFrame(rows)
