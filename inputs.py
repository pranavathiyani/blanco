"""Input parsing for BLANCO.

The two ARO seed sources and the GO seed source all funnel into the same
shape so the methods layer doesn't care where annotations came from:

    seeds: dict[str, set[str]]   # protein_id (STRING-style, e.g. '511145.b3296') -> set of term IDs

This module owns the parsing and ID resolution; downstream code never reads
files directly.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import pandas as pd

from blanco import data

logger = logging.getLogger(__name__)


EXPERIMENTAL_EVIDENCE = frozenset({"EXP", "IDA", "IPI", "IMP", "IGI", "IEP"})
CURATED_EVIDENCE = EXPERIMENTAL_EVIDENCE | frozenset({"IBA", "ISS", "IC", "TAS", "NAS"})

EVIDENCE_PRESETS: dict[str, frozenset[str] | None] = {
    "experimental": EXPERIMENTAL_EVIDENCE,
    "curated": CURATED_EVIDENCE,
    "all": None,
}


@dataclass
class Seeds:
    """Unified seed bundle for one species."""

    species: str
    aro: dict[str, set[str]]    # protein -> {aro_id, ...}
    go: dict[str, set[str]]     # protein -> {go_id, ...}
    aro_evidence: dict[tuple[str, str], dict]   # (protein, aro_id) -> metadata
    go_evidence: dict[tuple[str, str], dict]    # (protein, go_id) -> metadata


# --- STRING aliases (ID resolution) ---

@lru_cache(maxsize=8)
def load_string_aliases(species: str) -> pd.DataFrame:
    """Parse STRING aliases TSV, return long-format DataFrame."""
    path = data.sources_for(species)["string_aliases"].local_path(data.cache_dir())
    if not path.exists():
        raise FileNotFoundError(f"{path} missing. Run `blanco fetch --species {species}` first.")
    with data.open_gz(path) as fh:
        df = pd.read_csv(
            fh, sep="\t", comment="#",
            names=["string_id", "alias", "source"],
            dtype=str, skiprows=1,
        )
    df["alias_bare"] = df["alias"].str.replace(r"\.\d+$", "", regex=True)
    return df


def _alias_to_string(species: str) -> dict[str, set[str]]:
    """Build {alias: {string_ids}}. Many-to-many is real; preserve it."""
    df = load_string_aliases(species)
    out: dict[str, set[str]] = defaultdict(set)
    for row in df.itertuples(index=False):
        out[row.alias].add(row.string_id)
        out[row.alias_bare].add(row.string_id)
    return dict(out)


# --- ARO seeds ---

def load_aro_from_rgi(rgi_tsv: Path, species: str, *, strict_only: bool = True) -> tuple[
    dict[str, set[str]], dict[tuple[str, str], dict]
]:
    """Parse an RGI TSV output and map hits to STRING protein IDs.

    RGI columns of interest:
        ORF_ID, Cut_Off, Best_Hit_ARO, ARO, Model_type, Drug Class, ...

    We use the `ARO` column (the accession) and the `ORF_ID` (the gene from
    the user's input proteome). The ORF_ID is resolved to a STRING protein
    via the aliases table.
    """
    df = pd.read_csv(rgi_tsv, sep="\t", dtype=str)
    df.columns = [c.strip() for c in df.columns]

    required = {"ORF_ID", "ARO", "Cut_Off"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"RGI TSV missing required columns: {sorted(missing)}")

    if strict_only:
        df = df[df["Cut_Off"].isin({"Perfect", "Strict"})]

    df["aro_id"] = "ARO:" + df["ARO"].astype(str).str.lstrip("ARO:")

    alias_to_string = _alias_to_string(species)
    seeds: dict[str, set[str]] = defaultdict(set)
    evidence: dict[tuple[str, str], dict] = {}
    unresolved = 0
    for row in df.itertuples(index=False):
        candidates = alias_to_string.get(row.ORF_ID, set())
        if not candidates:
            unresolved += 1
            continue
        for sid in candidates:
            seeds[sid].add(row.aro_id)
            evidence[(sid, row.aro_id)] = {
                "source": "RGI",
                "cut_off": row.Cut_Off,
                "orf_id": row.ORF_ID,
            }
    if unresolved:
        logger.warning("RGI: %d hits had ORF_IDs unresolved to STRING", unresolved)
    return dict(seeds), evidence


def load_aro_from_card(card_aro_index: Path, species: str) -> tuple[
    dict[str, set[str]], dict[tuple[str, str], dict]
]:
    """Use CARD's aro_index.tsv directly. ARO -> NCBI protein -> STRING.

    User points us at a downloaded `aro_index.tsv` (from the CARD `data` tarball).
    """
    df = pd.read_csv(card_aro_index, sep="\t", dtype=str)
    df.columns = [c.strip() for c in df.columns]
    if "ARO Accession" not in df.columns or "Protein Accession" not in df.columns:
        raise ValueError("aro_index.tsv missing required columns")

    alias_to_string = _alias_to_string(species)
    seeds: dict[str, set[str]] = defaultdict(set)
    evidence: dict[tuple[str, str], dict] = {}
    unresolved = 0
    for row in df.itertuples(index=False):
        aro_id = getattr(row, "ARO_Accession", None) or row._asdict()["ARO Accession"]
        ncbi = getattr(row, "Protein_Accession", None) or row._asdict()["Protein Accession"]
        if pd.isna(aro_id) or pd.isna(ncbi):
            continue
        bare = str(ncbi).rsplit(".", 1)[0]
        candidates = alias_to_string.get(bare, set()) | alias_to_string.get(str(ncbi), set())
        if not candidates:
            unresolved += 1
            continue
        for sid in candidates:
            seeds[sid].add(aro_id)
            evidence[(sid, aro_id)] = {
                "source": "CARD:aro_index",
                "ncbi_protein": str(ncbi),
            }
    if unresolved:
        logger.warning("CARD: %d entries had NCBI accessions unresolved to STRING", unresolved)
    return dict(seeds), evidence


# --- GO seeds ---

def load_go_from_gaf(gaf_path: Path, species: str, *, evidence: str = "experimental") -> tuple[
    dict[str, set[str]], dict[tuple[str, str], dict]
]:
    """Parse a UniProt-GOA GAF, map UniProt accessions to STRING IDs."""
    codes = EVIDENCE_PRESETS.get(evidence)
    if evidence not in EVIDENCE_PRESETS:
        raise ValueError(f"Unknown evidence preset {evidence!r}. Options: {sorted(EVIDENCE_PRESETS)}")

    alias_to_string = _alias_to_string(species)
    seeds: dict[str, set[str]] = defaultdict(set)
    evidence_meta: dict[tuple[str, str], dict] = {}
    unresolved = 0

    with data.open_gz(gaf_path) as fh:
        for line in fh:
            if line.startswith("!") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            uniprot = parts[1]
            qualifier = parts[3]
            go_id = parts[4]
            ref = parts[5]
            ev = parts[6]
            if "NOT" in qualifier:
                continue
            if codes is not None and ev not in codes:
                continue
            candidates = alias_to_string.get(uniprot, set())
            if not candidates:
                unresolved += 1
                continue
            for sid in candidates:
                seeds[sid].add(go_id)
                evidence_meta[(sid, go_id)] = {"evidence_code": ev, "reference": ref}

    if unresolved:
        logger.warning("GOA: %d UniProt accessions unresolved to STRING", unresolved)
    return dict(seeds), evidence_meta


# --- Top-level convenience: build the unified Seeds bundle ---

def build_seeds(
    species: str,
    *,
    aro_source: str,
    rgi_path: Path | None = None,
    card_aro_index: Path | None = None,
    goa_path: Path | None = None,
    evidence: str = "experimental",
    strict_only: bool = True,
) -> Seeds:
    """Build the full Seeds object for one species.

    Parameters
    ----------
    aro_source: 'rgi' or 'card'
    rgi_path: required if aro_source == 'rgi'
    card_aro_index: required if aro_source == 'card'
    goa_path: defaults to the auto-fetched GOA file for the species
    evidence: GO evidence preset
    """
    if aro_source == "rgi":
        if rgi_path is None:
            raise ValueError("rgi_path required when aro_source == 'rgi'")
        aro_seeds, aro_ev = load_aro_from_rgi(rgi_path, species, strict_only=strict_only)
    elif aro_source == "card":
        if card_aro_index is None:
            raise ValueError("card_aro_index required when aro_source == 'card'")
        aro_seeds, aro_ev = load_aro_from_card(card_aro_index, species)
    else:
        raise ValueError(f"aro_source must be 'rgi' or 'card', got {aro_source!r}")

    if goa_path is None:
        goa_path = data.sources_for(species)["goa"].local_path(data.cache_dir())
    go_seeds, go_ev = load_go_from_gaf(goa_path, species, evidence=evidence)

    return Seeds(
        species=species,
        aro=aro_seeds,
        go=go_seeds,
        aro_evidence=aro_ev,
        go_evidence=go_ev,
    )
