"""Data fetching for BLANCO.

Auto-fetched sources (per species):
    - STRING v12.0 protein links (full, per-channel)
    - STRING v12.0 protein info
    - STRING v12.0 protein aliases
    - UniProt-GOA GAF
    - GO ontology (OBO)

CARD data is *not* auto-fetched in v0.1: the user either supplies an RGI TSV
(`--aro-source rgi`) or we use a precomputed ARO->protein mapping for the
species shipped via the inputs layer. Both decouple BLANCO from CARD's
release cadence and avoid a fragile latest-tarball download.

Cache location: `BLANCO_CACHE` env var, or platform default via `platformdirs`.
"""

from __future__ import annotations

import gzip
import logging
import os
import shutil
from dataclasses import dataclass
from pathlib import Path

import requests
from platformdirs import user_cache_dir
from tqdm import tqdm

logger = logging.getLogger(__name__)


# Species supported in v0.1
SPECIES: dict[str, dict] = {
    "ecoli": {
        "name": "Escherichia coli",
        "taxid": 562,
        "goa_url": "https://ftp.ebi.ac.uk/pub/databases/GO/goa/proteomes/9.E_coli_MG1655.goa",
    },
    "kpneumoniae": {
        "name": "Klebsiella pneumoniae",
        "taxid": 573,
        # GOA does not ship a per-strain K. pneumoniae proteome file in the same
        # form as E. coli MG1655; we pull from the UniProt proteome service.
        # URL pinned to species-level reference proteome (UP000007841 for HS11286
        # by default; user can override via env var).
        "goa_url": "https://rest.uniprot.org/uniprotkb/stream"
                   "?query=proteome:UP000007841&format=gff&fields=accession,go",
    },
}

STRING_VERSION = "v12.0"
GO_OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"


@dataclass(frozen=True)
class Source:
    name: str
    url: str
    filename: str

    def local_path(self, cache_dir: Path) -> Path:
        return cache_dir / self.filename


def _string_sources(taxid: int) -> dict[str, Source]:
    return {
        "string_links": Source(
            name=f"STRING protein links ({taxid})",
            url=(
                f"https://stringdb-downloads.org/download/protein.links.full.{STRING_VERSION}/"
                f"{taxid}.protein.links.full.{STRING_VERSION}.txt.gz"
            ),
            filename=f"{taxid}.protein.links.full.{STRING_VERSION}.txt.gz",
        ),
        "string_info": Source(
            name=f"STRING protein info ({taxid})",
            url=(
                f"https://stringdb-downloads.org/download/protein.info.{STRING_VERSION}/"
                f"{taxid}.protein.info.{STRING_VERSION}.txt.gz"
            ),
            filename=f"{taxid}.protein.info.{STRING_VERSION}.txt.gz",
        ),
        "string_aliases": Source(
            name=f"STRING protein aliases ({taxid})",
            url=(
                f"https://stringdb-downloads.org/download/protein.aliases.{STRING_VERSION}/"
                f"{taxid}.protein.aliases.{STRING_VERSION}.txt.gz"
            ),
            filename=f"{taxid}.protein.aliases.{STRING_VERSION}.txt.gz",
        ),
    }


def sources_for(species: str) -> dict[str, Source]:
    """All auto-fetchable sources for one species."""
    if species not in SPECIES:
        raise KeyError(f"Unknown species {species!r}. Known: {sorted(SPECIES)}")
    s = SPECIES[species]
    out = _string_sources(s["taxid"])
    out["goa"] = Source(name=f"UniProt-GOA ({s['name']})", url=s["goa_url"], filename=f"goa_{species}.gaf")
    out["go_obo"] = Source(name="GO ontology (OBO)", url=GO_OBO_URL, filename="go-basic.obo")
    return out


def cache_dir() -> Path:
    """Cache dir, creating if needed. Override with BLANCO_CACHE env var."""
    override = os.environ.get("BLANCO_CACHE")
    path = Path(override) if override else Path(user_cache_dir("blanco"))
    path.mkdir(parents=True, exist_ok=True)
    return path


def _download(url: str, dest: Path, *, force: bool = False) -> Path:
    if dest.exists() and not force:
        logger.debug("Cached: %s", dest)
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        with tmp.open("wb") as fh, tqdm(
            total=total, unit="B", unit_scale=True, desc=dest.name, leave=False
        ) as bar:
            for chunk in r.iter_content(chunk_size=1 << 16):
                fh.write(chunk)
                bar.update(len(chunk))
    shutil.move(tmp, dest)
    logger.info("Downloaded %s (%d bytes)", dest.name, dest.stat().st_size)
    return dest


def fetch(species: str, key: str, *, force: bool = False) -> Path:
    """Fetch one source for a species."""
    srcs = sources_for(species)
    if key not in srcs:
        raise KeyError(f"Unknown source {key!r} for {species}. Known: {sorted(srcs)}")
    return _download(srcs[key].url, srcs[key].local_path(cache_dir()), force=force)


def fetch_all(species: str, *, force: bool = False) -> dict[str, Path]:
    """Fetch every source for a species. Run once per species."""
    paths: dict[str, Path] = {}
    for key in sources_for(species):
        try:
            paths[key] = fetch(species, key, force=force)
        except requests.HTTPError as exc:
            logger.error("Failed to fetch %s/%s: %s", species, key, exc)
            raise
    return paths


def open_gz(path: Path):
    """Open .gz or plain file transparently as text."""
    if path.suffix == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8")
    return path.open(mode="r", encoding="utf-8")
