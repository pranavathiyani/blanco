"""Tests for blanco.inputs: RGI, CARD, and GOA parsing + STRING ID resolution."""

from __future__ import annotations

import textwrap
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

from blanco import inputs


@pytest.fixture
def fake_aliases_df() -> pd.DataFrame:
    return pd.DataFrame({
        "string_id": [
            "511145.b3296", "511145.b3296",
            "511145.b3035", "511145.b3035",
            "511145.b4113", "511145.b4113",
        ],
        "alias": [
            "NP_417755.1", "acrB",
            "NP_417506.1", "marA",
            "NP_418537.1", "P0AEC6",
        ],
        "source": ["RefSeq", "Gene_Name", "RefSeq", "Gene_Name", "RefSeq", "UniProt"],
        "alias_bare": ["NP_417755", "acrB", "NP_417506", "marA", "NP_418537", "P0AEC6"],
    })


def test_rgi_perfect_strict_filtering(tmp_path, fake_aliases_df):
    rgi = tmp_path / "rgi.txt"
    rgi.write_text(
        "ORF_ID\tCut_Off\tBest_Hit_ARO\tARO\n"
        "acrB\tPerfect\tacrB\t3000216\n"
        "weak\tLoose\tphantom\t9999999\n"
        "marA\tStrict\tmarA\t3000263\n"
    )
    with patch.object(inputs, "load_string_aliases", return_value=fake_aliases_df):
        seeds, ev = inputs.load_aro_from_rgi(rgi, "ecoli", strict_only=True)
    # Loose hit should be excluded; perfect+strict kept
    assert "511145.b3296" in seeds and "ARO:3000216" in seeds["511145.b3296"]
    assert "511145.b3035" in seeds and "ARO:3000263" in seeds["511145.b3035"]
    # Each retained hit gets evidence metadata
    assert ev[("511145.b3296", "ARO:3000216")]["cut_off"] == "Perfect"


def test_card_aro_index_version_strip(tmp_path, fake_aliases_df):
    card = tmp_path / "aro_index.tsv"
    card.write_text(
        "ARO Accession\tARO Name\tProtein Accession\n"
        "ARO:3000216\tacrB\tNP_417755.1\n"
        "ARO:9999999\tphantom\tNP_000000.1\n"
    )
    with patch.object(inputs, "load_string_aliases", return_value=fake_aliases_df):
        seeds, ev = inputs.load_aro_from_card(card, "ecoli")
    assert "511145.b3296" in seeds
    assert "ARO:3000216" in seeds["511145.b3296"]
    # phantom resolves nothing -> not in seeds
    assert not any("ARO:9999999" in v for v in seeds.values())


def test_goa_evidence_filtering(tmp_path, fake_aliases_df):
    gaf = tmp_path / "test.gaf"
    gaf.write_text(
        "!gaf-version: 2.2\n"
        "UniProtKB\tP0AEC6\tacrB\t\tGO:0046677\tPMID:1\tIDA\t...\n"
        "UniProtKB\tP0AEC6\tacrB\tNOT\tGO:0008150\tPMID:2\tIDA\t...\n"
        "UniProtKB\tP0AEC6\tacrB\t\tGO:0009987\tPMID:3\tIEA\t...\n"
    )
    with patch.object(inputs, "load_string_aliases", return_value=fake_aliases_df):
        seeds, ev = inputs.load_go_from_gaf(gaf, "ecoli", evidence="experimental")
    sid = "511145.b4113"  # P0AEC6 -> b4113 in the fixture
    assert sid in seeds
    assert "GO:0046677" in seeds[sid]
    assert "GO:0008150" not in seeds[sid]  # NOT-qualifier excluded
    assert "GO:0009987" not in seeds[sid]  # IEA excluded by experimental preset


def test_unknown_evidence_preset_raises(tmp_path, fake_aliases_df):
    gaf = tmp_path / "test.gaf"
    gaf.write_text("!gaf\n")
    with patch.object(inputs, "load_string_aliases", return_value=fake_aliases_df):
        with pytest.raises(ValueError, match="Unknown evidence preset"):
            inputs.load_go_from_gaf(gaf, "ecoli", evidence="banana")


def test_build_seeds_requires_path(tmp_path, fake_aliases_df):
    with patch.object(inputs, "load_string_aliases", return_value=fake_aliases_df):
        with pytest.raises(ValueError, match="rgi_path required"):
            inputs.build_seeds("ecoli", aro_source="rgi", goa_path=tmp_path / "x.gaf")
