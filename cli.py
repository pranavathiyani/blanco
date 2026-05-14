"""BLANCO command-line interface.

Commands:
    blanco fetch --species ecoli              Download STRING + GO + GOA for a species.
    blanco annotate --species ecoli ...       Per-gene annotation cards.
    blanco benchmark loo --species ecoli      Leave-one-out GO recovery.
    blanco benchmark compare --species ecoli  Head-to-head method comparison.
    blanco info                               Show cache + sources status.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import click

from blanco import __version__, annotation, benchmark, data

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)-7s %(name)s: %(message)s",
)


def _parse_channels(ctx, param, value):
    if not value:
        return None
    return tuple(c.strip() for c in value.split(",") if c.strip())


@click.group()
@click.version_option(__version__, prog_name="blanco")
def main() -> None:
    """BLANCO — cross-ontology AMR annotation via network propagation."""


@main.command()
@click.option("--species", required=True, type=click.Choice(sorted(data.SPECIES)))
@click.option("--force", is_flag=True, help="Re-download even if cached.")
def fetch(species: str, force: bool) -> None:
    """Download STRING + GO + GOA data for a species."""
    paths = data.fetch_all(species, force=force)
    for key, path in paths.items():
        click.echo(f"  {key:<18} -> {path}")


@main.command()
@click.option("--species", required=True, type=click.Choice(sorted(data.SPECIES)))
@click.option("--aro-source", type=click.Choice(["card", "rgi"]), default="card", show_default=True)
@click.option("--rgi", "rgi_path", type=click.Path(exists=True, dir_okay=False, path_type=Path),
              default=None, help="RGI TSV (required if --aro-source rgi).")
@click.option("--card-index", "card_aro_index", type=click.Path(exists=True, dir_okay=False, path_type=Path),
              default=None, help="CARD aro_index.tsv (required if --aro-source card).")
@click.option("--goa", "goa_path", type=click.Path(exists=True, dir_okay=False, path_type=Path),
              default=None, help="GOA GAF override (default: auto-fetched).")
@click.option("--evidence", type=click.Choice(["experimental", "curated", "all"]),
              default="experimental", show_default=True)
@click.option("--method", type=click.Choice(["rwr", "hypergeometric"]), default="rwr", show_default=True)
@click.option("--alpha", type=float, default=0.3, show_default=True, help="RWR restart probability.")
@click.option("--min-score", type=int, default=700, show_default=True, help="STRING combined-score cutoff.")
@click.option("--channels", default=None, callback=_parse_channels,
              help="Comma-separated STRING channels (e.g. experimental,database).")
@click.option("--score-threshold", type=float, default=0.0, show_default=True,
              help="Drop propagated terms below this score.")
@click.option("--out", type=click.Path(dir_okay=False), required=True,
              help="Output TSV path.")
def annotate(species, aro_source, rgi_path, card_aro_index, goa_path, evidence, method,
             alpha, min_score, channels, score_threshold, out) -> None:
    """Annotate a proteome: produce per-gene ARO/GO cards."""
    method_kwargs = {"alpha": alpha} if method == "rwr" else {}
    cards = annotation.annotate(
        species=species,
        aro_source=aro_source,
        rgi_path=rgi_path,
        card_aro_index=card_aro_index,
        goa_path=goa_path,
        evidence=evidence,
        method=method,
        min_combined_score=min_score,
        channels=channels,
        score_threshold=score_threshold,
        **method_kwargs,
    )
    df = annotation.to_dataframe(cards)
    df.to_csv(out, sep="\t", index=False)
    click.echo(f"Wrote {len(df)} annotation rows for {len(cards)} genes -> {out}")


@main.group()
def benchmark_grp() -> None:
    """Validation: leave-one-out, regulon recovery, method comparison."""


main.add_command(benchmark_grp, name="benchmark")


@benchmark_grp.command("loo")
@click.option("--species", default="ecoli", type=click.Choice(sorted(data.SPECIES)))
@click.option("--method", type=click.Choice(["rwr", "hypergeometric"]), default="rwr")
@click.option("--aro-source", type=click.Choice(["card", "rgi"]), default="card")
@click.option("--card-index", "card_aro_index", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
@click.option("--rgi", "rgi_path", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
@click.option("--max-proteins", type=int, default=None, help="Cap LOO at N proteins (for smoke tests).")
@click.option("--alpha", type=float, default=0.3)
@click.option("--out", type=click.Path(dir_okay=False), default=None)
def benchmark_loo(species, method, aro_source, card_aro_index, rgi_path, max_proteins, alpha, out) -> None:
    """Leave-one-out GO recovery."""
    method_kwargs = {"alpha": alpha} if method == "rwr" else {}
    metrics = benchmark.leave_one_out(
        species=species, method=method, aro_source=aro_source,
        card_aro_index=card_aro_index, rgi_path=rgi_path,
        max_proteins=max_proteins, **method_kwargs,
    )
    click.echo(f"Method: {metrics.method}  Species: {metrics.species}  N: {metrics.n_proteins}")
    click.echo(f"  Precision@5 = {metrics.precision_at_5:.4f}")
    click.echo(f"  Recall@10   = {metrics.recall_at_10:.4f}")
    click.echo(f"  MRR         = {metrics.mrr:.4f}")
    if out:
        metrics.per_protein.to_csv(out, sep="\t", index=False)
        click.echo(f"Per-protein detail -> {out}")


@benchmark_grp.command("compare")
@click.option("--species", default="ecoli", type=click.Choice(sorted(data.SPECIES)))
@click.option("--aro-source", type=click.Choice(["card", "rgi"]), default="card")
@click.option("--card-index", "card_aro_index", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
@click.option("--out", type=click.Path(dir_okay=False), default=None)
def benchmark_compare(species, aro_source, card_aro_index, out) -> None:
    """Head-to-head: RWR vs hypergeometric."""
    df = benchmark.compare(species=species, aro_source=aro_source, card_aro_index=card_aro_index)
    click.echo(df.to_string(index=False))
    if out:
        df.to_csv(out, sep="\t", index=False)


@main.command()
def info() -> None:
    """Print cache location and per-species source status."""
    click.echo(f"BLANCO {__version__}")
    click.echo(f"Cache: {data.cache_dir()}")
    for species in data.SPECIES:
        click.echo(f"\n[{species}] {data.SPECIES[species]['name']} (taxid {data.SPECIES[species]['taxid']})")
        for key, src in data.sources_for(species).items():
            path = src.local_path(data.cache_dir())
            status = "cached" if path.exists() else "missing"
            click.echo(f"  [{status:>7}] {key:<18} {src.name}")


if __name__ == "__main__":
    main()
