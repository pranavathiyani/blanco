# BLANCO

**Bacterial Resistome Linked Annotation via Network Cross-Ontology**

BLANCO transfers functional annotations between the Antibiotic Resistance Ontology (ARO) and Gene Ontology (GO) for AMR genes by propagating labels across a protein interaction network. The goal is a unified annotation layer for resistance genes that are well-described in one ontology but sparse in the other.

## The gap

AMR genes are detected by tools like CARD/RGI and annotated with ARO terms describing resistance mechanism. The same genes are often missing GO molecular function or biological process terms — and vice versa, GO-annotated paralogs may lack ARO context. No tool currently bridges these two ontologies systematically using network neighborhood evidence.

## v0.1 scope

- **Pathogens:** *Escherichia coli* (validation; GO annotation is dense) and *Klebsiella pneumoniae* (application)
- **Network source:** STRING species-level graphs (taxid 562, 573)
- **Transfer direction:** Bidirectional ARO ↔ GO
- **Primary method:** Random Walk with Restart over the weighted PPI graph
- **Baseline method:** Hypergeometric neighborhood enrichment (for method comparison)
- **Output:** Per-gene annotation card with transferred terms and per-term confidence scores

## Install

```bash
pip install blanco        # once released
# or, from source:
git clone https://github.com/pranavathiyani/blanco.git
cd blanco
pip install -e ".[dev,notebook]"
```

## Quick start

```bash
# One-time data fetch per species
blanco fetch --species ecoli
blanco fetch --species kpneumoniae

# Annotate a proteome with the primary method (RWR)
blanco annotate \
  --species ecoli \
  --aro-source rgi --rgi path/to/rgi_output.txt \
  --goa path/to/goa.gaf \
  --method rwr \
  --out annotations.tsv

# Or use the CARD-direct ARO mapping (no RGI needed)
blanco annotate --species ecoli --aro-source card --method rwr --out annotations.tsv

# Method comparison for the paper
blanco benchmark loo --species ecoli --method rwr
blanco benchmark loo --species ecoli --method hypergeometric
blanco benchmark compare --species ecoli
```

## Roadmap

| Version | Methods | Network sources | Pathogens |
|---------|---------|-----------------|-----------|
| v0.1 | RWR + hypergeometric baseline | STRING | E. coli, K. pneumoniae |
| v0.2 | + GeneMANIA-style Gaussian fields | STRING + CARD co-occurrence | E. coli, K. pneumoniae |
| v0.3 | + Sequence similarity (BLAST) edges | All three | E. coli, K. pneumoniae |
| v0.4 | Same | All three | Pan-ESKAPE |

## Repo layout

```
blanco/
├── src/blanco/         # Core package
│   ├── methods/        # Pluggable propagation methods (rwr, enrichment)
│   ├── annotation.py   # GeneAnnotation dataclass + workflow
│   ├── inputs.py       # Parse RGI, GOA, CARD into a unified view
│   ├── network.py      # STRING graph loading
│   ├── data.py         # Auto-fetched data sources (STRING, GO, GOA)
│   ├── benchmark.py    # Leave-one-out + regulon recovery
│   └── cli.py          # blanco annotate / fetch / benchmark
├── docs/methods.md     # Design log + algorithmic detail
├── notebooks/          # E. coli validation, K. pneumoniae application
├── tests/              # Unit tests
├── data/               # Auto-cached, gitignored
└── results/            # Paper figures/tables, gitignored
```

## Status

v0.1 in development.
