# BLANCO

**Bacterial Resistome Linked Annotation via Network Cross-Ontology**

BLANCO transfers functional annotations between the Antibiotic Resistance Ontology (ARO) and Gene Ontology (GO) for AMR genes by propagating labels across a protein interaction network. The goal is a unified annotation layer for resistance genes that are well-described in one ontology but sparse in the other.

## The gap

AMR genes are detected by tools like CARD/RGI and annotated with ARO terms describing resistance mechanism. The same genes are often missing GO molecular function or biological process terms — and vice versa, GO-annotated paralogs may lack ARO context. No tool currently bridges these two ontologies systematically using network neighborhood evidence.

## v0.1 scope

- **Pathogen:** *Klebsiella pneumoniae*
- **Network source:** STRING (flat files)
- **Transfer direction:** Bidirectional ARO ↔ GO
- **Algorithm:** Label propagation over weighted PPI graph
- **Output:** Per-gene annotation card with transferred terms and confidence scores

## Roadmap

| Version | Network sources | Pathogens |
|---------|----------------|-----------|
| v0.1 | STRING | K. pneumoniae |
| v0.2 | STRING + CARD co-occurrence | K. pneumoniae |
| v0.3 | + Sequence similarity (BLAST) | K. pneumoniae |
| v0.4 | All three | Pan-ESKAPE |

## Repo layout

```
blanco/
├── data/           # Raw STRING, CARD, GO, ARO files (gitignored)
├── src/blanco/     # Core package
├── notebooks/      # Exploratory analysis
├── tests/          # Unit tests
└── docs/           # Methods documentation
```

## Status

v0.1 in development. Not yet usable.
