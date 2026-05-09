# BLANCO methods — design log

## v0.1 decisions

- **Pathogen:** *K. pneumoniae* (start narrow, expand later)
- **Network:** STRING only (flat files, combined_score as edge weight)
- **Transfer:** Bidirectional ARO ↔ GO via independent label propagation per ontology
- **Seed annotations:**
  - ARO from CARD RGI output (perfect/strict hits only for v0.1)
  - GO from UniProt GOA for the same proteome
- **Confidence:** Propagation score from weighted neighbor agreement; observed = 1.0

## Open questions

- Strain-level vs species-level STRING graph? (default: pick one reference strain, e.g. MGH 78578)
- Threshold for accepting a propagated term?
- Evaluation: leave-one-out on observed annotations, measure recovery
- ARO ↔ GO mapping: do we use existing ARO-to-GO bridges (where they exist) as anchors?

## Not in v0.1

- CARD co-occurrence edges
- BLAST-based edges
- Pan-ESKAPE coverage
- Web UI
