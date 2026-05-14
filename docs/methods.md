# BLANCO methods — design log

## v0.1 decisions (initial sketch)

- **Pathogen:** *K. pneumoniae* (start narrow, expand later)
- **Network:** STRING only (flat files, combined_score as edge weight)
- **Transfer:** Bidirectional ARO ↔ GO via independent label propagation per ontology
- **Seed annotations:**
  - ARO from CARD RGI output (perfect/strict hits only for v0.1)
  - GO from UniProt GOA for the same proteome
- **Confidence:** Propagation score from weighted neighbor agreement; observed = 1.0

## Open questions (resolved below)

- ~~Strain-level vs species-level STRING graph?~~
- ~~Threshold for accepting a propagated term?~~
- ~~Evaluation: leave-one-out on observed annotations, measure recovery~~
- ~~ARO ↔ GO mapping: do we use existing ARO-to-GO bridges as anchors?~~

## v0.1 finalized (May 2026)

### Pathogen scope

Both *E. coli* and *K. pneumoniae* are in v0.1, with distinct roles:

- ***E. coli* K-12** as the **validation** target. GO annotation is essentially saturated (EcoCyc + UniProt-GOA + experimental literature converge), giving a credible gold standard for leave-one-out recovery benchmarks. STRING coverage is deep. CARD has well-curated ARO entries.
- ***K. pneumoniae*** as the **application** target. This is where the unified annotation layer actually matters clinically — ESKAPE pathogen, sparser GO annotation, more propagation gain.

The paper structure is "method validated where ground truth is dense, applied where the question matters."

### Network

- STRING **species-level** graphs:
  - *E. coli*: taxid **562**
  - *K. pneumoniae*: taxid **573**
- v12.0 of STRING (latest as of writing).
- Edge weight = `combined_score` ∈ [0, 1000], rescaled to [0, 1] for propagation.
- Default cutoff: combined_score ≥ 700 (STRING high-confidence default). User-tunable.
- All seven STRING channels active by default; `--channels` flag restricts (useful to exclude textmining when characterizing the AMR signal).

Caveat: species-level STRING mixes proteins from multiple strain proteomes under one taxid. Protein IDs carry strain prefixes; we handle this in the network loader and report on it in the proteome background size.

### Methods

- **Primary: Random Walk with Restart (RWR)** over the weighted PPI graph. For each label *L* with seed set *S<sub>L</sub>* (proteins observed to carry *L*), compute the stationary distribution of a random walker starting from *S<sub>L</sub>* with restart probability α. Each non-seed node's score for *L* is its stationary probability. Sparse iterative solver via `scipy.sparse.linalg`.
- **Baseline: hypergeometric neighborhood enrichment.** Classical: given *L*'s neighborhood, hypergeometric test against the annotated proteome background. BH FDR correction.
- v0.2 upgrade path: GeneMANIA-style Gaussian field propagation (calibrated probabilistic output).

The `methods/` subpackage is the seam — adding a method is `methods/<name>.py` plus a single entry-point registration. The `--method` CLI flag picks between them.

### Seeds

ARO seeds: **two sources, user picks via flag**.
- `--aro-source rgi`: user supplies an RGI TSV from running CARD/RGI on their own proteome. Provides perfect/strict hits with full RGI metadata. Recommended for application work on novel genomes.
- `--aro-source card`: BLANCO uses the precomputed CARD ARO → reference-protein mapping for the species. Recommended for benchmarks and reproducible runs. This is what LOO uses.

GO seeds: UniProt-GOA GAF for the species. Evidence filtering via `--evidence` flag (`experimental`, `curated`, `all`). Default `experimental` (EXP, IDA, IPI, IMP, IGI, IEP).

### Output

Per-gene annotation cards, not per-term enrichment tables. Each gene gets:

```python
@dataclass
class GeneAnnotation:
    gene_id: str
    species: str
    observed_aro: dict[str, dict]      # aro_id -> {source, evidence}
    observed_go: dict[str, dict]       # go_id -> {evidence_code, reference}
    propagated_aro: dict[str, float]   # aro_id -> propagation score in [0, 1]
    propagated_go: dict[str, float]    # go_id -> propagation score in [0, 1]
```

Per-term scores (not a single per-gene confidence) so users can threshold downstream.

### Evaluation

**Leave-one-out GO recovery** is the headline benchmark, on E. coli.
- For each protein *P* with ≥1 observed GO term, hide *P*'s GO terms from the seed set.
- Run the method, get *P*'s predicted GO score vector.
- Score the hidden terms' ranks: precision@5, recall@10, mean reciprocal rank.

**Regulon recovery** as positive controls:
- *marRAB*, *soxRS*, *acrAB-tolC*. Seed BLANCO with one regulon member, check whether the others land in the top predicted set.

**Method comparison table** in the paper:
- Rows: method × stringency settings (evidence, channels, score cutoff).
- Columns: precision@5, recall@10, MRR.
- Reported on E. coli LOO. Justifies "why RWR" rather than asserting it.

### What's not in v0.1

- CARD co-occurrence edges (v0.2)
- BLAST-based edges (v0.3)
- Other ESKAPE pathogens beyond K. pneumoniae (v0.4)
- Web UI
- GeneMANIA / GNN methods (v0.2+)
