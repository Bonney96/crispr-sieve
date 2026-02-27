# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**crispr-sieve** is a bioinformatics ML pipeline for distinguishing genuine CRISPR-induced indels from sequencing artifacts in Next-Generation Sequencing (NGS) data. The core task is binary classification: true CRISPR edit (Label 1) vs. sequencing artifact (Label 0).

The research specification is in `CRISPR Indel Detection Synergies.md`. This document defines the full algorithmic strategy, dataset, feature engineering approach, and model architecture.

## Current State

Source code not yet written. `find_edited_reads.py` is the incumbent script (read-only baseline).
`ROADMAP.md` defines the full architecture, diffusion levels, and repository layout.
When code is added, update this file with build/test commands (`pixi run test`, `pixi run stub`, etc.).

## Integration with nf-core/scge

`find_edited_reads.py` is the existing indel detection script in nf-core/scge. It processes WGS
DRAGEN tumor-normal BAMs and emits a TSV with these columns:

```
Cluster  Chromosome  Start  End  Ontarget  Gene  indel_type  indel_fraction
indel_allele_fraction  indel_size  indel_bases  num_edited  num_control
total_edited  total_control  significance  prediction  probability  model_info
```

crispr-sieve runs **downstream** of `find_edited_reads.py` and enriches that TSV by appending
`sieve_score`, `sieve_label`, and optionally `shap_report_path`. Existing columns are untouched
so the scge report requires no changes.

The existing `predict_reads_at_position` function extracts 17 read-level features from pysam
reads and scores them with a `.pkl` sklearn model. crispr-sieve replaces that model with XGBoost
trained on the full 23-feature set while reusing the CIGAR/SA/softclip detection logic verbatim
(refactored into `sieve/io/cram.py`).

**Critical WGS constraint:** crispr-sieve targets WGS DRAGEN data. CRISPResso2, CRISPECTOR 2.0,
and ampliCan are amplicon/ECS-optimized and are **excluded** from the WGS deployment profile.

## Target Architecture

### Data

- **Input:** CRAM files (2–6 GB) from Enriched Capture Sequencing (ECS) of 43 edited samples across AAVS1 and CART cohorts (NS0011, NS0027, NS0065)
- **Ground truth labeling:** indel fraction ≥5% in edited sample AND <1% in matched unedited control = Label 1; otherwise Label 0
- **Hard negatives:** cross-sample negatives from predicted-but-unedited loci improve artifact discrimination

### Tool Stack (WGS-Appropriate)

| Concern | Tool | Notes |
|---|---|---|
| Read parsing | **pysam** | CIGAR/SA/softclip logic from `find_edited_reads.py` |
| VCF I/O | **cyvcf2** | Faster than `pysam.VariantFile` |
| Repair prediction | **InDelphi + FORECasT** | Pure Python; WGS-compatible sequence inputs |
| Off-target scoring | **CRISPR-Net** | Subprocess wrapper; cleavage probability |
| ML classifier | **XGBoost + scikit-learn** | `.pkl`-compatible with existing model |
| Explainability | **SHAP** | Per-site feature attributions |
| Pipeline | **Nextflow DSL2** | nf-core module; `stub` mode supported |
| Environments | **pixi** | `pixi.toml` lockfile; `[feature.*]` blocks |
| Testing | **pytest** | Synthetic BAM fixtures via pysam |

**Not used for WGS (amplicon/ECS only):** CRISPResso2, CRISPECTOR 2.0, ampliCan

### Feature Engineering

Three tiers on top of the 17 baseline features from `find_edited_reads.py`:

**Tier 2 — CIGAR/Phred (new):**
| Feature | Source | Description |
|---|---|---|
| `strand_bias_score` | CIGAR strand | Forward vs. reverse read asymmetry; asymmetry → PCR artifact |
| `phred_confidence` | Read quality | Mean base quality at indel position |
| `homopolymer_length` | Sequence context | Run length at/near indel; ≥4 = high artifact risk |

**Tier 3 — Repair priors (`sieve/features/repair.py`):**
| Feature | Source | Description |
|---|---|---|
| `predicted_repair_match` | InDelphi + FORECasT | Top-probability outcome vs. observed indel |
| `repair_entropy` | InDelphi + FORECasT | Outcome distribution entropy; low entropy = MMEJ |

**Tier 4 — Off-target prior (`sieve/features/offtarget.py`):**
| Feature | Source | Description |
|---|---|---|
| `off_target_cleavage_prob` | CRISPR-Net | Biophysical cleavage probability; low = artifact |

### Repair Prediction Models (WGS-compatible)

- **InDelphi**: neural net + k-NN; MMEJ thermodynamics from exact sequence context
- **FORECasT**: sequence-context repair outcome predictor

**Not used for WGS:** Apindel (requires amplicon read depth), DeepIndel, X-CRISP

### Final Classifier

- Input: 23-feature matrix (17 baseline + 6 new)
- Model: **XGBoost** (binary-compatible with existing `.pkl` sklearn format)
- Validation: leave-one-donor-out cross-validation
- Metric: ROC-AUC > existing `.pkl` model = acceptance criterion
- Explainability: SHAP per-site feature attributions

## Domain Knowledge

- Cas9 cleavage occurs **3–4 bp upstream of the PAM**; indels distant from this coordinate are suspect
- True edits appear on **both strands** (no severe strand bias); strong asymmetry → PCR artifact
- **Homopolymer runs** (≥4 identical bases) cause polymerase slippage artifacts that structurally mimic real edits
- MMEJ repair outcomes are **thermodynamically predictable** from flanking microhomology sequences
- Low `repair_entropy` = deterministic MMEJ = strong positive prior for true edit
- Multiplexed editing (e.g., NS0011 with 21 simultaneous targets) introduces chromosomal translocation risk; detect via chimeric reads and soft-clipping in CIGAR strings
- For WGS, CRISPECTOR's Bayesian framework is not used; the same Bayesian intuition is approximated by `off_target_cleavage_prob` from CRISPR-Net
