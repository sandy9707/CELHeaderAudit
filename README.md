# CELHeaderAudit: 8 KB CEL Header Fingerprinting & Neoadjuvant Breast Cancer Provenance Audit

Code and FAIR-indexed data release accompanying the manuscript:

> **Header Fingerprinting for Auditing Microarray Reuse and Validation Leakage in Neoadjuvant Breast Cancer Cohorts**  
> Tai Huang<sup>1,2</sup>, Kai Hou<sup>1,2</sup>, Ge-Liang Liu<sup>1,2</sup>, Qing Feng<sup>1,2</sup>, Yang Wang<sup>1,2,\*</sup>, Peifeng He<sup>1,2,\*</sup>  
> <sup>1</sup> School of Management, Shanxi Medical University, Taiyuan, China  
> <sup>2</sup> Shanxi Key Laboratory of AI-Enhanced Clinical Decision Support, Shanxi Medical University, Taiyuan, China  
> *\*Co-corresponding authors: Yang Wang (`wy15200099003@163.com`), Peifeng He (`hepeifeng2006@126.com`)*

## Overview

Pooling public NCBI GEO breast cancer microarrays without auditing raw scan provenance silently leaks physical Affymetrix chips across studies—even when CEL filenames collapse to GSM accessions (`GSM*.CEL.gz`) or probe intensities are re-summarized across non-linear algorithms (dChip v1.3, RMA, MAS 5.0). This repository provides:

1. **`scripts/cel_header_fingerprint.py`**: A lightweight, domain-independent Python CLI that fetches only the opening 8 KB (`Range: bytes=0-8191`) of compressed `.CEL.gz` archives over HTTPS, parses Affymetrix `v3_ASCII`, `v4_BINARY`, and Command Console (`Calvin_CC`) headers in memory, isolates anonymized placeholders, rescues manual barcode edits via `(grid, scan_timestamp, scanner_serial)` keys, and clusters cross-series physical reuse before matrix download (99.91% bandwidth savings across 467 colorectal GPL570 arrays).
2. **`scripts/verify_affyio_stratified.R`**: Full-chip probe verification using Bioconductor `affyio` (`1.68.0`), classifying pairs as `BIT_IDENTICAL_CEL`, `PROBE_EXACT_IDENTICAL_DIFF_HEADER_OR_FMT`, `PROBE_FLOAT32_ROUNDING_IDENTICAL_v3_v4`, or `DIVERGENT`.
3. **`scripts/run_doppelgangr_benchmark.R`**: Expression-only head-to-head benchmark comparing Bioconductor `doppelgangR` (`1.26.0`, ComBat + `atanh` skew-*t* `outlierFinder`) and within-cohort gene-wise z-scoring across all 28 `GSE205568` cohorts (378 cross-cohort pairs; 605 header-defined Affymetrix reference pairs).
4. **`data/`**: The locked Release v1.0 curated catalog of **81 neoadjuvant breast cancer cohorts** (71 Tier 1, 10 Tier 2; 61 study families → 56 hardware-independent components), **9,808 sample-level provenance rows** across 67 constituent Tier-1 cohorts (8,620 baseline; 8,560 joint baseline + pathology), **591 Affymetrix hardware clusters (789 pairs across 21 links)**, **20 clinical reconciliation rules**, and frozen benchmark truth JSONs.

## Quick Start & Offline Self-Test

```bash
# 1. Verify the 8 KB CEL parser test vectors and all Release v1.0 tables offline
python3 scripts/smoke_test.py

# 2. Run the standalone 8 KB CEL parser self-test directly
python3 scripts/cel_header_fingerprint.py --self-test

# 3. Fingerprint a custom manifest (TSV columns: series, gsm, url_or_path)
python3 scripts/cel_header_fingerprint.py \
  --manifest your_cel_manifest.tsv \
  --out-prefix results/audit_run \
  --workers 4
```

### Full-Chip Verification & `doppelgangR` Benchmark (R / Bioconductor)

```bash
# Full-chip affyio verification (requires Bioconductor affyio >= 1.68.0)
Rscript scripts/verify_affyio_stratified.R manifest.tsv cel_dir/ affyio_results.tsv

# Expression-only doppelgangR vs gene-wise z-score benchmark (requires doppelgangR 1.26.0, sva, Biobase, BiocParallel)
Rscript scripts/run_doppelgangr_benchmark.R geo_expr_Noncorrected.tsv geo_clin_Noncorrected.tsv results_doppelgangr/ 4
```

## Repository Contents

| Path | Description |
| :--- | :--- |
| `scripts/cel_header_fingerprint.py` | Standalone 8 KB HTTP-Range & local CEL header parser + Union-Find clustering CLI |
| `scripts/verify_affyio_stratified.R` | Full-chip Bioconductor `affyio` probe/mask/outlier verification script |
| `scripts/run_doppelgangr_benchmark.R` | Pairwise expression-only `doppelgangR` (ComBat) vs gene-wise z-score benchmark |
| `scripts/smoke_test.py` | Deterministic offline verification of parser test vectors and published tables |
| `data/catalog_cohorts.tsv` | Complete 81-cohort neoadjuvant breast cancer catalog (Table S6) |
| `data/study_families.tsv` | 61 nominal study families mapped to 56 hardware-independent components |
| `data/sample_provenance_and_endpoints.tsv` | 9,808 sample-level provenance rows across 67 constituent Tier-1 cohorts |
| `data/hardware_reuse_links_21.tsv` | 21 cross-series Affymetrix links (789 candidate pairs; 97 `affyio`-verified, 0 discordant) |
| `data/hardware_clusters_591.tsv` | 591 Affymetrix candidate duplicate clusters across 68 GEO Series |
| `data/hardware_pairs_789.tsv` | 789 ordered cross-series Affymetrix candidate duplicate pairs |
| `data/clinical_conflict_rules.tsv` | 20 provenance-tiered clinical reconciliation rules (Table S4) |
| `data/clinical_conflict_clusters.tsv` | 54 unique named conflict clusters covering 68 pair-field records |
| `data/compendium_comparison_summary.tsv` | Row-level audit of `GSE205568` and `curatedBreastData` |
| `data/doppelgangr_fixed_threshold_sweep.tsv` | Fixed correlation cutoff sweep across 6,584,829 cross-cohort sample pairs |
| `data/doppelgangr_stress_tests.tsv` | 31 controlled stress-test runs (overlap fraction, small cohorts, ER subtype skew) |
| `data/summary_truth_json/` | Six frozen JSON summary files backing Tables 1–4 and S1–S8 |
| `CHECKSUMS.sha256` | SHA-256 integrity manifest for all files in this release |

## License & Funding

- **Code**: MIT License (`LICENSE`).
- **Curated Public Metadata Tables**: Creative Commons Attribution 4.0 International (`LICENSE-DATA`).
- **Funding**: Supported by the National Natural Science Foundation of China (Grant No. 72474125) and the Shanxi Key Laboratory Project (Shanxi Key Laboratory of AI-Enhanced Clinical Decision Support; Grant No. 202504010931026).
