#!/usr/bin/env python3
"""
smoke_test.py — Deterministic Offline Verification Suite for Release v1.0.

Verifies:
  1. All 5 Table S2A 8 KB CEL header parser vectors, HWSCAN rescue, placeholder isolation,
     and Union-Find clustering via `cel_header_fingerprint.py --self-test`.
  2. Exact row counts and denominator conservation across all published TSV tables:
     - catalog_cohorts.tsv: 81 rows (71 Tier 1, 10 Tier 2; 61 families -> 56 components)
     - sample_provenance_and_endpoints.tsv: 9,808 rows (8,620 baseline, 8,560 joint)
     - hardware_clusters_591.tsv: 591 clusters
     - hardware_pairs_789.tsv: 789 pairs across 21 links
     - hardware_reuse_links_21.tsv: 21 links summing to 789 pairs and 97 affyio-verified pairs
     - clinical_conflict_rules.tsv: 20 rules (11 primary, 5 definition/dual, 4 unresolved)
     - clinical_conflict_clusters.tsv: 54 unique clusters / 68 pair-field records
  3. Exact consistency of summary JSON truth files (doppelgangR 605 ref pairs, leakage +0.0716).
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load_tsv(name: str):
    with (DATA / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    # 1. Run CEL header parser self-test
    res = subprocess.run(
        [sys.executable, str(ROOT / "scripts/cel_header_fingerprint.py"), "--self-test"],
        check=True, capture_output=True, text=True,
    )
    print(res.stdout.strip())

    # 2. Verify TSV dimensions and exact closure
    cat = load_tsv("catalog_cohorts.tsv")
    assert len(cat) == 81, len(cat)
    assert sum(1 for r in cat if r["evidence_tier"].startswith("Tier_1")) == 71
    assert sum(1 for r in cat if r["evidence_tier"].startswith("Tier_2")) == 10
    assert len({r["study_family_id"] for r in cat}) == 61
    assert len({r["hw_connected_component"] for r in cat}) == 56

    fam = load_tsv("study_families.tsv")
    assert len(fam) == 61

    samp = load_tsv("sample_provenance_and_endpoints.tsv")
    assert len(samp) == 9808
    assert sum(1 for r in samp if r["is_baseline_pretx"] == "1") == 8620
    assert sum(1 for r in samp if r["is_baseline_pretx"] == "1" and r["has_matrix_pathology"] == "1") == 8560

    cl591 = load_tsv("hardware_clusters_591.tsv")
    assert len(cl591) == 591

    pr789 = load_tsv("hardware_pairs_789.tsv")
    assert len(pr789) == 789

    ln21 = load_tsv("hardware_reuse_links_21.tsv")
    assert len(ln21) == 21
    assert sum(int(r["candidate_pairs"]) for r in ln21) == 789
    assert sum(int(r["affyio_verified_pairs"]) for r in ln21) == 97
    assert sum(int(r["affyio_discordant_pairs"]) for r in ln21) == 0

    rules = load_tsv("clinical_conflict_rules.tsv")
    assert len(rules) == 20
    members = load_tsv("clinical_conflict_clusters.tsv")
    assert len({r["array_cluster_id"] for r in members}) == 54
    assert sum(int(r["n_pair_field_records"]) for r in members) == 68

    # 3. Verify JSON summaries
    dg = json.loads((DATA / "summary_truth_json/doppelgangr_headtohead_summary.json").read_text(encoding="utf-8"))
    assert dg["exp2_full28_378pairs_605hw"]["doppelgangR_ComBat_bonf05"]["all605_tp"] == 137
    assert dg["exp2_full28_378pairs_605hw"]["gene_zscore_OF_bonf05"]["all605_tp"] == 288
    assert dg["exp1_flagship_gse20271_vs_gse25066_77pairs"]["doppelgangR_ComBat_bonf05"]["tp"] == 6

    lk = json.loads((DATA / "summary_truth_json/leakage_benchmark_summary.json").read_text(encoding="utf-8"))
    l1 = lk["maqc_tv_230_models_conditional_paired_oof"]["primary_model_nested_cv_elastic_net_logistic"]["evaluations"]["gse25055_strict_186_vs_120"]["conditional_paired_same_chips_leaked_vs_oof"]
    assert abs(l1["pure_memory_leakage_delta"] - 0.0716) < 1e-6
    assert abs(l1["within_fold_mean_paired_delta"] - 0.0487) < 1e-6

    print("ALL RELEASE v1.0 DATA & BENCHMARK SMOKE TESTS PASSED (0 ERRORS).")


if __name__ == "__main__":
    main()
