#!/usr/bin/env python3
"""Issues 11 & 19: AlphaGenome coverage/strata (226 vs 210) and ClinGen validity/LOF mechanism."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parents[2]
CODE_DIR = ROOT / "main_cardioqueue" / "code"
sys.path.insert(0, str(CODE_DIR))

from compare_issue_01_baselines import Ranking, baseline_scores, load_historical

OUT_DIR = ROOT / "main_cardioqueue" / "analysis" / "issues_11_15_19"
BRANCH = ROOT / "data_and_results" / "alphagenome branch"
SCHEMA_PATH = ROOT / "main_cardioqueue" / "analysis" / "feature_schema.json"
CLINGEN_PATH = ROOT / "data_and_results" / "datasets" / "feature_sources" / "clingen" / "interim" / "clingen_modeling_features.tsv"
TABLE_2020 = ROOT / "data_and_results" / "datasets" / "modeling" / "ready" / "modeling_table_temporal_clinvar_2024.tsv"
LABELS_2020 = BRANCH / "data" / "earlier_window_labels.tsv"
AG_PATH = BRANCH / "data" / "alphagenome_features.tsv"
ORD_PRED = BRANCH / "predictions" / "category_ablation_v1" / "predictions_ordinary.tsv"

SEED = 20260702
BOOT_SEED = 20261230
REPS = 2000


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as s:
        for chunk in iter(lambda: s.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def paired_auroc_boot(y: np.ndarray, s1: np.ndarray, s0: np.ndarray, genes: np.ndarray):
    if len(y) == 0 or (y == 1).sum() < 10 or (y == 0).sum() < 10 or len(np.unique(genes)) < 5:
        return np.nan, np.nan, np.nan, 0, False
    rng = np.random.default_rng(BOOT_SEED)
    uniq = np.unique(genes)
    idx_by_gene = [np.flatnonzero(genes == g) for g in uniq]
    diffs = []
    for _ in range(REPS):
        sampled = rng.integers(0, len(uniq), size=len(uniq))
        idx = np.concatenate([idx_by_gene[i] for i in sampled])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        diffs.append(roc_auc_score(yy, s1[idx]) - roc_auc_score(yy, s0[idx]))
    diffs = np.asarray(diffs)
    return (
        float(roc_auc_score(y, s1) - roc_auc_score(y, s0)),
        float(np.quantile(diffs, 0.025)),
        float(np.quantile(diffs, 0.975)),
        int(len(diffs)),
        True,
    )


def run_issue_11(q_df, tr_df, val_df, schema):
    print("=== Running Issue 11: AlphaGenome coverage & strata ===", flush=True)
    ag_avail_cols = [c for c in schema["features"] if c.startswith("ag_available_")]
    assert len(ag_avail_cols) == 6

    def cov_row(name: str, df: pd.DataFrame):
        comp = df[ag_avail_cols].sum(axis=1)
        row = {
            "cohort": name,
            "n": len(df),
            "complete_6_of_6": int((comp == 6).sum()),
            "complete_pct": float((comp == 6).mean() * 100),
            "any_modality": int((comp > 0).sum()),
            "zero_modalities": int((comp == 0).sum()),
        }
        for c in ag_avail_cols:
            row[c] = int((df[c] == 1).sum())
        return row

    cov_rows = [
        cov_row("2020_train", tr_df),
        cov_row("2020_validation", val_df),
        cov_row("2020_queue_all", q_df),
        cov_row("2020_resolved_binary", q_df[q_df["outcome"].isin(["P", "B"])]),
        cov_row("2020_still_vus", q_df[q_df["outcome"] == "V"]),
        cov_row("2020_other_unavailable", q_df[q_df["outcome"] == "O"]),
    ]
    pd.DataFrame(cov_rows).to_csv(OUT_DIR / "issue11_alphagenome_coverage.tsv", sep="\t", index=False)

    # Score matched 210-input model
    nonag = [c for c in schema["features"] if not c.startswith("ag_")]
    cat210 = [c for c in schema["categorical_features"] if c in nonag]
    m210 = CatBoostClassifier()
    m210.load_model(BRANCH / "data" / "earlier_window_models" / "2020_2026_210.cbm")
    q_df["s210"] = m210.predict_proba(Pool(q_df[nonag], cat_features=cat210))[:, 1]
    q_df["ag_complete"] = (q_df[ag_avail_cols].sum(axis=1) == 6)

    strata = [
        ("all_queue", np.ones(len(q_df), dtype=bool)),
        ("ag_complete_6_of_6", q_df["ag_complete"].to_numpy()),
        ("ag_incomplete_or_missing", ~q_df["ag_complete"].to_numpy()),
        ("missense_variant", q_df["vep_consequence"].eq("missense_variant").to_numpy()),
        ("splice_region_variant", q_df["vep_consequence"].eq("splice_region_variant").to_numpy()),
        ("synonymous_variant", q_df["vep_consequence"].eq("synonymous_variant").to_numpy()),
        ("intron_variant", q_df["vep_consequence"].eq("intron_variant").to_numpy()),
        ("canonical_splice", q_df["vep_consequence"].isin(["splice_donor_variant", "splice_acceptor_variant"]).to_numpy()),
        ("noncoding_utr_intron_nc", q_df["vep_consequence"].isin(["3_prime_UTR_variant", "5_prime_UTR_variant", "intron_variant", "non_coding_transcript_exon_variant"]).to_numpy()),
        ("splicing_plus_synonymous", q_df["vep_consequence"].isin(["splice_region_variant", "splice_donor_variant", "splice_acceptor_variant", "synonymous_variant"]).to_numpy()),
    ]
    st_rows = []
    for sname, mask in strata:
        sub = q_df.loc[mask].copy()
        res = sub["outcome"].isin(["P", "B"]).to_numpy()
        y_res = (sub.loc[res, "outcome"] == "P").astype(int).to_numpy()
        s226_res = sub.loc[res, "cq"].to_numpy()
        s210_res = sub.loc[res, "s210"].to_numpy()
        g_res = sub.loc[res, "gene"].to_numpy()
        au226 = float(roc_auc_score(y_res, s226_res)) if (len(y_res) and y_res.min() != y_res.max()) else np.nan
        au210 = float(roc_auc_score(y_res, s210_res)) if (len(y_res) and y_res.min() != y_res.max()) else np.nan
        diff, lo, hi, nval, elig = paired_auroc_boot(y_res, s226_res, s210_res, g_res)
        # Local 20% budget recovery
        k20 = max(1, int(np.ceil(0.20 * len(sub))))
        unit = np.ones(len(sub))
        p_tot = int((sub["outcome"] == "P").sum())
        b_tot = int((sub["outcome"] == "B").sum())
        p226 = Ranking(sub["cq"].to_numpy(), (sub["outcome"] == "P").to_numpy(), "high").at(unit, k20)[0] if p_tot else 0.0
        p210 = Ranking(sub["s210"].to_numpy(), (sub["outcome"] == "P").to_numpy(), "high").at(unit, k20)[0] if p_tot else 0.0
        b226 = Ranking(sub["cq"].to_numpy(), (sub["outcome"] == "B").to_numpy(), "low").at(unit, k20)[0] if b_tot else 0.0
        b210 = Ranking(sub["s210"].to_numpy(), (sub["outcome"] == "B").to_numpy(), "low").at(unit, k20)[0] if b_tot else 0.0
        st_rows.append({
            "cohort": "historical_2020",
            "stratum": sname,
            "n": len(sub),
            "genes": int(sub["gene"].nunique()),
            "plp": p_tot,
            "blb": b_tot,
            "still_vus": int((sub["outcome"] == "V").sum()),
            "other": int((sub["outcome"] == "O").sum()),
            "ag_complete_n": int(sub["ag_complete"].sum()),
            "auroc_226": au226,
            "auroc_210": au210,
            "auroc_diff_226_minus_210": diff,
            "ci95_low": lo,
            "ci95_high": hi,
            "interval_eligible": elig,
            "valid_replicates": nval,
            "local_20pct_budget": k20,
            "p_found_226": p226,
            "p_found_210": p210,
            "b_found_226": b226,
            "b_found_210": b210,
        })
    pd.DataFrame(st_rows).to_csv(OUT_DIR / "issue11_alphagenome_strata.tsv", sep="\t", index=False)


def run_issue_19(q_df, schema):
    print("=== Running Issue 19: ClinGen gene-disease validity & LOF mechanism ===", flush=True)
    cg = pd.read_csv(
        CLINGEN_PATH,
        sep="\t",
        usecols=["primary_gene", "clingen_gene_validity_max_classification", "clingen_gene_validity_has_definitive_strong", "clingen_haploinsufficiency_score"],
    )
    cg["gene"] = cg["primary_gene"].astype(str).str.upper()
    cg = cg.groupby("gene", as_index=False).first()[["gene", "clingen_gene_validity_max_classification", "clingen_gene_validity_has_definitive_strong", "clingen_haploinsufficiency_score"]]
    assert len(cg) == 60

    q_df = q_df.merge(cg, on="gene", how="left", validate="many_to_one")
    ord_df = pd.read_csv(ORD_PRED, sep="\t")
    ord_df["gene"] = ord_df["evaluation_gene"].astype(str).str.upper()
    ord_df = ord_df.merge(cg, on="gene", how="left", validate="many_to_one")

    # 1. 60-gene ClinGen validity & HI inventory
    g_q = q_df.groupby("gene", as_index=False).agg(
        hist2020_n=("variant_id", "count"),
        hist2020_plp=("outcome", lambda s: int((s == "P").sum())),
        hist2020_blb=("outcome", lambda s: int((s == "B").sum())),
    )
    g_o = ord_df.groupby("gene", as_index=False).agg(
        bench_n=("variant_id", "count"),
        bench_plp=("y_true", lambda s: int((s == 1).sum())),
        bench_blb=("y_true", lambda s: int((s == 0).sum())),
    )
    inv = cg.merge(g_q, on="gene", how="left").merge(g_o, on="gene", how="left").fillna(0)
    for col in ["hist2020_n", "hist2020_plp", "hist2020_blb", "bench_n", "bench_plp", "bench_blb"]:
        inv[col] = inv[col].astype(int)
    inv.to_csv(OUT_DIR / "issue19_clingen_gene_validity_inventory.tsv", sep="\t", index=False)

    # 2. Validity strata performance (Definitive/Strong vs Other/Uncurated) in 2020 queue & 775 benchmark
    val_rows = []
    for label, mask in [
        ("Definitive_or_Strong", q_df["clingen_gene_validity_has_definitive_strong"].fillna(False).to_numpy()),
        ("Moderate_Limited_Disputed_Refuted_Uncurated", ~q_df["clingen_gene_validity_has_definitive_strong"].fillna(False).to_numpy()),
    ]:
        sub = q_df.loc[mask]
        res = sub["outcome"].isin(["P", "B"]).to_numpy()
        y_res = (sub.loc[res, "outcome"] == "P").astype(int).to_numpy()
        s_cq = sub.loc[res, "cq"].to_numpy()
        s_cf = sub.loc[res, "s_cf"].to_numpy()
        s_gcf = sub.loc[res, "s_gcf"].to_numpy()
        g_res = sub.loc[res, "gene"].to_numpy()
        d_cf, lo_cf, hi_cf, n_cf, el_cf = paired_auroc_boot(y_res, s_cq, s_cf, g_res)
        d_gcf, lo_gcf, hi_gcf, n_gcf, el_gcf = paired_auroc_boot(y_res, s_cq, s_gcf, g_res)
        val_rows.append({
            "cohort": "historical_2020",
            "validity_group": label,
            "genes": int(sub["gene"].nunique()),
            "n": len(sub),
            "plp": int((sub["outcome"] == "P").sum()),
            "blb": int((sub["outcome"] == "B").sum()),
            "still_vus": int((sub["outcome"] == "V").sum()),
            "other": int((sub["outcome"] == "O").sum()),
            "auroc_cq": float(roc_auc_score(y_res, s_cq)) if (len(y_res) and y_res.min() != y_res.max()) else np.nan,
            "auroc_cf": float(roc_auc_score(y_res, s_cf)) if (len(y_res) and y_res.min() != y_res.max()) else np.nan,
            "auroc_gcf": float(roc_auc_score(y_res, s_gcf)) if (len(y_res) and y_res.min() != y_res.max()) else np.nan,
            "diff_vs_cf": d_cf, "ci95_low_cf": lo_cf, "ci95_high_cf": hi_cf,
            "diff_vs_gcf": d_gcf, "ci95_low_gcf": lo_gcf, "ci95_high_gcf": hi_gcf,
            "interval_eligible": el_cf,
        })

    for label, mask in [
        ("Definitive_or_Strong", ord_df["clingen_gene_validity_has_definitive_strong"].fillna(False).to_numpy()),
        ("Moderate_Limited_Disputed_Refuted_Uncurated", ~ord_df["clingen_gene_validity_has_definitive_strong"].fillna(False).to_numpy()),
    ]:
        sub = ord_df.loc[mask]
        y = sub["y_true"].to_numpy()
        s_cq = sub["score_c4_plus_context_with_ag"].to_numpy()
        val_rows.append({
            "cohort": "classified_benchmark",
            "validity_group": label,
            "genes": int(sub["gene"].nunique()),
            "n": len(sub),
            "plp": int((y == 1).sum()),
            "blb": int((y == 0).sum()),
            "still_vus": 0,
            "other": 0,
            "auroc_cq": float(roc_auc_score(y, s_cq)) if (len(y) and y.min() != y.max()) else np.nan,
            "auroc_cf": np.nan, "auroc_gcf": np.nan,
            "diff_vs_cf": np.nan, "ci95_low_cf": np.nan, "ci95_high_cf": np.nan,
            "diff_vs_gcf": np.nan, "ci95_low_gcf": np.nan, "ci95_high_gcf": np.nan,
            "interval_eligible": False,
        })
    pd.DataFrame(val_rows).to_csv(OUT_DIR / "issue19_validity_strata_metrics.tsv", sep="\t", index=False)

    # 3. Truncating variants stratified by ClinGen Haploinsufficiency (LOF) score
    trunc_set = {"frameshift_variant", "stop_gained", "splice_donor_variant", "splice_acceptor_variant", "start_lost"}
    q_trunc = q_df[q_df["vep_consequence"].isin(trunc_set)].copy()
    q_trunc["hi_group"] = np.where(q_trunc["clingen_haploinsufficiency_score"] == 3.0, "HI_score_3_sufficient_LOF", "HI_score_other_or_missing")
    t_rows = []
    for grp, sub in q_trunc.groupby("hi_group"):
        hi_side = sub["cq"] >= 0.5
        t_rows.append({
            "cohort": "historical_2020_truncating",
            "hi_group": grp,
            "n": len(sub),
            "genes": int(sub["gene"].nunique()),
            "plp": int((sub["outcome"] == "P").sum()),
            "blb": int((sub["outcome"] == "B").sum()),
            "still_vus": int((sub["outcome"] == "V").sum()),
            "other": int((sub["outcome"] == "O").sum()),
            "score_ge_0.5": int(hi_side.sum()),
            "plp_ge_0.5": int(((sub["outcome"] == "P") & hi_side).sum()),
            "blb_ge_0.5": int(((sub["outcome"] == "B") & hi_side).sum()),
            "still_vus_ge_0.5": int(((sub["outcome"] == "V") & hi_side).sum()),
        })
    pd.DataFrame(t_rows).to_csv(OUT_DIR / "issue19_truncating_by_hi_mechanism.tsv", sep="\t", index=False)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    schema = json.loads(SCHEMA_PATH.read_text())
    tr_b, f_b, w_b, _ = load_historical()
    base_scores, _ = baseline_scores(tr_b, f_b, w_b)

    # Load full 2020 queue with all 226 features
    agcols = [c for c in schema["features"] if c.startswith("ag_")]
    nonag = [c for c in schema["features"] if not c.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_model_inclusion", "clinvar_current_class"}
    t = pd.read_csv(TABLE_2020, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    lbl = pd.read_csv(LABELS_2020, sep="\t")
    t = t.merge(lbl, on="variant_id", validate="one_to_one")
    t = t[t["primary_model_inclusion"] == "include"].copy()
    extras = pd.read_csv(AG_PATH, sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    t = t.merge(extras, on=["variant_id", "primary_gene"], how="left", validate="one_to_one")
    for c in agcols:
        if c.startswith("ag_available_"):
            t[c] = pd.to_numeric(t[c], errors="coerce").fillna(0).astype(int)
    for c in schema["categorical_features"]:
        t[c] = t[c].astype("string").fillna("__MISSING__").astype(str)
    for c in schema["numeric_features"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")

    binary_mask = t["class_2020"].isin(["Benign", "Pathogenic"])
    y_bin = t.loc[binary_mask, "class_2020"].eq("Pathogenic").astype(int)
    tr_idx, val_idx = train_test_split(t.index[binary_mask], test_size=0.15, random_state=SEED, stratify=y_bin)
    tr_df = t.loc[tr_idx].copy()
    val_df = t.loc[val_idx].copy()
    q_df = t[t["class_2020"] == "VUS"].copy().set_index("variant_id").loc[f_b["variant_id"]].reset_index()
    q_df["gene"] = f_b["gene"].to_numpy()
    q_df["outcome"] = f_b["outcome"].to_numpy()
    q_df["cq"] = f_b["cq"].to_numpy()
    q_df["s_cf"] = base_scores["logistic_consequence_frequency"]
    q_df["s_gcf"] = base_scores["logistic_gene_consequence_frequency"]

    run_issue_11(q_df, tr_df, val_df, schema)
    run_issue_19(q_df, schema)
    print("Issues 11 & 19 complete.", flush=True)


if __name__ == "__main__":
    main()
