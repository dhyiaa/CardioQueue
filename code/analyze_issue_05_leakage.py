#!/usr/bin/env python3
"""Issue 5: Gene/residue-window leakage and 14-field identifier-dependence analyses."""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, train_test_split

ROOT = Path(__file__).resolve().parents[2]
CODE_DIR = ROOT / "main_cardioqueue" / "code"
sys.path.insert(0, str(CODE_DIR))

from compare_issue_01_baselines import Ranking, baseline_scores, load_historical
from analyze_issue_01_followup import curve

OUT_DIR = ROOT / "main_cardioqueue" / "analysis" / "issue_05_leakage"
LOCAL_DIR = ROOT / "data_and_results" / "alphagenome branch" / "data" / "issue_05"
SCHEMA_PATH = ROOT / "main_cardioqueue" / "analysis" / "feature_schema.json"
BRANCH = ROOT / "data_and_results" / "alphagenome branch"

SEED = 20260702
BOOT_SEED = 20261225
REPS = 2000

ID_FIELDS_14 = [
    "primary_gene",
    "dbnsfp_genename",
    "dbnsfp_Ensembl_transcriptid",
    "dbnsfp_HGVSc_VEP",
    "dbnsfp_HGVSp_VEP",
    "uniprot_accession",
    "dbnsfp_gene_name_raw",
    "dbnsfp_ensembl_transcript_raw",
    "dbnsfp_uniprot_accession_raw",
    "dbnsfp_hgvsc_vep_raw",
    "dbnsfp_hgvsp_vep_raw",
    "vep_transcript_count",
    "vep_hgvsc",
    "vep_hgvsp",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_residue(val) -> float:
    if pd.isna(val):
        return np.nan
    m = re.match(r"^(\d+)", str(val).strip())
    return float(m.group(1)) if m else np.nan


def fit_or_load(path: Path, X_tr, y_tr, w_tr, X_val, y_val, w_val, cat_cols):
    if path.exists():
        model = CatBoostClassifier()
        model.load_model(path)
        return model
    path.parent.mkdir(parents=True, exist_ok=True)
    model = CatBoostClassifier(
        iterations=1500,
        learning_rate=0.035,
        depth=6,
        l2_leaf_reg=6,
        loss_function="Logloss",
        eval_metric="PRAUC",
        random_seed=SEED,
        od_type="Iter",
        od_wait=80,
        thread_count=-1,
        allow_writing_files=False,
        verbose=False,
    )
    tr_pool = Pool(X_tr, y_tr, cat_features=cat_cols, weight=w_tr)
    val_pool = Pool(X_val, y_val, cat_features=cat_cols, weight=w_val)
    model.fit(tr_pool, eval_set=val_pool, use_best_model=True)
    model.save_model(path)
    return model


def binary_metrics(y_true: np.ndarray, scores: np.ndarray) -> dict:
    pred = scores >= 0.5
    tp = int(((y_true == 1) & pred).sum())
    fn = int(((y_true == 1) & ~pred).sum())
    tn = int(((y_true == 0) & ~pred).sum())
    fp = int(((y_true == 0) & pred).sum())
    return {
        "n": int(len(y_true)),
        "plp": int((y_true == 1).sum()),
        "blb": int((y_true == 0).sum()),
        "tp": tp,
        "fn": fn,
        "tn": tn,
        "fp": fp,
        "auroc": float(roc_auc_score(y_true, scores)),
        "auprc": float(average_precision_score(y_true, scores)),
        "sensitivity": tp / (tp + fn) if (tp + fn) else np.nan,
        "specificity": tn / (tn + fp) if (tn + fp) else np.nan,
    }


def paired_auroc_bootstrap(y: np.ndarray, s_new: np.ndarray, s_ref: np.ndarray, genes: np.ndarray, reps: int = REPS):
    rng = np.random.default_rng(BOOT_SEED)
    uniq = np.unique(genes)
    idx_by_gene = [np.flatnonzero(genes == g) for g in uniq]
    diffs = []
    for _ in range(reps):
        sampled = rng.integers(0, len(uniq), size=len(uniq))
        idx = np.concatenate([idx_by_gene[i] for i in sampled])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        diffs.append(roc_auc_score(yy, s_new[idx]) - roc_auc_score(yy, s_ref[idx]))
    diffs = np.asarray(diffs)
    return {
        "diff": float(roc_auc_score(y, s_new) - roc_auc_score(y, s_ref)),
        "ci95_low": float(np.quantile(diffs, 0.025)),
        "ci95_high": float(np.quantile(diffs, 0.975)),
        "valid_replicates": int(len(diffs)),
    }


def residue_exclusion_mask(genes_tr: np.ndarray, pos_tr: np.ndarray, genes_ev: np.ndarray, pos_ev: np.ndarray, window: int) -> np.ndarray:
    exclude = np.zeros(len(genes_tr), dtype=bool)
    ev_df = pd.DataFrame({"g": genes_ev, "p": pos_ev}).dropna(subset=["p"])
    for g, grp in ev_df.groupby("g"):
        qpos = grp["p"].to_numpy()
        tr_idx = np.flatnonzero((genes_tr == g) & np.isfinite(pos_tr))
        if len(tr_idx):
            bpos = pos_tr[tr_idx][:, None]
            hit = (np.abs(bpos - qpos[None, :]) <= window).any(axis=1)
            exclude[tr_idx[hit]] = True
    return exclude


def prepare_table(table: pd.DataFrame, schema: dict) -> pd.DataFrame:
    for col in schema["features"]:
        if col.startswith("ag_available_"):
            table[col] = pd.to_numeric(table[col], errors="coerce").fillna(0).astype(int)
    for col in schema["categorical_features"]:
        table[col] = table[col].astype("string").fillna("__MISSING__").astype(str)
    for col in schema["numeric_features"]:
        table[col] = pd.to_numeric(table[col], errors="coerce")
    return table


def run_benchmark(schema: dict):
    print("=== Running Part A: 775-allele benchmark ===", flush=True)
    features_226 = schema["features"]
    features_212 = [f for f in features_226 if f not in ID_FIELDS_14]
    assert len(features_212) == 212

    config = json.loads((BRANCH / "study_config.json").read_text())
    model_dir = ROOT / "data_and_results" / config["primary_model_dir"]
    metadata = json.loads((model_dir / "metrics.json").read_text())
    orig_pred = pd.read_csv(ROOT / "data_and_results" / config["primary_predictions"], sep="\t")
    bench_pred = pd.read_csv(BRANCH / "predictions" / "category_ablation_v1" / "predictions_ordinary.tsv", sep="\t")
    assert len(bench_pred) == 775

    split_col = metadata["split_col"]
    weight_col = metadata["weight_col"]
    train_ids = set(orig_pred.loc[orig_pred[split_col].eq("train"), "variant_id"])
    val_ids = set(orig_pred.loc[orig_pred[split_col].eq("validation"), "variant_id"])
    assert len(train_ids) == 35796 and len(val_ids) == 6317

    nonag = [f for f in features_226 if not f.startswith("ag_")]
    agcols = [f for f in features_226 if f.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_binary_label", weight_col, "vep_protein_position"}
    table_path = ROOT / "data_and_results" / metadata["input_table"]
    table = pd.read_csv(table_path, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    ag_df = pd.read_csv(BRANCH / "data" / "alphagenome_features.tsv", sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    table = table.merge(ag_df, on=["variant_id", "primary_gene"], how="left", validate="one_to_one")
    table = prepare_table(table, schema)
    table["gene_norm"] = table["primary_gene"].astype(str).str.upper()
    table["res_pos"] = table["vep_protein_position"].map(parse_residue)

    tr_df = table[table["variant_id"].isin(train_ids)].copy()
    val_df = table[table["variant_id"].isin(val_ids)].copy()
    ev_df = bench_pred[["variant_id", "evaluation_gene", "y_true", "score_c4_plus_context_with_ag"]].merge(
        table[["variant_id", "gene_norm", "res_pos"] + features_226], on="variant_id", how="left", validate="one_to_one"
    )
    assert len(ev_df) == 775

    y_ev = ev_df["y_true"].to_numpy()
    genes_ev = ev_df["gene_norm"].to_numpy()
    pos_ev = ev_df["res_pos"].to_numpy()
    s_orig = ev_df["score_c4_plus_context_with_ag"].to_numpy()

    sens_rows = []
    # Original 226
    m0 = binary_metrics(y_ev, s_orig)
    sens_rows.append({"analysis": "original_226", "subset": "all_775", "train_n": len(tr_df), "val_n": len(val_df), **m0, "diff_vs_orig226": 0.0, "ci95_low": 0.0, "ci95_high": 0.0})

    # Store predictions for LOGO comparison
    preds = {"original_226": s_orig}

    # No-ID 212
    for label, cols, tag in [("no_id_212", features_212, "ord_212")]:
        cat = [c for c in schema["categorical_features"] if c in cols]
        m = fit_or_load(
            LOCAL_DIR / f"{tag}.cbm",
            tr_df[cols], tr_df["primary_binary_label"].astype(int), tr_df[weight_col].astype(float),
            val_df[cols], val_df["primary_binary_label"].astype(int), val_df[weight_col].astype(float),
            cat,
        )
        sc = m.predict_proba(Pool(ev_df[cols], cat_features=cat))[:, 1]
        preds[label] = sc
        bm = binary_metrics(y_ev, sc)
        bt = paired_auroc_bootstrap(y_ev, sc, s_orig, genes_ev)
        sens_rows.append({"analysis": label, "subset": "all_775", "train_n": len(tr_df), "val_n": len(val_df), **bm, "diff_vs_orig226": bt["diff"], "ci95_low": bt["ci95_low"], "ci95_high": bt["ci95_high"]})

    # Residue-window exclusions (+-10, +-25)
    for w in (10, 25):
        ex_tr = residue_exclusion_mask(tr_df["gene_norm"].to_numpy(), tr_df["res_pos"].to_numpy(), genes_ev, pos_ev, w)
        ex_val = residue_exclusion_mask(val_df["gene_norm"].to_numpy(), val_df["res_pos"].to_numpy(), genes_ev, pos_ev, w)
        tr_sub = tr_df.loc[~ex_tr]
        val_sub = val_df.loc[~ex_val]
        for fset_name, cols, tag in [("226", features_226, f"ord_res{w}_226"), ("212", features_212, f"ord_res{w}_212")]:
            cat = [c for c in schema["categorical_features"] if c in cols]
            m = fit_or_load(
                LOCAL_DIR / f"{tag}.cbm",
                tr_sub[cols], tr_sub["primary_binary_label"].astype(int), tr_sub[weight_col].astype(float),
                val_sub[cols], val_sub["primary_binary_label"].astype(int), val_sub[weight_col].astype(float),
                cat,
            )
            sc = m.predict_proba(Pool(ev_df[cols], cat_features=cat))[:, 1]
            bm = binary_metrics(y_ev, sc)
            bt = paired_auroc_bootstrap(y_ev, sc, s_orig, genes_ev)
            sens_rows.append({"analysis": f"residue_pm{w}_{fset_name}", "subset": "all_775", "train_n": len(tr_sub), "val_n": len(val_sub), **bm, "diff_vs_orig226": bt["diff"], "ci95_low": bt["ci95_low"], "ci95_high": bt["ci95_high"]})
            # Also protein-mapped subset
            mapped = np.isfinite(pos_ev)
            bm_map = binary_metrics(y_ev[mapped], sc[mapped])
            bt_map = paired_auroc_bootstrap(y_ev[mapped], sc[mapped], s_orig[mapped], genes_ev[mapped])
            sens_rows.append({"analysis": f"residue_pm{w}_{fset_name}", "subset": "residue_mapped_437", "train_n": len(tr_sub), "val_n": len(val_sub), **bm_map, "diff_vs_orig226": bt_map["diff"], "ci95_low": bt_map["ci95_low"], "ci95_high": bt_map["ci95_high"]})

    # Original 226 and 212 on residue_mapped_437 for direct comparison
    mapped = np.isfinite(pos_ev)
    for label in ("original_226", "no_id_212"):
        sc = preds[label]
        bm_map = binary_metrics(y_ev[mapped], sc[mapped])
        bt_map = paired_auroc_bootstrap(y_ev[mapped], sc[mapped], s_orig[mapped], genes_ev[mapped])
        sens_rows.append({"analysis": label, "subset": "residue_mapped_437", "train_n": len(tr_df), "val_n": len(val_df), **bm_map, "diff_vs_orig226": bt_map["diff"], "ci95_low": bt_map["ci95_low"], "ci95_high": bt_map["ci95_high"]})

    # LOGO for 5 eligible benchmark genes
    logo_rows = []
    eligible_genes = ["MYBPC3", "MYH7", "SCN5A", "KCNH2", "RYR2"]
    logo_scores_226 = np.full(len(ev_df), np.nan)
    logo_scores_212 = np.full(len(ev_df), np.nan)
    for g in eligible_genes:
        tr_g = tr_df[tr_df["gene_norm"] != g]
        val_g = val_df[val_df["gene_norm"] != g]
        ev_mask = (genes_ev == g)
        ev_g = ev_df.loc[ev_mask]
        y_g = y_ev[ev_mask]
        # Original 226 and No-ID 212 in-gene
        for label in ("original_226", "no_id_212"):
            bm = binary_metrics(y_g, preds[label][ev_mask])
            logo_rows.append({"gene": g, "model": label, "train_n": len(tr_df), "val_n": len(val_df), **bm})
        # LOGO 226 and LOGO 212
        for fset_name, cols, arr, tag in [
            ("logo_226", features_226, logo_scores_226, f"ord_logo_{g}_226"),
            ("logo_212", features_212, logo_scores_212, f"ord_logo_{g}_212"),
        ]:
            cat = [c for c in schema["categorical_features"] if c in cols]
            m = fit_or_load(
                LOCAL_DIR / f"{tag}.cbm",
                tr_g[cols], tr_g["primary_binary_label"].astype(int), tr_g[weight_col].astype(float),
                val_g[cols], val_g["primary_binary_label"].astype(int), val_g[weight_col].astype(float),
                cat,
            )
            sc_g = m.predict_proba(Pool(ev_g[cols], cat_features=cat))[:, 1]
            arr[ev_mask] = sc_g
            bm = binary_metrics(y_g, sc_g)
            logo_rows.append({"gene": g, "model": fset_name, "train_n": len(tr_g), "val_n": len(val_g), **bm})

    # Pooled across the 5 LOGO genes (453 alleles)
    pooled_mask = np.isin(genes_ev, eligible_genes)
    for label, sc in [
        ("original_226", s_orig),
        ("no_id_212", preds["no_id_212"]),
        ("logo_226", logo_scores_226),
        ("logo_212", logo_scores_212),
    ]:
        bm = binary_metrics(y_ev[pooled_mask], sc[pooled_mask])
        logo_rows.append({"gene": "POOLED_5_GENES", "model": label, "train_n": np.nan, "val_n": np.nan, **bm})

    pd.DataFrame(sens_rows).to_csv(OUT_DIR / "benchmark_leakage_sensitivities.tsv", sep="\t", index=False)
    pd.DataFrame(logo_rows).to_csv(OUT_DIR / "benchmark_logo_metrics.tsv", sep="\t", index=False)
    print("Saved benchmark_leakage_sensitivities.tsv and benchmark_logo_metrics.tsv", flush=True)


def run_2020_queue(schema: dict):
    print("=== Running Part B: 2020->2026 historical queue ===", flush=True)
    features_226 = schema["features"]
    features_212 = [f for f in features_226 if f not in ID_FIELDS_14]

    # Load exact 2020 modeling table as in fit_earlier_windows.py
    TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
    LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
    AG = ROOT / "data_and_results/alphagenome branch/data/alphagenome_features.tsv"
    nonag = [c for c in features_226 if not c.startswith("ag_")]
    agcols = [c for c in features_226 if c.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_model_inclusion", "clinvar_current_class", "vep_protein_position"}
    table = pd.read_csv(TABLE, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    label = pd.read_csv(LABELS, sep="\t")
    table = table.merge(label, on="variant_id", validate="one_to_one")
    table["class_2026"] = table["clinvar_current_class"]
    extras = pd.read_csv(AG, sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    table = table.merge(extras, on=["variant_id", "primary_gene"], how="left", validate="one_to_one")
    table = prepare_table(table, schema)
    table["gene_norm"] = table["primary_gene"].astype(str).str.upper()
    table["res_pos"] = table["vep_protein_position"].map(parse_residue)

    binary_mask = table["primary_model_inclusion"].eq("include") & table["class_2020"].isin(["Benign", "Pathogenic"])
    queue_mask = table["primary_model_inclusion"].eq("include") & table["class_2020"].eq("VUS")
    y_bin = table.loc[binary_mask, "class_2020"].eq("Pathogenic").astype(int)
    tr_idx, val_idx = train_test_split(table.index[binary_mask], test_size=0.15, random_state=SEED, stratify=y_bin)
    assert len(tr_idx) == 9559 and len(val_idx) == 1688 and int(queue_mask.sum()) == 7699

    tr_df = table.loc[tr_idx].copy()
    val_df = table.loc[val_idx].copy()
    q_df = table.loc[queue_mask].copy()

    # Load frozen 2020 scores & simple baselines via compare_issue_01_baselines
    tr_b, f_b, w_b, _ = load_historical()
    base_scores, _ = baseline_scores(tr_b, f_b, w_b)
    # Align q_df to f_b order
    q_df = q_df.set_index("variant_id").loc[f_b["variant_id"]].reset_index()
    assert (q_df["variant_id"].to_numpy() == f_b["variant_id"].to_numpy()).all()

    s_orig = f_b["cq"].to_numpy()
    s_cf = base_scores["logistic_consequence_frequency"]
    s_gcf = base_scores["logistic_gene_consequence_frequency"]
    is_p = (f_b["outcome"] == "P").to_numpy()
    is_b = (f_b["outcome"] == "B").to_numpy()
    resolved_mask = is_p | is_b
    y_res = is_p[resolved_mask].astype(int)
    genes_all = f_b["gene"].to_numpy()
    genes_res = genes_all[resolved_mask]
    unit = np.ones(len(f_b))

    def eval_queue(name: str, sc: np.ndarray, tr_n: int, val_n: int):
        rp = Ranking(sc, is_p, "high")
        rb = Ranking(sc, is_b, "low")
        p500 = rp.at(unit, 500)[0]
        b500 = rb.at(unit, 500)[0]
        p5000 = rp.at(unit, 5000)[0]
        b5000 = rb.at(unit, 5000)[0]
        xs = np.linspace(0, 0.2, 201)
        mean_p20 = float(np.mean(curve(rp, unit, xs) / is_p.sum()))
        rec50 = int(np.flatnonzero(np.cumsum(rp.target) >= 0.5 * is_p.sum())[0] + 1)
        bm = binary_metrics(y_res, sc[resolved_mask])
        bt_orig = paired_auroc_bootstrap(y_res, sc[resolved_mask], s_orig[resolved_mask], genes_res)
        bt_cf = paired_auroc_bootstrap(y_res, sc[resolved_mask], s_cf[resolved_mask], genes_res)
        bt_gcf = paired_auroc_bootstrap(y_res, sc[resolved_mask], s_gcf[resolved_mask], genes_res)
        return {
            "analysis": name,
            "train_n": tr_n,
            "val_n": val_n,
            "queue_n": len(sc),
            "p500": float(p500),
            "b500": float(b500),
            "p5000": float(p5000),
            "b5000": float(b5000),
            "mean_p_0_20pct": mean_p20,
            "records_to_50pct_p": rec50,
            "resolved_auroc": bm["auroc"],
            "resolved_auprc": bm["auprc"],
            "resolved_sensitivity": bm["sensitivity"],
            "resolved_specificity": bm["specificity"],
            "auroc_diff_vs_orig226": bt_orig["diff"],
            "auroc_ci_low_vs_orig226": bt_orig["ci95_low"],
            "auroc_ci_high_vs_orig226": bt_orig["ci95_high"],
            "auroc_diff_vs_cf": bt_cf["diff"],
            "auroc_ci_low_vs_cf": bt_cf["ci95_low"],
            "auroc_ci_high_vs_cf": bt_cf["ci95_high"],
            "auroc_diff_vs_gcf": bt_gcf["diff"],
            "auroc_ci_low_vs_gcf": bt_gcf["ci95_low"],
            "auroc_ci_high_vs_gcf": bt_gcf["ci95_high"],
        }

    rows = [eval_queue("original_226", s_orig, len(tr_df), len(val_df))]

    # 1. No-ID 212 refit
    cat212 = [c for c in schema["categorical_features"] if c in features_212]
    m212 = fit_or_load(
        LOCAL_DIR / "hist2020_212.cbm",
        tr_df[features_212], tr_df["class_2020"].eq("Pathogenic").astype(int), np.ones(len(tr_df)),
        val_df[features_212], val_df["class_2020"].eq("Pathogenic").astype(int), np.ones(len(val_df)),
        cat212,
    )
    sc212 = m212.predict_proba(Pool(q_df[features_212], cat_features=cat212))[:, 1]
    rows.append(eval_queue("no_id_212", sc212, len(tr_df), len(val_df)))

    # 2. 5-fold gene-disjoint CV across all 52 genes
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=BOOT_SEED)
    fold_ids = np.zeros(len(q_df), dtype=int)
    cv_scores_226 = np.zeros(len(q_df), dtype=float)
    cv_scores_212 = np.zeros(len(q_df), dtype=float)
    fold_rows = []
    # Assign folds on resolved+queue by gene
    for fold, (_, test_idx) in enumerate(sgkf.split(q_df, is_p.astype(int), groups=genes_all)):
        fold_genes = set(genes_all[test_idx])
        fold_ids[test_idx] = fold
        tr_f = tr_df[~tr_df["gene_norm"].isin(fold_genes)]
        val_f = val_df[~val_df["gene_norm"].isin(fold_genes)]
        q_f = q_df.iloc[test_idx]
        for fset_name, cols, arr, tag in [
            ("gene_cv_226", features_226, cv_scores_226, f"hist2020_gcv_f{fold}_226"),
            ("gene_cv_212", features_212, cv_scores_212, f"hist2020_gcv_f{fold}_212"),
        ]:
            cat = [c for c in schema["categorical_features"] if c in cols]
            mf = fit_or_load(
                LOCAL_DIR / f"{tag}.cbm",
                tr_f[cols], tr_f["class_2020"].eq("Pathogenic").astype(int), np.ones(len(tr_f)),
                val_f[cols], val_f["class_2020"].eq("Pathogenic").astype(int), np.ones(len(val_f)),
                cat,
            )
            scf = mf.predict_proba(Pool(q_f[cols], cat_features=cat))[:, 1]
            arr[test_idx] = scf
            res_f = resolved_mask[test_idx]
            y_f = is_p[test_idx][res_f].astype(int)
            auroc_f = float(roc_auc_score(y_f, scf[res_f])) if (len(y_f) and y_f.min() != y_f.max()) else np.nan
            fold_rows.append({
                "fold": fold,
                "model": fset_name,
                "genes": len(fold_genes),
                "queue_n": len(test_idx),
                "plp": int(is_p[test_idx].sum()),
                "blb": int(is_b[test_idx].sum()),
                "train_n": len(tr_f),
                "val_n": len(val_f),
                "resolved_auroc": auroc_f,
            })

    rows.append(eval_queue("gene_disjoint_5fold_226", cv_scores_226, int(np.mean([r["train_n"] for r in fold_rows if r["model"] == "gene_cv_226"])), int(np.mean([r["val_n"] for r in fold_rows if r["model"] == "gene_cv_226"]))))
    rows.append(eval_queue("gene_disjoint_5fold_212", cv_scores_212, int(np.mean([r["train_n"] for r in fold_rows if r["model"] == "gene_cv_212"])), int(np.mean([r["val_n"] for r in fold_rows if r["model"] == "gene_cv_212"]))))

    # 3. Residue-window exclusions (+-10, +-25) around the 449 resolved VUS
    genes_res_pos = q_df.loc[resolved_mask, "gene_norm"].to_numpy()
    pos_res = q_df.loc[resolved_mask, "res_pos"].to_numpy()
    for w in (10, 25):
        ex_tr = residue_exclusion_mask(tr_df["gene_norm"].to_numpy(), tr_df["res_pos"].to_numpy(), genes_res_pos, pos_res, w)
        ex_val = residue_exclusion_mask(val_df["gene_norm"].to_numpy(), val_df["res_pos"].to_numpy(), genes_res_pos, pos_res, w)
        tr_sub = tr_df.loc[~ex_tr]
        val_sub = val_df.loc[~ex_val]
        for fset_name, cols, tag in [("226", features_226, f"hist2020_res{w}_226"), ("212", features_212, f"hist2020_res{w}_212")]:
            cat = [c for c in schema["categorical_features"] if c in cols]
            mr = fit_or_load(
                LOCAL_DIR / f"{tag}.cbm",
                tr_sub[cols], tr_sub["class_2020"].eq("Pathogenic").astype(int), np.ones(len(tr_sub)),
                val_sub[cols], val_sub["class_2020"].eq("Pathogenic").astype(int), np.ones(len(val_sub)),
                cat,
            )
            scr = mr.predict_proba(Pool(q_df[cols], cat_features=cat))[:, 1]
            rows.append(eval_queue(f"residue_pm{w}_{fset_name}", scr, len(tr_sub), len(val_sub)))

    pd.DataFrame(rows).to_csv(OUT_DIR / "historical_2020_leakage_sensitivities.tsv", sep="\t", index=False)
    pd.DataFrame(fold_rows).to_csv(OUT_DIR / "historical_2020_gene_cv_folds.tsv", sep="\t", index=False)
    print("Saved historical_2020_leakage_sensitivities.tsv and historical_2020_gene_cv_folds.tsv", flush=True)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LOCAL_DIR.mkdir(parents=True, exist_ok=True)
    schema = json.loads(SCHEMA_PATH.read_text())
    run_benchmark(schema)
    run_2020_queue(schema)

    manifest = {
        "protocol_sha256": sha256(OUT_DIR / "PROTOCOL.md"),
        "code_sha256": sha256(Path(__file__)),
        "seed": SEED,
        "bootstrap_seed": BOOT_SEED,
        "bootstrap_replicates": REPS,
        "id_fields_removed": ID_FIELDS_14,
        "outputs": {
            name: sha256(OUT_DIR / name)
            for name in (
                "benchmark_leakage_sensitivities.tsv",
                "benchmark_logo_metrics.tsv",
                "historical_2020_leakage_sensitivities.tsv",
                "historical_2020_gene_cv_folds.tsv",
            )
        },
    }
    (OUT_DIR / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Issue 5 complete; MANIFEST.json written.", flush=True)


if __name__ == "__main__":
    main()
