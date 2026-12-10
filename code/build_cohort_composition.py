#!/usr/bin/env python3
"""Build aggregate registry/training composition tables and manuscript figures."""
from figure_style import save_publication_figure
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
REGISTRY = PROJECT / "data_and_results/datasets/modeling/ready/modeling_table_with_splits_weights_hiro_emerge_rescued.tsv"
EXPANDED = PROJECT / "data_and_results/datasets/external_validation_candidates/expanded_external_2026/modeling_table_expanded_external_annotated.tsv"
TABLES = ROOT / "tables"
FIGURES = ROOT / "figures"
for folder in (TABLES, FIGURES):
    folder.mkdir(exist_ok=True)

cols = ["variant_id", "primary_gene", "model_label_3class", "vep_worst_consequence"]
registry = pd.read_csv(REGISTRY, sep="\t", usecols=cols, low_memory=False)
expanded = pd.read_csv(EXPANDED, sep="\t", usecols=cols + ["split_source_heldout"], low_memory=False)
training = expanded.loc[expanded.split_source_heldout.eq("train"), cols].copy()
assert len(registry) == 85677 and len(training) == 35796
assert registry.variant_id.is_unique and training.variant_id.is_unique
joined = training.merge(registry, on="variant_id", validate="one_to_one", suffixes=("_train", "_registry"))
assert len(joined) == len(training)
for col in cols[1:]:
    assert joined[f"{col}_train"].fillna("").equals(joined[f"{col}_registry"].fillna(""))

def label(value):
    return {"Benign": "B/LB", "Pathogenic": "P/LP", "VUS": "VUS"}.get(str(value), "Other / unavailable")

def consequence(value):
    x = str(value)
    if x == "missense_variant": return "Missense"
    if x == "synonymous_variant": return "Synonymous"
    if x == "frameshift_variant": return "Frameshift"
    if x == "stop_gained": return "Stop gained"
    if x in ("splice_donor_variant", "splice_acceptor_variant"): return "Canonical splice"
    if x == "splice_region_variant": return "Splice region"
    if x in ("intron_variant", "non_coding_transcript_exon_variant", "3_prime_UTR_variant",
             "5_prime_UTR_variant", "upstream_gene_variant", "downstream_gene_variant",
             "intergenic_variant"): return "Intronic / UTR / other noncoding"
    if x in ("nan", "", "None"): return "No recorded consequence"
    return "Other coding"

label_order = ["B/LB", "VUS", "P/LP", "Other / unavailable"]
consequence_order = ["Missense", "Synonymous", "Frameshift", "Stop gained", "Other coding",
                     "Canonical splice", "Splice region", "Intronic / UTR / other noncoding",
                     "No recorded consequence"]
rows = []
for cohort, frame in [("Source registry", registry), ("Final training", training)]:
    for axis, series, order in [("Clinical label", frame.model_label_3class.map(label), label_order),
                                ("Worst VEP consequence", frame.vep_worst_consequence.map(consequence), consequence_order)]:
        counts = series.value_counts()
        assert sum(int(counts.get(cat, 0)) for cat in order) == len(frame)
        rows.extend(dict(cohort=cohort, axis=axis, category=cat, count=int(counts.get(cat, 0)),
                         cohort_n=len(frame)) for cat in order)
composition = pd.DataFrame(rows)
composition.to_csv(TABLES / "Table_S12_registry_training_composition.tsv", sep="\t", index=False)

def gene_counts(frame):
    return frame.primary_gene.fillna("Unassigned").astype(str).str.upper().value_counts()
r_genes, t_genes = gene_counts(registry), gene_counts(training)
genes = pd.DataFrame({"gene": sorted(set(r_genes.index) | set(t_genes.index))})
genes["registry_total"] = genes.gene.map(r_genes).fillna(0).astype(int)
genes["training_total"] = genes.gene.map(t_genes).fillna(0).astype(int)
for name, frame in [("registry", registry), ("training", training)]:
    matrix = pd.crosstab(frame.primary_gene.fillna("Unassigned").astype(str).str.upper(),
                         frame.model_label_3class.map(label))
    for category, suffix in [("B/LB", "benign"), ("VUS", "vus"), ("P/LP", "pathogenic"),
                             ("Other / unavailable", "other")]:
        genes[f"{name}_{suffix}"] = genes.gene.map(matrix.get(category, pd.Series(dtype=int))).fillna(0).astype(int)
genes = genes.sort_values(["registry_total", "gene"], ascending=[False, True])
assert genes.registry_total.sum() == len(registry) and genes.training_total.sum() == len(training)
genes.to_csv(TABLES / "Table_S13_gene_counts.tsv", sep="\t", index=False)

plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11, "pdf.fonttype":42})
colors = {"B/LB":"#21817a", "VUS":"#d49b33", "P/LP":"#b95059", "Other / unavailable":"#9099a5"}
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 9.0), gridspec_kw={"height_ratios":[1,2.5]})
cohorts = ["Source registry", "Final training"]
bottom = np.zeros(2)
for category in label_order:
    vals = [int(composition.query("cohort == @cohort and axis == 'Clinical label' and category == @category")["count"].iloc[0]) for cohort in cohorts]
    bars = ax1.barh(cohorts, vals, left=bottom, color=colors[category], label=category, height=.55)
    for bar, val, base in zip(bars, vals, bottom):
        if val > 1000: ax1.text(base+val/2, bar.get_y()+bar.get_height()/2, f"{val:,}", ha="center", va="center", fontsize=9, color="white" if category=="P/LP" else "#16263a", weight="bold")
    bottom += vals
ax1.invert_yaxis(); ax1.set_xlim(0, 92000)
ax1.set_xlabel("Variant records")
ax1.legend(ncol=4, loc="upper center", bbox_to_anchor=(.5,-.27), frameon=False, fontsize=9)
for i,n in enumerate((len(registry),len(training))): ax1.text(n+900,i,f"n={n:,}",va="center",fontsize=9)
cats = consequence_order[:-1]
y = np.arange(len(cats)); h=.35
for offset, cohort, color in [(-h/2,"Source registry","#244b70"),(h/2,"Final training","#63a6b0")]:
    vals=[int(composition.query("cohort == @cohort and axis == 'Worst VEP consequence' and category == @cat")["count"].iloc[0]) for cat in cats]
    ax2.barh(y+offset,vals,height=h,color=color,label=cohort)
    for yy,v in zip(y+offset,vals): ax2.text(v+450,yy,f"{v:,}",va="center",fontsize=8)
ax2.set_yticks(y,cats); ax2.invert_yaxis(); ax2.set_xlim(0,48000)
ax2.set_xlabel("Variant records")
ax2.legend(frameon=False,ncol=2,loc="lower right")
for ax in (ax1,ax2): ax.spines[["top","right"]].set_visible(False); ax.grid(axis="x",alpha=.15); ax.set_axisbelow(True)
fig.subplots_adjust(left=.30,right=.96,top=.94,bottom=.08,hspace=.52)
for ext in ("png","pdf"): save_publication_figure(fig, FIGURES / f'Figure_2_cohort_composition.{ext}', dpi=240)
plt.close(fig)

top = genes.head(20).copy()
other = pd.DataFrame([{"gene":f"Other {len(genes)-20} genes","registry_total":genes.iloc[20:].registry_total.sum(),
                       "training_total":genes.iloc[20:].training_total.sum()}])
plot = pd.concat([top[["gene","registry_total","training_total"]],other],ignore_index=True)
fig,ax=plt.subplots(figsize=(9.2,10.2))
y=np.arange(len(plot)); h=.36
for off,key,color,name in [(-h/2,"registry_total","#244b70","Source registry"),(h/2,"training_total","#63a6b0","Final training")]:
    vals=plot[key].to_numpy()
    ax.barh(y+off,vals,height=h,color=color,label=name)
    for yy,v in zip(y+off,vals): ax.text(v+115,yy,f"{v:,}",va="center",fontsize=8)
ax.set_yticks(y,plot.gene);ax.invert_yaxis();ax.set_xlim(0,25000)
ax.set_xlabel("Variant records")
ax.legend(frameon=False,ncol=2,loc="lower right")
ax.spines[["top","right"]].set_visible(False);ax.grid(axis="x",alpha=.15);ax.set_axisbelow(True)
fig.subplots_adjust(left=.20,right=.96,top=.95,bottom=.07)
for ext in ("png","pdf"): save_publication_figure(fig, FIGURES / f'Figure_3_gene_counts.{ext}', dpi=240)
plt.close(fig)
print(f"registry={len(registry):,}; training={len(training):,}; genes={len(genes)}")
