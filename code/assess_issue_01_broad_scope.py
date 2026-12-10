"""Aggregate-only exploratory longer-budget, consequence and gene assessment."""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

import compare_issue_01_baselines as core
from complete_issue_01_analyses import load_2024, selection_weights

OUT = core.OUT / 'broad_scope'
REPS = 2000
COMPS = ['logistic_consequence_frequency', 'logistic_gene_consequence_frequency']
FAMILIES = {
    'missense': {'missense_variant'},
    'frameshift_start_stop': {'frameshift_variant', 'stop_gained', 'stop_lost', 'start_lost', 'transcript_ablation'},
    'inframe_other_protein': {'inframe_deletion', 'inframe_insertion', 'protein_altering_variant'},
    'synonymous_other_coding': {'synonymous_variant', 'stop_retained_variant', 'start_retained_variant', 'incomplete_terminal_codon_variant', 'coding_sequence_variant'},
    'canonical_splice': {'splice_acceptor_variant', 'splice_donor_variant'},
    'splice_region': {'splice_region_variant', 'splice_donor_region_variant', 'splice_donor_5th_base_variant', 'splice_polypyrimidine_tract_variant'},
    'noncoding': {'intron_variant', '3_prime_UTR_variant', '5_prime_UTR_variant', 'non_coding_transcript_exon_variant', 'non_coding_transcript_variant', 'upstream_gene_variant', 'downstream_gene_variant', 'intergenic_variant', 'regulatory_region_variant', 'regulatory_region_ablation', 'regulatory_region_amplification', 'TF_binding_site_variant', 'TFBS_ablation', 'TFBS_amplification'},
}
CODING = {'missense', 'frameshift_start_stop', 'inframe_other_protein', 'synonymous_other_coding'}


def consequence_family(value):
    return next((group for group, terms in FAMILIES.items() if value in terms), 'other_unknown')


def sequence_class(variant):
    parts = str(variant).split('-')
    if len(parts) != 4:
        return 'other_unknown'
    ref, alt = parts[2:]
    if not ref or not alt or set(ref + alt) - set('ACGT') or ref == alt:
        return 'other_unknown'
    if len(ref) == len(alt):
        return 'SNV' if len(ref) == 1 else 'multi_base_substitution'
    # Trim shared anchors to distinguish pure indels from replacements.
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    if not ref:
        return 'insertion'
    if not alt:
        return 'deletion'
    return 'complex_length_change'


def partitions(f):
    family = f.consequence.map(consequence_family)
    broad = family.map(lambda v: 'coding' if v in CODING else 'splicing' if v in {'canonical_splice', 'splice_region'} else v)
    return {'broad': broad, 'consequence_family': family, 'sequence_change': f.variant_id.map(sequence_class)}


def point_metrics(f, methods, budget):
    n = len(f)
    unit = np.ones(n)
    resolved = f.outcome.isin(['P', 'B']).to_numpy()
    y = f.outcome.eq('P').to_numpy()
    values = {}
    for method, scores in methods.items():
        auc = core.Ranking(scores[resolved], y[resolved]).auc(unit[resolved]) if resolved.any() else np.nan
        for target in ['P', 'B']:
            t = f.outcome.eq(target).to_numpy()
            rank = core.Ranking(scores, t, 'high' if target == 'P' else 'low')
            count, tie_min, tie_max = rank.at(unit, budget)
            values[(method, target)] = dict(auroc=auc, count=count, recovery=count/t.sum() if t.sum() else np.nan,
                tie_min=tie_min, tie_max=tie_max, total=int(t.sum()), rank=rank)
    return values


def evaluate(cohort, f, methods, weights, inventory, contrasts, joint, global_rows, global_joint):
    all_parts = partitions(f)
    global_selection = {t: selection_weights(f.cq, 5000, 'high' if t == 'P' else 'low') for t in ['P', 'B']} if len(f) >= 5000 else {}
    for partition, labels in all_parts.items():
        assert labels.notna().all() and labels.value_counts().sum() == len(f)
        for group in sorted(labels.unique()):
            mask = labels.eq(group).to_numpy()
            sub = f.loc[mask]
            n = len(sub)
            k = math.ceil(.2*n)
            p, b = int(sub.outcome.eq('P').sum()), int(sub.outcome.eq('B').sum())
            genes = sub.gene.nunique()
            eligible = min(p, b) >= 10 and genes >= 5
            points = point_metrics(sub, {m: s[mask] for m, s in methods.items()}, k)
            for method in methods:
                for target in ['P', 'B']:
                    z = points[(method, target)]
                    inventory.append(dict(cohort=cohort, partition=partition, group=group, method=method, target=target,
                        n=n, genes=genes, plp=p, blb=b, still_vus=int(sub.outcome.eq('V').sum()), other=int(sub.outcome.eq('O').sum()),
                        interval_eligible=eligible, budget=k, budget_fraction=.2,
                        resolved_auroc=z['auroc'], found=z['count'], target_total=z['total'], recovery=z['recovery'],
                        tie_min=z['tie_min'], tie_max=z['tie_max'],
                        cq_global5000_contribution=float(np.dot(global_selection[target][mask], sub.outcome.eq(target))) if global_selection else np.nan))
            if not eligible:
                continue
            wsub = weights[:, mask]
            sizes = wsub.sum(axis=1)
            budgets = np.ceil(.2*sizes)
            for target in ['P', 'B']:
                totals = wsub @ sub.outcome.eq(target).to_numpy(float)
                counts = {}
                for method in methods:
                    rank = points[(method, target)]['rank']
                    counts[method] = np.array([rank.at(w, k)[0] for w, k in zip(wsub, budgets)])
                for comp in COMPS:
                    diffs = np.divide(counts['CardioQueue'] - counts[comp], totals, out=np.full(REPS, np.nan), where=totals > 0)
                    difference = points[('CardioQueue', target)]['recovery'] - points[(comp, target)]['recovery']
                    lo, hi = np.nanquantile(diffs, [.025, .975])
                    row = dict(cohort=cohort, partition=partition, group=group, comparator=comp, target=target, n=n, genes=genes,
                        budget=k, difference=difference, ci95_low=lo, ci95_high=hi, valid_replicates=int(np.isfinite(diffs).sum()))
                    contrasts.append(row)
                    joint.append((row, diffs))
    if not global_selection:
        return
    points = point_metrics(f, methods, 5000)
    sizes = weights.sum(axis=1)
    for target in ['P', 'B']:
        totals = weights @ f.outcome.eq(target).to_numpy(float)
        counts = {m: np.array([points[(m, target)]['rank'].at(w, 5000)[0] if size >= 5000 else np.nan for w, size in zip(weights, sizes)]) for m in methods}
        for comp in COMPS:
            diff = counts['CardioQueue'] - counts[comp]
            for endpoint, samples, estimate in [('count', diff, points[('CardioQueue', target)]['count'] - points[(comp, target)]['count']),
                ('recovery', np.divide(diff, totals, out=np.full(REPS, np.nan), where=totals > 0), points[('CardioQueue', target)]['recovery']-points[(comp, target)]['recovery'])]:
                lo, hi = np.nanquantile(samples, [.025, .975])
                row = dict(cohort=cohort, comparator=comp, target=target, endpoint=endpoint, budget=5000, n=len(f),
                    queue_fraction=5000/len(f), target_total=points[('CardioQueue', target)]['total'],
                    cq=points[('CardioQueue', target)][endpoint if endpoint == 'recovery' else 'count'],
                    baseline=points[(comp, target)][endpoint if endpoint == 'recovery' else 'count'],
                    difference=estimate, ci95_low=lo, ci95_high=hi, valid_replicates=int(np.isfinite(samples).sum()))
                global_rows.append(row)
                if endpoint == 'recovery':
                    global_joint.append((row, samples))


def gene_inventory(cohort, f, methods):
    rows = []
    for gene, sub in f.groupby('gene'):
        ix = sub.index.to_numpy()
        k = math.ceil(.2*len(sub))
        points = point_metrics(sub, {m: s[ix] for m, s in methods.items()}, k)
        for method in methods:
            p, b = points[(method, 'P')], points[(method, 'B')]
            rows.append(dict(cohort=cohort, gene=gene, method=method, n=len(sub), plp=p['total'], blb=b['total'],
                still_vus=int(sub.outcome.eq('V').sum()), other=int(sub.outcome.eq('O').sum()),
                at_least10_each_class=min(p['total'], b['total']) >= 10, resolved_auroc=p['auroc'],
                local20_budget=k, local20_P_found=p['count'], local20_P_recovery=p['recovery'],
                local20_B_found=b['count'], local20_B_recovery=b['recovery']))
    return rows


def omission_sensitivity(cohort, f, methods):
    rows = []
    resolved = f.outcome.isin(['P', 'B']).to_numpy()
    ranks = {(m, t): core.Ranking(scores, f.outcome.eq(t), 'high' if t == 'P' else 'low') for m, scores in methods.items() for t in ['P', 'B']}
    aucs = {m: core.Ranking(scores[resolved], f.outcome.eq('P').to_numpy()[resolved]) for m, scores in methods.items()}
    for gene in sorted(f.gene.unique()):
        w = f.gene.ne(gene).to_numpy(float)
        n = int(w.sum())
        values = {m: r.auc(w[resolved]) for m, r in aucs.items()}
        for kind, budget in [('local20_percent', math.ceil(.2*n))] + ([('fixed5000', 5000)] if n >= 5000 else []):
            for comp in COMPS:
                for target in ['P', 'B']:
                    total = float(np.dot(w, f.outcome.eq(target)))
                    a = ranks[('CardioQueue', target)].at(w, budget)[0]/total if total else np.nan
                    b = ranks[(comp, target)].at(w, budget)[0]/total if total else np.nan
                    rows.append(dict(cohort=cohort, omitted_gene=gene, comparator=comp, target=target,
                        budget_kind=kind, budget=budget, n=n, cq_recovery=a, baseline_recovery=b,
                        recovery_difference=a-b, resolved_auroc_difference=values['CardioQueue']-values[comp]))
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    inventory, contrasts, joint, global_rows, global_joint, genes, omission, cohorts, mapping = [], [], [], [], [], [], [], [], []
    for idx, (cohort, loader) in enumerate([('historical_2020', core.load_historical), ('historical_2024_original', load_2024), ('benchmark', core.load_benchmark)]):
        tr, f, tw, _ = loader()
        f = f.reset_index(drop=True)
        scores, audit = core.baseline_scores(tr, f, tw)
        methods = {'CardioQueue': f.cq.to_numpy(), **{c: scores[c] for c in COMPS}}
        codes, gene_names = pd.factorize(f.gene, sort=True)
        rng = np.random.default_rng(20261210 + idx)
        weights = np.array([np.bincount(rng.integers(len(gene_names), size=len(gene_names)), minlength=len(gene_names))[codes] for _ in range(REPS)], dtype=np.int16)
        evaluate(cohort, f, methods, weights, inventory, contrasts, joint, global_rows, global_joint)
        genes.extend(gene_inventory(cohort, f, methods))
        omission.extend(omission_sensitivity(cohort, f, methods))
        for term in sorted(f.consequence.unique()):
            family = consequence_family(term)
            broad = 'coding' if family in CODING else 'splicing' if family in {'canonical_splice', 'splice_region'} else family
            mapping.append(dict(cohort=cohort, consequence=term, family=family, broad=broad, n=int(f.consequence.eq(term).sum())))
        cohorts.append(dict(cohort=cohort, n=len(f), genes=len(gene_names), ids_sha256=core.digest_ids(f.variant_id), baseline_training_audit=audit))
        print(f'{cohort}: subgroup and gene analyses complete', flush=True)
    # Cohorts overlap; pair bootstrap indices across cohorts as independent draws.
    # Such product resampling does not model cross-cohort dependence. Use a union
    # bound across cohort-specific simultaneous bands instead.
    subgroup_audit = bands_by_cohort(joint, alpha=.05/3)
    budget_audit = bands_by_cohort(global_joint, alpha=.05/2)
    for name, records in [('subgroup_metrics', inventory), ('subgroup_intervals', contrasts), ('long_budget_intervals', global_rows),
        ('gene_metrics', genes), ('gene_omission_sensitivity', omission), ('consequence_mapping', mapping)]:
        pd.DataFrame(records).to_csv(OUT/(name+'.tsv'), sep='\t', index=False)
    core.SOURCES.update([Path(__file__), Path(__file__).with_name('complete_issue_01_analyses.py'), Path(__file__).with_name('compare_issue_01_baselines.py')])
    manifest = dict(status='exploratory broad-scope extension; no changes to frozen scores or manuscript', protocol_sha256=core.sha(OUT/'PROTOCOL.md'),
        replicates=REPS, seeds=[20261210, 20261211, 20261212], cohorts=cohorts, subgroup_joint_family=subgroup_audit,
        longer_budget_joint_family=budget_audit, sources={str(p.relative_to(core.ROOT)): core.sha(p) for p in sorted(core.SOURCES)},
        outputs={p.name: core.sha(p) for p in OUT.glob('*.tsv')})
    (OUT/'MANIFEST.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print('Broad-scope aggregate results saved', flush=True)


def bands_by_cohort(entries, alpha):
    """Union bound over cohorts avoids assuming independent related queues."""
    audit = {}
    for cohort in sorted({r['cohort'] for r, _ in entries}):
        group = [(r, s) for r, s in entries if r['cohort'] == cohort]
        eligible = [(r, s, np.nanstd(s, ddof=1)) for r, s in group if np.nanstd(s, ddof=1) > 1e-12]
        if eligible:
            a = np.array([(s-r['difference'])/sd for r, s, sd in eligible])
            valid = np.isfinite(a).all(axis=0)
            assert valid.sum() >= .9*REPS, 'Too few jointly valid resamples'
            critical = float(np.quantile(np.max(np.abs(a[:, valid]), axis=0), 1-alpha))
            for r, _, sd in eligible:
                r.update(joint95_low=r['difference']-critical*sd, joint95_high=r['difference']+critical*sd)
        else:
            valid, critical = np.ones(REPS, bool), 0.
        for r, s in group:
            if np.nanstd(s, ddof=1) <= 1e-12:
                r.update(joint95_low=r['difference'], joint95_high=r['difference'])
        audit[cohort] = dict(contrasts=len(group), varying_contrasts=len(eligible), joint_valid_replicates=int(valid.sum()), critical=critical, cohort_alpha=alpha)
    return audit


if __name__ == '__main__':
    main()
