#!/usr/bin/env python3
"""Analyze matched rate benchmark results.

Reads <stem>_checks.csv and <stem>_timing.csv produced by driver.py
(same stem argument passed to driver.py; required). Writes
<stem>_summary.json (atomic) and prints the verdict block.

Variants: 0 public NRPyLeakage / 1 branch inelastic-disabled /
2 branch inelastic-enabled. Statistics:
  * Panel complete-call cost per variant: equal probe x repeat weighted
    mean over all class-'ok' probes, plus the observed repeat band
    (per-repeat panel means, min..max). This is the reported uncertainty
    -- observed variation across the timeit.default_repeat (=5) samples;
    no distributional/CI claim is made.
  * Headline comparison statistic: ratio OF panel means
    (e.g. panel_mean(enabled) / panel_mean(public)).
  * Per-probe paired ratios and per-pair min..max across all probes are
    reported too, labeled as the sample/distribution range: they mix
    probe-to-probe physics variation with timing variation and are not an
    uncertainty interval.
  * Per-cell rows average that cell's 9 radiation prescriptions.
Verdict compares the on/public ratio-of-means against the requester +30%
complete-call CPU target (authority: tasks/heavy-flavor-inelastic/contract.md).
Class 'unsupported_material' probes (branch off+on both fail; preexisting
material-provider tail failure) are excluded from ratios by construction
and contribute no pass/fail evidence either way; they remain reported.
"""
import csv, json, os, statistics, sys
from collections import defaultdict

TARGET = 1.30  # requester +30% complete-call CPU target (contract.md), cited not invented
VNAME = {0: 'public', 1: 'branch-disabled', 2: 'branch-enabled'}
CMPS = {'on/public': (2, 0), 'off/public': (1, 0), 'on/off': (2, 1)}


def f(x):
    try:
        return float(x)
    except ValueError:
        return None


def stats(samples):
    samples = sorted(samples)
    n = len(samples)
    mean = statistics.fmean(samples)
    return dict(n=n, mean=mean, min=samples[0], max=samples[-1],
                median=statistics.median(samples),
                sd=(statistics.stdev(samples) if n > 1 else 0.0),
                rel_sd=((statistics.stdev(samples) / mean) if n > 1 and mean else 0.0))


def main():
    if len(sys.argv) < 2:
        raise SystemExit('usage: analyze.py <results stem>')
    stem = sys.argv[1]
    checks = {}
    with open(stem + '_checks.csv') as fh:
        for row in csv.DictReader(fh):
            checks[int(row['probe'])] = row
    rows = list(csv.DictReader(open(stem + '_timing.csv')))
    for r in rows:
        r['probe'] = int(r['probe']); r['cell'] = int(r['cell'])
        r['repeat'] = int(r['repeat']); r['variant'] = int(r['variant'])
        r['loops'] = int(r['loops']); r['status'] = int(r['status'])
        r['cpu_us_per_call'] = f(r['cpu_us_per_call'])
        r['wall_us_per_call'] = f(r['wall_us_per_call'])

    by_pv = defaultdict(list)
    for r in rows:
        by_pv[(r['probe'], r['variant'])].append(r)
    for k in by_pv:
        by_pv[k].sort(key=lambda r: r['repeat'])

    all_ok = sorted(p for p, c in checks.items() if c['class'] == 'ok')
    incomplete = [p for p in all_ok if any((p, v) not in by_pv for v in (0, 1, 2))]
    ok_probes = [p for p in all_ok if p not in incomplete]
    okset = set(ok_probes)
    rej_probes = sorted(p for p, c in checks.items() if c['class'] == 'domain_reject')
    uns_probes = sorted(p for p, c in checks.items() if c['class'] == 'unsupported_material')
    rows_ok = [r for r in rows if r['probe'] in okset and r['status'] == 0]
    repeats = sorted({r['repeat'] for r in rows_ok})

    # ---- panel (aggregate) cost per variant + observed repeat bands ----
    panel = {}
    for v in (0, 1, 2):
        xs = [r['cpu_us_per_call'] for r in rows_ok if r['variant'] == v]
        xw = [r['wall_us_per_call'] for r in rows_ok if r['variant'] == v]
        rm_ = [statistics.fmean(r['cpu_us_per_call'] for r in rows_ok
                                if r['variant'] == v and r['repeat'] == rep)
               for rep in repeats]
        panel[v] = dict(cpu_mean_us=statistics.fmean(xs),
                        wall_mean_us=statistics.fmean(xw),
                        cpu_repeat_means_us=rm_,
                        cpu_observed_repeat_range_us=[min(rm_), max(rm_)],
                        samples=len(xs))

    rom = {}
    for k, (a, b) in CMPS.items():
        per_rep = [panel[a]['cpu_repeat_means_us'][i] / panel[b]['cpu_repeat_means_us'][i]
                   for i in range(len(repeats))]
        rom[k] = dict(ratio_of_panel_means_cpu=panel[a]['cpu_mean_us'] / panel[b]['cpu_mean_us'],
                      ratio_of_panel_means_wall=panel[a]['wall_mean_us'] / panel[b]['wall_mean_us'],
                      per_repeat_ratio_of_means_cpu=per_rep,
                      observed_repeat_range_cpu=[min(per_rep), max(per_rep)])

    # ---- per-probe paired ratios (distribution; mixes probe + timing variation) ----
    pairs = {k: [] for k in CMPS}
    for p in ok_probes:
        for k, (a, b) in CMPS.items():
            ra = {r['repeat']: r for r in by_pv[(p, a)]}
            rb = {r['repeat']: r for r in by_pv[(p, b)]}
            for rep in sorted(set(ra) & set(rb)):
                pairs[k].append(ra[rep]['cpu_us_per_call'] / rb[rep]['cpu_us_per_call'])
    ratio_dist = {k: stats(v) for k, v in pairs.items()}

    # per-probe absolute + mean ratios
    per_probe = {}
    for p in ok_probes:
        per_probe[p] = {}
        for v in (0, 1, 2):
            s = [r['cpu_us_per_call'] for r in by_pv[(p, v)]]
            w = [r['wall_us_per_call'] for r in by_pv[(p, v)]]
            per_probe[p][str(v)] = dict(cpu=stats(s), wall=stats(w),
                                        loops=int(statistics.fmean(r['loops'] for r in by_pv[(p, v)])))
    pr_mean = {k: {p: statistics.fmean(x['cpu_us_per_call'] for x in by_pv[(p, a)])
                   / statistics.fmean(x['cpu_us_per_call'] for x in by_pv[(p, b)])
                   for p in ok_probes} for k, (a, b) in CMPS.items()}

    # ---- per-cell rows (each cell averages its 9 prescriptions) ----
    cell_table = []
    for c in sorted({int(checks[p]['cell']) for p in ok_probes}):
        ps = [p for p in ok_probes if int(checks[p]['cell']) == c]
        row = dict(cell=c, probes=len(ps),
                   regime=None,  # filled by report layer from harness metadata if desired
                   )
        crow = [r for r in rows_ok if r['cell'] == c]
        for v in (0, 1, 2):
            xs = [r['cpu_us_per_call'] for r in crow if r['variant'] == v]
            rm_ = [statistics.fmean(r['cpu_us_per_call'] for r in crow
                                    if r['variant'] == v and r['repeat'] == rep)
                   for rep in repeats]
            row[VNAME[v] + '_cpu_us'] = statistics.fmean(xs)
            row[VNAME[v] + '_observed_repeat_range_us'] = [min(rm_), max(rm_)]
        for k, (a, b) in CMPS.items():
            per_rep = [ (statistics.fmean(r['cpu_us_per_call'] for r in crow
                                          if r['variant'] == a and r['repeat'] == rep)
                         / statistics.fmean(r['cpu_us_per_call'] for r in crow
                                            if r['variant'] == b and r['repeat'] == rep))
                        for rep in repeats]
            row[k + '_ratio'] = row[VNAME[a] + '_cpu_us'] / row[VNAME[b] + '_cpu_us']
            row[k + '_observed_repeat_range'] = [min(per_rep), max(per_rep)]
        cell_table.append(row)

    variation = {VNAME[v]: stats([per_probe[p][str(v)]['cpu']['rel_sd'] for p in ok_probes])
                 for v in (0, 1, 2)}

    worst_probe = max(pr_mean['on/public'], key=pr_mean['on/public'].get)
    verdict = dict(target_ratio=TARGET,
                   authority='requester +30% complete-call CPU target (contract.md)',
                   headline_statistic='ratio of panel-mean complete-call CPU '
                                      '(enabled/public), class-ok probes, equal probe x repeat weight',
                   on_over_public_ratio_of_means_cpu=rom['on/public']['ratio_of_panel_means_cpu'],
                   on_over_public_observed_repeat_range_cpu=rom['on/public']['observed_repeat_range_cpu'],
                   off_over_public_ratio_of_means_cpu=rom['off/public']['ratio_of_panel_means_cpu'],
                   on_over_off_ratio_of_means_cpu=rom['on/off']['ratio_of_panel_means_cpu'],
                   passes_target=bool(rom['on/public']['ratio_of_panel_means_cpu'] <= TARGET),
                   descriptive_worst_probe_mean_ratio_probe=worst_probe,
                   descriptive_worst_probe_mean_ratio=pr_mean['on/public'][worst_probe],
                   unsupported_note='unsupported_material probes have no completed enabled '
                                    'cost and cannot contribute pass/fail evidence either way')

    summary = dict(variants=VNAME,
                   counts=dict(total=len(checks), ok=len(ok_probes),
                               ok_declared=len(all_ok), incomplete_timing=incomplete,
                               domain_reject=len(rej_probes),
                               unsupported_material=len(uns_probes)),
                   repeats=repeats,
                   unsupported_probes=uns_probes,
                   domain_reject_probes=rej_probes,
                   panel_cost=panel, ratio_of_means=rom,
                   paired_ratio_distribution_sample_range=ratio_dist,
                   per_probe_mean_ratio=pr_mean, per_cell=cell_table,
                   per_probes=per_probe, within_probe_repeat_variation=variation,
                   verdict=verdict)
    tmp = stem + '_summary.json.tmp'
    with open(tmp, 'w') as fh:
        json.dump(summary, fh, indent=1)
    os.replace(tmp, stem + '_summary.json')

    print(f"probes: total={len(checks)} ok={len(ok_probes)} "
          f"domain_reject={len(rej_probes)} unsupported={len(uns_probes)}")
    for v in (0, 1, 2):
        pp = panel[v]
        print(f"panel {VNAME[v]:>16}: cpu_mean={pp['cpu_mean_us']:.4f} us "
              f"repeat_range=[{pp['cpu_observed_repeat_range_us'][0]:.4f},"
              f"{pp['cpu_observed_repeat_range_us'][1]:.4f}]")
    for k in ('on/public', 'off/public', 'on/off'):
        r = rom[k]; d = ratio_dist[k]
        print(f"{k:>10}: ratio_of_means={r['ratio_of_panel_means_cpu']:.4f} "
              f"repeat_range=[{r['observed_repeat_range_cpu'][0]:.4f},"
              f"{r['observed_repeat_range_cpu'][1]:.4f}] | sample-range "
              f"mean={d['mean']:.3f} [{d['min']:.3f},{d['max']:.3f}]")
    print(f"VERDICT vs +30% requester target: on/public ratio_of_means="
          f"{rom['on/public']['ratio_of_panel_means_cpu']:.4f} -> "
          f"{'PASS' if verdict['passes_target'] else 'FAIL'} "
          f"(worst probe mean ratio {pr_mean['on/public'][worst_probe]:.3f} at probe {worst_probe})")


if __name__ == '__main__':
    main()
