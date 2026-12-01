#!/usr/bin/env python3
"""Analyze matched M1 source/implicit-update benchmark results.

Reads root's source_checks.csv / source_timing.csv (default dir
tasks/heavy-flavor-inelastic/results). Variants: 0 branch-disabled,
1 branch-enabled. The per-probe timestep is identical across variants
(dt = one shortest initial collision time, chosen by root's driver from
the actual initial opacities, recorded as dt_code / collision_scale).
Timed scope = ghl_m1_solve_neutrino_source_update only; source context
setup (EOS/provider init, rates assembly) is excluded, matching the
contract's separate source-cost measurement. Pairing joins timing rows
by (probe, repeat); equal probe x repeat weights; uncertainty = observed
variation across repeat samples (timeit.default_repeat), no CIs.
Iteration/backtrack/substep counts are solver-native counters as
recorded by the adapter diagnostics (see report caveats).
"""
import csv, json, statistics, sys
from collections import defaultdict


def f(x):
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


def stats(samples):
    samples = sorted(s for s in samples if s is not None)
    n = len(samples)
    if not n:
        return dict(n=0, mean=None, min=None, max=None, median=None, sd=None)
    mean = statistics.fmean(samples)
    return dict(n=n, mean=mean, min=samples[0], max=samples[-1],
                median=statistics.median(samples),
                sd=(statistics.stdev(samples) if n > 1 else 0.0))


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else \
        '/work/GRHayL-m1-radiation-pr/neutrino-interactions/tasks/heavy-flavor-inelastic/results'
    checks = list(csv.DictReader(open(d + '/source_checks.csv')))
    timing = list(csv.DictReader(open(d + '/source_timing.csv')))
    for seq in (checks, timing):
        for r in seq:
            for k in ('probe', 'cell', 'variant'):
                r[k] = int(r[k])

    unsupported = sorted({(r['probe'], r['variant']) for r in checks
                          if int(r['rate_status']) != 0 or int(r['source_status']) != 0})
    supported = sorted({(r['probe'], r['variant']) for r in checks} - set(unsupported),
                       key=lambda t: (t[0], t[1]))

    # invariants / diagnostics from checks
    cons = defaultdict(dict)
    for r in checks:
        v = r['variant']
        cons[v].setdefault('dN_absmax', 0.0)
        cons[v]['dN_absmax'] = max(cons[v]['dN_absmax'], abs(f(r['dN']) or 0.0))
        cons[v].setdefault('dYe_absmax', 0.0)
        cons[v]['dYe_absmax'] = max(cons[v]['dYe_absmax'], abs(f(r['dYe']) or 0.0))
        for k in ('residual_merit', 'newton_iterations', 'backtracks', 'substeps'):
            val = f(r[k])
            if val is not None:
                cons[v].setdefault(k, []).append(val)
        cons[v].setdefault('paths', defaultdict(int))[r['path']] += 1
        cons[v].setdefault('flags', defaultdict(int))[r['flags']] += 1

    for r in timing:
        r['cpu_us_per_call'] = f(r['cpu_us_per_call'])
        r['wall_us_per_call'] = f(r['wall_us_per_call'])
        r['loops'] = int(r['loops'])
        r['status'] = int(r['status'])
        for k in ('repeat', 'newton_iterations', 'backtracks', 'substeps'):
            r[k] = int(r[k])
        r['residual_merit'] = f(r['residual_merit'])

    bad = [r for r in timing if r['status'] != 0]
    by_pv = defaultdict(list)
    for r in timing:
        by_pv[(r['probe'], r['variant'])].append(r)

    agg_cpu = defaultdict(list)
    per_probe = {}
    for (p, v), rs in sorted(by_pv.items()):
        per_probe.setdefault(p, {})[v] = dict(
            cpu=stats([x['cpu_us_per_call'] for x in rs]),
            wall=stats([x['wall_us_per_call'] for x in rs]),
            newton=stats([x['newton_iterations'] for x in rs]),
            backtracks=stats([x['backtracks'] for x in rs]),
            substeps=stats([x['substeps'] for x in rs]))
        agg_cpu[v].extend(x['cpu_us_per_call'] for x in rs)

    # Ratio of aggregate means and the per-repeat observed band, matching
    # root's source-summary convention (equal probe x repeat weights).
    def agg(v, col, rep=None):
        xs = [x[col] for x in timing if x['variant'] == v
              and (rep is None or x['repeat'] == rep)]
        return statistics.fmean(xs) if xs else None
    agg_us = {v: agg(v, 'cpu_us_per_call') for v in (0, 1)}
    nreps = sorted({x['repeat'] for x in timing})
    band_cpu = [agg(1, 'cpu_us_per_call', r) / agg(0, 'cpu_us_per_call', r)
                for r in nreps]
    pairs = []
    for p, per in per_probe.items():
        if 0 not in per or 1 not in per:
            continue
        ra = {x['repeat']: x for x in by_pv[(p, 0)]}
        rb = {x['repeat']: x for x in by_pv[(p, 1)]}
        for rep in sorted(set(ra) & set(rb)):
            pairs.append((p, rep,
                          rb[rep]['cpu_us_per_call'] / ra[rep]['cpu_us_per_call'],
                          rb[rep]['wall_us_per_call'] / ra[rep]['wall_us_per_call']))

    summary = dict(
        probes_total=len({r['probe'] for r in checks}),
        variants={0: 'branch-disabled', 1: 'branch-enabled'},
        unsupported_pairs=[ [p, v] for p, v in unsupported ],
        timed_rows=len(timing), timed_rows_nonzero_status=len(bad),
        aggregate_cpu_stats={str(v): stats(agg_cpu[v]) for v in agg_cpu},
        on_over_off=dict(cpu=stats([x[2] for x in pairs]),
                         wall=stats([x[3] for x in pairs]), pairs=len(pairs)),
        aggregate_cpu_us={str(k): v for k, v in agg_us.items()},
        ratio_of_aggregate_means_cpu=agg_us[1] / agg_us[0],
        ratio_of_repeat_means_band_cpu=[min(band_cpu), max(band_cpu)],
        per_probe=per_probe,
        iteration_counts={str(v): dict(
            newton=stats(cons[v]['newton_iterations']),
            backtracks=stats(cons[v]['backtracks']),
            substeps=stats(cons[v]['substeps']),
            residual_merit_max=max(cons[v]['residual_merit']) if cons[v]['residual_merit'] else None,
            dN_absmax=cons[v]['dN_absmax'], dYe_absmax=cons[v]['dYe_absmax'],
            path_hist=dict(cons[v]['paths']), flags_hist=dict(cons[v]['flags']))
            for v in cons})
    out = d + '/source_summary.json'
    with open(out, 'w') as fh:
        json.dump(summary, fh, indent=1)
    c = summary['on_over_off']['cpu']
    print(f"source probes={summary['probes_total']} unsupported_pairs={len(unsupported)} "
          f"timed_rows={len(timing)} nonzero_status={len(bad)}")
    print(f"aggregate cpu us off={agg_us[0]:.4f} on={agg_us[1]:.4f} "
          f"ratio_of_means={agg_us[1] / agg_us[0]:.5f} "
          f"repeat_band=[{min(band_cpu):.5f},{max(band_cpu):.5f}]")
    print(f"mean of per-probe ratios on/off cpu: mean={c['mean']:.3f} "
          f"min={c['min']:.3f} max={c['max']:.3f} pairs={len(pairs)}")
    for v in sorted(summary['iteration_counts']):
        ic = summary['iteration_counts'][v]
        print(f"variant {v}: newton mean={ic['newton']['mean']:.2f} max={ic['newton']['max']} "
              f"backtracks mean={ic['backtracks']['mean']:.2f} substeps max={ic['substeps']['max']}")


if __name__ == '__main__':
    main()
