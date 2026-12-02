#!/usr/bin/env python3
"""hf_inelastic matched rate-evaluation benchmark driver (owns all timing).

Variants: 0 = upstream public NRPyLeakage, 1 = branch inelastic disabled,
2 = branch inelastic enabled. Every hf_rates call performs its own complete
work (EOS lookup, provider assembly, fresh heavy coefficients when enabled);
EOS load, provider init and radiation seeds are setup-only and never timed.

Timing contract (citation https://docs.python.org/3/library/timeit.html):
  * Batch-size calibration: timeit.Timer.autorange() itself (stdlib floor
    constant 0.2 s internally), run on single C batch calls; calibration
    therefore includes this process's ctypes call overhead (disclosed),
    while the reported cost is the C batch's own CPU/wall clocks.
  * Repeat count per (probe, variant): timeit.default_repeat (=5 on the
    Python 3.12 used here; the stdlib default, not an invented limit).
  * Per-variant loop counts are calibrated independently; matched
    inputs/EOS/compiler/hardware, so per-call quotients pair by
    probe+repeat.

Probe classes: ok (all three variants run), domain_reject (off runs, the new
lookup rejects outside the documented NEPS axes [-10,30]x[-12,12]x[0.25,4]),
unsupported_material (matched off+on provider failure, public runs),
failed_* (any check that invalidates timing; aborts before timing).
"""
import csv, math, os, sys, timeit
from common import (CELLS, ETAS, THETAS, ETA_LO, ETA_HI, ETA_EQ_DOMAIN,
                    THETA_LO, THETA_HI, I16, D2, D6, open_pair, pin_one_cpu)

VALIDATE_ONLY = bool(os.environ.get('VALIDATE_ONLY'))


def batch(lib, h, enabled, rho, T, Ye, J, N, loops, t2, out):
    e = lib.hf_rate_batch(h, int(enabled), rho, T, Ye, J, N, loops, t2, out)
    if e:
        raise RuntimeError(f"batch failed status {e}")
    return e


def autorange(lib, h, enabled, rho, T, Ye, J, N):
    """timeit.Timer.autorange contract over single C batch calls; returns loops."""
    t2, out = D2(0, 0), I16(*([0] * 16))
    number, _taken = timeit.Timer(
        lambda: batch(lib, h, enabled, rho, T, Ye, J, N, 1, t2, out)).autorange()
    return number


def main():
    pub_so, branch_so, outstem = sys.argv[1], sys.argv[2], sys.argv[3]
    table = sys.argv[4] if len(sys.argv) > 4 else os.environ.get('HF_EOS_TABLE', '')
    if not table:
        raise SystemExit('EOS table path required (4th argument or HF_EOS_TABLE): '
                         'LS220 stellar-collapse table '
                         'LS220_234r_136t_50y_analmu_20091212_SVNr26.h5')
    repeats = timeit.default_repeat  # stdlib default sample count
    pinning = pin_one_cpu()
    print(f"pinning: {pinning}", flush=True)
    pub, branch, ph, bh = open_pair(pub_so, branch_so, table)

    probes = []
    for c, (rho, T, Ye) in enumerate(CELLS):
        t6 = D6(*([0] * 6))
        assert branch.hf_thermo(bh, rho, T, Ye, t6) == 0
        for eta_eff in ETAS:
            for theta in THETAS:
                s2 = D2(*([0] * 2))
                assert branch.hf_seed(T, eta_eff, theta, s2) == 0
                probes.append(dict(rx=len(probes), cell=c, rho=rho, T=T, Ye=Ye,
                                   eta_eff=eta_eff, theta=theta,
                                   eta_e=t6[1] / T, n=s2[0], J=s2[1]))

    def in_domain(p):
        return (ETA_LO <= p['eta_e'] <= ETA_HI
                and -ETA_EQ_DOMAIN <= p['eta_eff'] <= ETA_EQ_DOMAIN
                and THETA_LO <= p['theta'] <= THETA_HI)

    checks_rows, failures, unsupported, rejects = [], 0, 0, 0
    for p in probes:
        dom = in_domain(p)
        outs = [I16(*([0] * 16)) for _ in range(3)]
        st = [pub.hf_rates(ph, 0, p['rho'], p['T'], p['Ye'], p['J'], p['n'], outs[0]),
              branch.hf_rates(bh, 0, p['rho'], p['T'], p['Ye'], p['J'], p['n'], outs[1]),
              branch.hf_rates(bh, 1, p['rho'], p['T'], p['Ye'], p['J'], p['n'], outs[2])]
        p.update(statuses=st, in_domain=dom)
        scalars_equal = None
        if st[0] != 0:
            cls, failures = 'failed_public_provider', failures + 1
        elif st[1] != 0:
            # Matched off+on provider failure on this material state (preexisting
            # tail case; branch off also fails). Public variant can still be
            # timed; no enabled/public completed ratio exists for this probe.
            cls, unsupported = 'unsupported_material', unsupported + 1
        elif st[2] != 0:
            if dom:
                cls, failures = 'failed_in_domain_new_lookup', failures + 1
            else:
                cls, rejects = 'domain_reject', rejects + 1
        else:
            ok = all(map(math.isfinite, outs[2]))
            ok = ok and outs[2][0] > 0 and outs[2][1] >= 0 and outs[2][3] > 0
            scalars_equal = all(outs[1][j] == outs[2][j] for j in (4, 5, 6, 7, 8, 9))
            ok = ok and scalars_equal
            cls, failures = 'ok', failures + int(not ok)
            if not ok:
                cls = 'failed_enabled_output'
        p['cls'] = cls
        checks_rows.append([p['rx'], p['cell'], st[0], st[1], st[2], cls, dom,
                            scalars_equal,
                            outs[2][0], outs[2][1], outs[2][3], outs[2][12],
                            p['rho'], p['T'], p['Ye'], p['eta_e'], p['eta_eff'],
                            p['theta'], p['n'], p['J']])
    with open(outstem + '_checks.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['probe', 'cell', 'status_public', 'status_off', 'status_on',
                    'class', 'in_domain', 'scalars_equal',
                    'lambda_on', 'drag_on', 'jeq_on', 'bound_applied',
                    'rho', 'T', 'Ye', 'eta_e', 'eta_eff', 'theta', 'n', 'J'])
        w.writerows(checks_rows)
    print(f"CHECKS {len(probes)} FAILURES {failures} UNSUPPORTED {unsupported} "
          f"DOMAIN_REJECTS {rejects}", flush=True)
    if failures:
        raise SystemExit("validity checks failed; no timing performed")
    if VALIDATE_ONLY:
        return

    with open(outstem + '_timing.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['probe', 'cell', 'repeat', 'variant', 'loops',
                    'cpu_seconds', 'wall_seconds', 'cpu_us_per_call',
                    'wall_us_per_call', 'status', 'class'])
        for p in probes:
            variants = [v for v in (0, 1, 2) if p['statuses'][v] == 0]
            loops = {}
            for v in variants:
                lib, h = (pub, ph) if v == 0 else (branch, bh)
                loops[v] = autorange(lib, h, v == 2, p['rho'], p['T'], p['Ye'],
                                     p['J'], p['n'])
            p['loops'] = loops
            for r in range(repeats):
                order = variants[r % len(variants):] + variants[:r % len(variants)]
                for v in order:
                    lib, h = (pub, ph) if v == 0 else (branch, bh)
                    t2, out = D2(0, 0), I16(*([0] * 16))
                    e = batch(lib, h, v == 2, p['rho'], p['T'], p['Ye'],
                              p['J'], p['n'], loops[v], t2, out)
                    w.writerow([p['rx'], p['cell'], r, v, loops[v], t2[0], t2[1],
                                t2[0] / loops[v] * 1e6, t2[1] / loops[v] * 1e6,
                                e, p['cls']])
            if p['rx'] % 10 == 9:
                print(f"probe {p['rx'] + 1}/{len(probes)} timed", flush=True)
    print("TIMING COMPLETE", flush=True)


if __name__ == '__main__':
    main()
