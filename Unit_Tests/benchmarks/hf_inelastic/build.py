#!/usr/bin/env python3
"""Build hf_inelastic benchmark DSOs out-of-tree (never touches repo Makefile).

public.so : root's adapter.c with -DBENCH_PUBLIC against the unchanged pinned
            upstream snapshot (see README for immutable source URLs).
branch.so : root's adapter.c against a snapshot copy of the current worktree
            GRHayL (recorded for provenance; no source digests per policy).
Flags are identical for translation units of both sides.
"""
import json, shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKTREE = Path('/work/GRHayL-m1-radiation-pr/neutrino-interactions')
PUBLIC = Path('/work/neutrino_interactions/transported_opacity_cost_validation/sources/public')
args = [arg for arg in sys.argv[1:] if arg != '--unseeded']
UNSEEDED = '--unseeded' in sys.argv[1:]
OUT = Path(args[0] if args else '/tmp/hfbench/build')
SNAP = OUT/'snapshot'
records = []

def run(cmd):
    p = subprocess.run(cmd, text=True, capture_output=True)
    records.append(dict(command=[str(c) for c in cmd], returncode=p.returncode,
                        diagnostics=p.stdout + p.stderr))
    (OUT/'build.json').write_text(json.dumps(records, indent=2) + '\n')
    if p.returncode:
        print(p.stdout + p.stderr[-3000:]); raise SystemExit(p.returncode)

def git(*args):
    return subprocess.check_output(['git', '-C', str(WORKTREE), *args], text=True)

OUT.mkdir(parents=True, exist_ok=True)
if not SNAP.exists():
    shutil.copytree(WORKTREE/'GRHayL', SNAP/'GRHayL')
    shutil.copytree(HERE, SNAP/'bench', ignore=shutil.ignore_patterns('results'))
    (OUT/'evidence').mkdir(exist_ok=True)
    # Source-identity policy: branch name + status/diffstat + the snapshot copy
    # itself; no bare stored source hashes. Root byte-compares this snapshot
    # against the measured worktree once (no digests) to certify identity.
    (OUT/'evidence/worktree-branch.txt').write_text(git('rev-parse', '--abbrev-ref', 'HEAD'))
    (OUT/'evidence/worktree-status.txt').write_text(git('status', '--porcelain'))
    (OUT/'evidence/worktree-diffstat.txt').write_text(git('diff', '--stat'))

if UNSEEDED:
    # Recreate the control used in the optimization experiment. Only the
    # two initial guesses differ. Keep all solver and acceptance code intact.
    fd = SNAP/'GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fd.c'
    source = fd.read_text()
    edits = {
        '#include "ghl_m1_neutrino_fd_seed.h"\n': '',
        'mid=inverse_seed(target,seed_l2,0,target<1.0 ? lo : hi);':
            'mid=target<1.0 ? lo : hi;',
        'mid=inverse_seed(target,seed_excess,1,target>1.0 ? lo+2.0 : 0.5*hi);':
            'mid=target>1.0 ? lo+2.0 : 0.5*hi;',
    }
    if all(source.count(line) == 1 for line in edits):
        for before, after in edits.items():
            source = source.replace(before, after)
        fd.write_text(source)
    elif 'inverse_seed' in source or not all(line in source for line in edits.values()):
        raise SystemExit(f'Cannot reconstruct the unseeded control from {fd}')

hdf = subprocess.check_output(['pkg-config', '--cflags', '--libs', 'hdf5'], text=True).split()
FLAGS = ['gcc', '-std=c99', '-O3', '-fno-fast-math', '-fno-lto', '-fPIC']

PS = PUBLIC/'GRHayL'
public_src = [HERE/'adapter.c']
public_src += sorted((PS/'Neutrinos/NRPyLeakage').glob('*.c'))
public_src += [PS/'GRHayL_Core/info_warn_error.c', PS/'GRHayL_Core/min_max_clamp.c',
               HERE/'eos_dispatch_public.c',
               PS/'Con2Prim/Tabulated/neural_network_guess/c2p_nn_free.c']
public_src += sorted((PS/'EOS/Tabulated').rglob('*.c'))
run(FLAGS + ['-DBENCH_PUBLIC', '-I'+str(PS/'include'), '-I'+str(PS/'Neutrinos/NRPyLeakage')]
    + list(map(str, public_src)) + hdf + ['-shared', '-Wl,-Bsymbolic', '-Wl,--no-undefined', '-lm', '-o', str(OUT/'public.so')])

BS = SNAP/'GRHayL'
branch_src = [p for gem in ('EOS', 'GRHayL_Core', 'Neutrinos', 'Radiation')
              for p in (BS/gem).rglob('*.c') if p.name != 'initialize_eos.c']
branch_src += [HERE/'eos_dispatch_public.c',
               BS/'Con2Prim/Tabulated/neural_network_guess/c2p_nn_free.c']
run(FLAGS + ['-I'+str(BS/'include'), '-I'+str(BS/'Radiation/Neutrinos'), '-I'+str(BS/'Neutrinos/NRPyLeakage'),
             str(HERE/'adapter.c')] + list(map(str, sorted(branch_src)))
    + hdf + ['-shared', '-Wl,-Bsymbolic', '-Wl,--no-undefined', '-lm', '-o', str(OUT/'branch.so')])
print('built', OUT/'public.so', 'and', OUT/'branch.so')
