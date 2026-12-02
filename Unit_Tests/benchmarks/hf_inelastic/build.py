#!/usr/bin/env python3
"""Build the heavy-flavor benchmark against public GRHayL and the current checkout.

Both shared libraries use the same adapter and compiler flags. Each run saves
the branch sources and compiler commands in the output directory.
"""
import argparse
import json
import os
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from common import PUBLIC_URL


HERE = Path(__file__).resolve().parent
WORKTREE = HERE.parents[2]


def git(*args):
    return subprocess.check_output(['git', '-C', str(WORKTREE), *args], text=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--public', metavar='DIR',
        default=os.environ.get('HF_PUBLIC_SRC'),
        help=f'public GRHayL sources from {PUBLIC_URL} (defaults to HF_PUBLIC_SRC)')
    parser.add_argument(
        '--unseeded', action='store_true',
        help='start the Fermi-Dirac solver from its analytic guesses')
    parser.add_argument(
        'out', nargs='?', type=Path,
        help='build directory (default: a fresh temporary directory)')
    args = parser.parse_args()
    if not args.public:
        parser.error('pass the public GRHayL source directory with --public or HF_PUBLIC_SRC')
    public = Path(args.public).resolve()
    public_sources = public / 'GRHayL' if (public / 'GRHayL').is_dir() else public
    if not (public_sources / 'Neutrinos/NRPyLeakage').is_dir():
        parser.error(f'{public} must contain the GRHayL NRPyLeakage sources')
    out = args.out or Path(tempfile.mkdtemp(prefix='hfbench-build-'))
    out.mkdir(parents=True, exist_ok=True)
    snap = out / 'snapshot'
    if snap.exists():
        snap = Path(tempfile.mkdtemp(prefix='snapshot-', dir=out))
    print(f'Copying benchmark sources to {snap}', flush=True)

    shutil.copytree(WORKTREE / 'GRHayL', snap / 'GRHayL')
    (snap / 'bench').mkdir()
    for source in HERE.iterdir():
        if source.is_file() and source.suffix in ('.c', '.py', '.md'):
            shutil.copy2(source, snap / 'bench' / source.name)
    evidence = out / 'evidence'
    evidence.mkdir(exist_ok=True)
    (evidence / 'worktree-branch.txt').write_text(git('rev-parse', '--abbrev-ref', 'HEAD'))
    (evidence / 'worktree-status.txt').write_text(git('status', '--porcelain'))
    (evidence / 'worktree-diffstat.txt').write_text(git('diff', '--stat'))
    (evidence / 'public-source.txt').write_text(
        f'public comparison source: {public}\npinned upstream: {PUBLIC_URL}\n')

    if args.unseeded:
        # Start the Fermi-Dirac inversions from their analytic fallback guesses.
        solver = snap / 'GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_fermi_dirac.c'
        source = solver.read_text()
        include = '#include "ghl_m1_neutrino_fermi_dirac_seed.h"\n'
        define = '#define inverse_seed(target, axis, descending, fallback) (fallback)\n'
        if source.count(include) != 1:
            raise SystemExit(f'Cannot reconstruct the unseeded control from {solver}')
        solver.write_text(source.replace(include, define))

    records = []

    def run(cmd):
        result = subprocess.run(cmd, text=True, capture_output=True)
        records.append(dict(command=[str(c) for c in cmd], returncode=result.returncode,
                            diagnostics=result.stdout + result.stderr, snapshot=str(snap),
                            public=str(public), unseeded=args.unseeded))
        (out / 'build.json').write_text(json.dumps(records, indent=2) + '\n')
        if result.returncode:
            print(result.stdout + result.stderr)
            raise SystemExit(result.returncode)

    adapter = snap / 'bench/adapter.c'
    dispatch = snap / 'bench/eos_dispatch_public.c'
    hdf_flags = shlex.split(subprocess.check_output(
        ['pkg-config', '--cflags', '--libs', 'hdf5'], text=True))
    compiler = ['gcc', '-std=c99', '-O3', '-fno-fast-math', '-fno-lto', '-fPIC']
    link_flags = [*hdf_flags, '-shared', '-Wl,-Bsymbolic', '-Wl,--no-undefined', '-lm']
    nn_free = 'Con2Prim/Tabulated/neural_network_guess/c2p_nn_free.c'

    leakage = public_sources / 'Neutrinos/NRPyLeakage'
    public_files = [
        adapter,
        *sorted(leakage.glob('*.c')),
        public_sources / 'GRHayL_Core/info_warn_error.c',
        public_sources / 'GRHayL_Core/min_max_clamp.c',
        dispatch,
        public_sources / nn_free,
        *sorted((public_sources / 'EOS/Tabulated').rglob('*.c')),
    ]
    run([*compiler, '-DBENCH_PUBLIC', '-I', public_sources / 'include', '-I', leakage,
         *public_files, *link_flags, '-o', out / 'public.so'])

    branch_sources = snap / 'GRHayL'
    branch_files = [
        path for gem in ('EOS', 'GRHayL_Core', 'Neutrinos', 'Radiation')
        for path in (branch_sources / gem).rglob('*.c') if path.name != 'initialize_eos.c'
    ]
    branch_files.extend([dispatch, branch_sources / nn_free])
    run([*compiler, '-I', branch_sources / 'include',
         '-I', branch_sources / 'Radiation/Neutrinos', '-I', branch_sources / 'Neutrinos/NRPyLeakage',
         adapter, *sorted(branch_files), *link_flags, '-o', out / 'branch.so'])
    print('Built', out / 'public.so', 'and', out / 'branch.so')


if __name__ == '__main__':
    main()
