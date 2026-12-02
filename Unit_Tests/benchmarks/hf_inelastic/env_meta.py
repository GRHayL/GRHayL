#!/usr/bin/env python3
"""Record benchmark environment metadata (stdlib only, stdlib-contract facts).
Usage: env_meta.py <out_json> <build_dir> [driver_pid]
No source digests/hashes anywhere (repo policy); public provenance is the
immutable commit URL only.
"""
import json, os, platform, subprocess, sys, time, timeit

if len(sys.argv) < 3:
    raise SystemExit('usage: env_meta.py <out_json> <build_dir> [driver_pid]')
out = sys.argv[1]
build = sys.argv[2]
pid = sys.argv[3] if len(sys.argv) > 3 else None


def cpu_model():
    with open('/proc/cpuinfo') as fh:
        for line in fh:
            if line.startswith('model name'):
                return line.split(':', 1)[1].strip()
    return None


meta = {}
meta['recorded_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
meta['platform'] = dict(system=platform.system(), release=platform.release(),
                        machine=platform.machine(),
                        node=platform.node())
meta['cpu_model'] = cpu_model()
meta['logical_cpus_allowed_before_pin'] = sorted(os.sched_getaffinity(0))
if pid:
    try:
        with open(f'/proc/{pid}/status') as fh:
            for line in fh:
                if line.startswith('Cpus_allowed_list'):
                    meta['timed_process_cpus_allowed_list'] = line.split(':', 1)[1].strip()
    except OSError as e:
        meta['timed_process_cpus_allowed_list'] = f'unreadable: {e}'
meta['loadavg_1_5_15'] = list(os.getloadavg())
meta['python'] = dict(executable=sys.executable, version=sys.version.split()[0],
                      stdlib_contract='timeit.Timer.autorange + timeit.default_repeat',
                      timeit_url='https://docs.python.org/3/library/timeit.html',
                      default_repeat=timeit.default_repeat)
try:
    cc = subprocess.run(['gcc', '--version'], capture_output=True, text=True)
    meta['compiler'] = cc.stdout.splitlines()[0]
    meta['compiler_flags'] = ('-std=c99 -O3 -fno-fast-math -fno-lto -fPIC '
                              '-shared -Wl,-Bsymbolic -Wl,--no-undefined -lm + pkg-config hdf5 '
                              '(identical for public and branch translation units)')
except OSError:
    meta['compiler'] = 'unavailable'
for clk in ('process_time', 'monotonic'):
    ci = time.get_clock_info(clk)
    meta.setdefault('clock_info', {})[clk] = dict(
        adjustable=ci.adjustable, implementation=ci.implementation,
        monotonic=ci.monotonic, resolution=ci.resolution)
meta['public_source_url'] = ('https://github.com/GRHayL/GRHayL/tree/'
                             '862200fcdd659f74b806c2e3d9bf1fc64efdb34d')
eos = os.environ.get('HF_EOS_TABLE', '')
if not eos or not os.path.exists(eos):
    raise SystemExit('set HF_EOS_TABLE to the run\'s LS220 stellar-collapse table '
                     '(LS220_234r_136t_50y_analmu_20091212_SVNr26.h5)')
meta['eos_table'] = dict(path=eos, bytes=os.path.getsize(eos))
for name, path in (('public_dso', os.path.join(build, 'public.so')),
                   ('branch_dso', os.path.join(build, 'branch.so'))):
    meta[name] = dict(path=path, bytes=os.path.getsize(path))
json.dump(meta, open(out, 'w'), indent=1)
print(json.dumps(meta, indent=1))
