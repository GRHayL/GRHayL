#!/usr/bin/env python3
"""Matched complete heavy-group M1 implicit-update cost, EOS/provider separate.

Inputs: isotropic radiation and rest matter, three prescribed FD occupancies
and temperatures per material cell from common.py. The common timestep is
one shortest initial collision time, dt=1/max(material opacities, lambda,drag).
This is a measured state-dependent physical time, not a solver tolerance or
an invented stability cap. Existing source convergence checks are unchanged.
Calibration uses the actual stdlib Timer.autorange and default_repeat; its
Python/ctypes overhead is excluded from the C CPU/wall sample clocks.
"""
import csv
import ctypes as C
import os
import sys
import timeit
from common import CELLS, ETAS, THETAS, I16, D2, load

D = C.c_double
P = C.POINTER(D)
COUNTS = C.c_int * 5

def main():
    library, stem = sys.argv[1:3]
    if hasattr(os, 'sched_getaffinity'):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    lib = load(library)
    lib.hf_source_open.argtypes = [C.c_void_p, C.c_int] + [D]*8
    lib.hf_source_open.restype = C.c_void_p
    lib.hf_source_close.argtypes = [C.c_void_p]
    lib.hf_source.argtypes = [C.c_void_p, P, C.POINTER(C.c_int)]
    lib.hf_source_batch.argtypes = [C.c_void_p, C.c_uint64, P, P, C.POINTER(C.c_int)]
    table = sys.argv[3] if len(sys.argv) > 3 else os.environ.get('HF_EOS_TABLE', '')
    if not table:
        raise SystemExit('EOS table path required (3rd argument or HF_EOS_TABLE): '
                         'LS220 stellar-collapse table '
                         'LS220_234r_136t_50y_analmu_20091212_SVNr26.h5')
    h = lib.hf_open(table.encode())
    if not h:
        raise RuntimeError('EOS load failed')
    fields = ['probe','cell','rho_cgs','T_MeV','Ye','eta_eq','theta','variant','rate_status',
              'source_status','dt_code','collision_scale','newton_iterations','backtracks',
              'substeps','flags','path','residual_merit','E_out','N_out','dN','dYe',
              'energy_exchange_error','momentum_exchange_error']
    timing_fields = ['probe','cell','repeat','variant','loops','cpu_seconds','wall_seconds',
                     'cpu_us_per_call','wall_us_per_call','newton_iterations','backtracks',
                     'substeps','residual_merit','status']
    probe = 0
    try:
        with open(stem+'_checks.csv','w',newline='') as cf, open(stem+'_timing.csv','w',newline='') as tf:
            checks = csv.writer(cf); timings = csv.writer(tf)
            checks.writerow(fields); timings.writerow(timing_fields)
            for cell,(rho,T,Ye) in enumerate(CELLS):
                for eta in ETAS:
                    for theta in THETAS:
                        seed = D2(); assert lib.hf_seed(T,eta,theta,seed) == 0
                        N,J = seed
                        rate_out = [I16(),I16()]
                        rate_status = [lib.hf_rates(h,v,rho,T,Ye,J,N,rate_out[v]) for v in (0,1)]
                        if any(rate_status):
                            # Both material-evaluation and scattering-map failures
                            # are preserved as unavailable rows, never fast successes.
                            for v in (0,1):
                                checks.writerow([probe,cell,rho,T,Ye,eta,theta,v,rate_status[v],
                                                 'unavailable']+['']*(len(fields)-10))
                            cf.flush(); probe += 1
                            continue
                        scale = max(rate_out[0][7],rate_out[1][7],rate_out[1][0],rate_out[1][1])
                        if not scale > 0:
                            raise RuntimeError('no positive physical collision scale')
                        dt = 1.0/scale
                        contexts = [lib.hf_source_open(h,v,rho,T,Ye,J,N,0.0,dt,0.0) for v in (0,1)]
                        if not all(contexts):
                            for context in contexts:
                                if context: lib.hf_source_close(context)
                            raise RuntimeError('source setup failed after valid material rates')
                        try:
                            source_status, last_out, last_counts = [],[],[]
                            for v,context in enumerate(contexts):
                                out,counts = I16(),COUNTS()
                                status = lib.hf_source(context,out,counts)
                                source_status.append(status);last_out.append(out);last_counts.append(counts)
                                energy_error = out[5]+out[6]
                                momentum_error = max(abs(out[2+k]+out[7+k]) for k in range(3))
                                if status == 0 and not (energy_error == 0 and momentum_error == 0
                                      and out[0] > 0 and out[1] >= 0 and out[12] <= 1
                                      and sum(out[2+k]**2 for k in range(3)) <= out[0]**2):
                                    raise RuntimeError('source endpoint/exchange contract violated')
                                checks.writerow([probe,cell,rho,T,Ye,eta,theta,v,rate_status[v],status,
                                    dt,scale,*counts,out[12],out[0],out[1],out[10],out[11],
                                    energy_error,momentum_error])
                            cf.flush()
                            numbers=[]
                            for v,context in enumerate(contexts):
                                if source_status[v]: numbers.append(0);continue
                                t2,out,counts = D2(),I16(),COUNTS()
                                def one(context=context,t2=t2,out=out,counts=counts):
                                    status=lib.hf_source_batch(context,1,t2,out,counts)
                                    if status: raise RuntimeError('source failed during calibration')
                                number,_ = timeit.Timer(one).autorange()
                                numbers.append(number)
                            for repeat in range(timeit.default_repeat):
                                for k in (0,1):
                                    v=(repeat+k)%2
                                    if not numbers[v]: continue
                                    t2,out,counts = D2(),I16(),COUNTS()
                                    status = lib.hf_source_batch(contexts[v],numbers[v],t2,out,counts)
                                    if status: raise RuntimeError('source failed during measured batch')
                                    timings.writerow([probe,cell,repeat,v,numbers[v],t2[0],t2[1],
                                        t2[0]/numbers[v]*1e6,t2[1]/numbers[v]*1e6,
                                        counts[0],counts[1],counts[2],out[12],status])
                                tf.flush()
                        finally:
                            for context in contexts: lib.hf_source_close(context)
                        probe += 1
                print('source material cell completed',cell,flush=True)
    finally:
        lib.hf_close(h)

if __name__ == '__main__':
    main()
