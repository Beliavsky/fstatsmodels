#!/usr/bin/env python3
"""Run representative earlier algorithm suites against the assembled v0.214.0 library.

Requires completed `verify_zigp_gfortran.py --all` in the default build folder.
"""
from pathlib import Path
import subprocess
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT.parent/'process-build'
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface','-fcheck=all','-fbacktrace','-O0']
objects=sorted(str(p) for p in BUILD.glob('*.o') if not p.name.startswith('check_'))
if len(objects)<170: raise SystemExit(f'Only {len(objects)} library objects available in {BUILD}')
tests=['elastic_net','nonlinear_ls','truncated_generalized_poisson','generalized_poisson',
       'treatment_effects','sur','gls','mnlogit','betareg','gp_exact','gp_projected',
       'tmodel','truncated_poisson','truncated_negbin']
for i,mod in enumerate(tests,1):
    src=ROOT/'test'/f'test_{mod}.f90'
    exe=BUILD/f'check_run_{mod}.exe'
    print(f'[{i}/{len(tests)}] {src.name}',flush=True)
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),str(src),
                    *objects,'-o',str(exe)],cwd=BUILD,check=True,stdout=subprocess.DEVNULL)
    subprocess.run([str(exe)],cwd=ROOT,check=True)
print(f'PASS: {len(tests)} previous numerical regression suites',flush=True)
