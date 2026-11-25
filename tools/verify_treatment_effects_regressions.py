#!/usr/bin/env python3
"""Link/run selected previous-release numerical suites against the v0.209 library build."""
from pathlib import Path
import subprocess
ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT.parent / 'build'
# Keep the selected tests stable to make this script independently repeatable.
suites = ['sur', 'gls', 'mnlogit', 'betareg', 'tmodel',
          'truncated_poisson', 'truncated_negbin', 'gp_exact', 'gp_projected']
sources = sorted((ROOT/'src').rglob('*.f90'))
objects = [BUILD/(p.stem+'.o') for p in sources]
assert all(p.exists() for p in objects), 'Run verify_treatment_effects_gfortran.py --all first'
flags = ['-std=f2018', '-ffree-line-length-none', '-Werror=implicit-interface', '-fcheck=all', '-O0']
for test in suites:
    src = ROOT/'test'/f'test_{test}.f90'
    exe = BUILD/f'test_{test}_regression.exe'
    subprocess.run(['gfortran',*flags,'-I'+str(BUILD),'-J'+str(BUILD),
                    str(src),*[str(p) for p in objects],'-o',str(exe)],
                   cwd=BUILD,check=True,stdout=subprocess.DEVNULL)
    out=subprocess.run([str(exe)],cwd=ROOT,check=True,capture_output=True,text=True)
    print(f'{test}: {out.stdout.strip().splitlines()[-1]}',flush=True)
print(f'PASS: {len(suites)} earlier-release numerical suites executed',flush=True)
