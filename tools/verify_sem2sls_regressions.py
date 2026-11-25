#!/usr/bin/env python3
"""Compile and execute selected existing runtime suites against the new simultaneous-equations 2SLS library.

First execute verify_sem2sls_gfortran.py --all, which compiles the library.
"""
import argparse
from pathlib import Path
import subprocess
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--build',type=Path,default=ROOT.parent/'build_225_clean')
args=parser.parse_args()
build=args.build.resolve()
objects=[str(o) for o in sorted(build.glob('*.o')) if not o.name.startswith(('check_','strict_'))]
assert (build/'ar_moment_estimators.o').is_file(), 'Build the new simultaneous-equations 2SLS library first'
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface','-fcheck=all','-O0']
names=['gee','ar_moment_estimators','burg_ar','pacf_burg','kernel_regression',
       'conditional_kde','glm_negative_binomial','glm_power','sur','mnlogit',
       'tmodel','generalized_poisson','elastic_net','glm_influence','robust_scale']
for i,name in enumerate(names,1):
    src=ROOT/'test'/f'test_{name}.f90'
    if not src.is_file(): raise FileNotFoundError(src)
    executable=build/f'regression_{name}.exe'
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    str(src),*objects,'-o',str(executable)],cwd=build,check=True,
                    stdout=subprocess.DEVNULL)
    subprocess.run([str(executable)],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
    print(f'PASS {i}/{len(names)}: {name}',flush=True)
print(f'PASS: all {len(names)} selected previous runtime suites',flush=True)
