#!/usr/bin/env python3
"""Run selected pre-v0.217.0 Fortran numerical suites against compiled updated modules."""
from __future__ import annotations
import subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT.parent/'build_217'
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface','-fcheck=all','-fbacktrace','-O0']
OBJECTS=sorted(str(x) for x in BUILD.glob('*.o') if not x.name.startswith('check_'))
TESTS=['test_bayes_mixed_glm','test_bayes_mixed_glm_vb','test_glm','test_glm_power','test_generalized_poisson','test_truncated_negbin','test_elastic_net','test_nonlinear_ls','test_zigp','test_treatment_effects','test_sur','test_mnlogit','test_gp_exact','test_gp_projected','test_truncated_generalized_poisson']
for name in TESTS:
    src=ROOT/'test'/f'{name}.f90'
    exe=BUILD/(name+'_regression.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),str(src),*OBJECTS,'-o',str(exe)],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
    print('Running prior suite:',name,flush=True)
    subprocess.run([str(exe)],cwd=ROOT,check=True)
print('PASS:',len(TESTS),'selected prior test suites compiled, linked and executed',flush=True)
