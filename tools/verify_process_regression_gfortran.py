#!/usr/bin/env python3
"""Compile ProcessMLE and verify it against deterministic Python statsmodels cases.

No FPM installation is needed. Use from either the project root or this folder.
`--all` checks all Fortran library modules and every test/example source for syntax.
"""
from __future__ import annotations
import argparse
import re
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all', action='store_true', help='Compile every project module and test/example')
parser.add_argument('--build', type=Path, default=ROOT.parent/'process-build',help='Compiler output directory')
args=parser.parse_args()
BUILD=args.build.resolve()
BUILD.mkdir(parents=True,exist_ok=True)
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=all','-fbacktrace','-O0']
MODULE=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
USE=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for src in sorted((ROOT/'src').rglob('*.f90')):
    for name in MODULE.findall(src.read_text(errors='replace')):
        if name.lower() in providers: raise RuntimeError(f'duplicate module {name}')
        providers[name.lower()]=src
order=[]; visited=set(); active=set()
def visit(p):
    if p in visited:return
    if p in active:raise RuntimeError(f'cyclic module dependency: {p}')
    active.add(p)
    for name in USE.findall(p.read_text(errors='replace')):
        if name.lower() in providers:visit(providers[name.lower()])
    active.remove(p);visited.add(p);order.append(p)
if args.all:
    for path in sorted(set(providers.values())):visit(path)
else:
    visit(providers['statsmodels_process_regression'])
    visit(providers['statsmodels_gp_exact'])
    visit(providers['statsmodels_gp_projected'])
if args.all:print('Full-module verification enabled',flush=True)
objs=[]
for i,src in enumerate(order,1):
    obj=BUILD/(src.stem+'.o')
    if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
        print(f'Compiling module {i}/{len(order)}: {src.name}',flush=True)
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),'-o',str(obj)],
                       cwd=BUILD,check=True)
    objs.append(str(obj))
for stem in ['test_process_regression','test_process_regression_fit','test_gp_exact','test_gp_projected']:
    src=ROOT/'test'/(stem+'.f90')
    exe=BUILD/(stem+'.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),str(src),*objs,
                    '-o',str(exe)],cwd=BUILD,check=True)
    subprocess.run([str(exe),str(ROOT/'test'/'fixtures'/
                    ('gp_exact_reference.dat' if stem=='test_gp_exact' else
                     'gp_projected_reference.dat' if stem=='test_gp_projected' else
                     'process_mle_fit_reference.dat' if stem.endswith('_fit') else 'process_mle_reference.dat'))],
                   cwd=ROOT,check=True)
if args.all:
    count=0
    for src in list(sorted((ROOT/'test').glob('*.f90')))+list(sorted((ROOT/'example').glob('*.f90'))):
        obj=BUILD/('check_'+src.stem+'.o')
        if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
            subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),
                            '-o',str(obj)],cwd=BUILD,check=True)
        count+=1
    print(f'PASS: {len(order)} modules and {count} tests/examples compile (cached unchanged objects)',flush=True)
