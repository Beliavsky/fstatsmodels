#!/usr/bin/env python3
"""Compile the BetaModel implementation and test against statsmodels 0.14.6 fixtures.

Runs without FPM. `--all` compiles all library modules and test/example
sources; it does not execute the entire legacy test suite.
"""
from __future__ import annotations
import argparse
import re
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true',help='Compile all modules and tests/examples')
parser.add_argument('--build',type=Path,default=ROOT.parent/'process-build',help='Build cache directory')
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
        if name.lower() in providers:raise RuntimeError(f'Duplicate module {name}')
        providers[name.lower()]=src
order=[];visited=set();active=set()
def visit(p):
    if p in visited:return
    if p in active:raise RuntimeError(f'Cyclic dependency: {p}')
    active.add(p)
    for name in USE.findall(p.read_text(errors='replace')):
        if name.lower() in providers:visit(providers[name.lower()])
    active.remove(p);visited.add(p);order.append(p)
if args.all:
    for path in sorted(set(providers.values())): visit(path)
else:
    visit(providers['statsmodels_betareg'])
    visit(providers['statsmodels'])

objs=[]
for i,src in enumerate(order,1):
    obj=BUILD/(src.stem+'.o')
    if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
        print(f'Compiling {i}/{len(order)}: {src.name}',flush=True)
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                        '-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
    objs.append(str(obj))
for src,fixture in [
    (ROOT/'test'/'test_betareg.f90',ROOT/'test'/'fixtures'/'betareg_reference.dat'),
    (ROOT/'example'/'betareg_example.f90',None),
]:
    exe=BUILD/(src.stem+'.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                    str(src),*objs,'-o',str(exe)],cwd=BUILD,check=True)
    subprocess.run([str(exe),*([str(fixture)] if fixture else [])],
                   cwd=ROOT,check=True)
if args.all:
    count=0
    for src in [*sorted((ROOT/'test').glob('*.f90')),
                *sorted((ROOT/'example').glob('*.f90'))]:
        obj=BUILD/('check_'+src.stem+'.o')
        if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
            subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                            '-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
        count+=1
    print(f'PASS: {len(order)} library source units and {count} tests/examples compile',flush=True)
