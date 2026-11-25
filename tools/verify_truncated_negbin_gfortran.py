#!/usr/bin/env python3
"""Build and execute left-truncated negative-binomial P regression reference tests without FPM.

--all also compiles every other module, test, and example (it does not run all
legacy tests). The default uses a reusable object cache.
"""
from __future__ import annotations
import argparse
import re
import subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true')
parser.add_argument('--build',type=Path,default=ROOT.parent/'negbin-build')
args=parser.parse_args()
BUILD=args.build.resolve(); BUILD.mkdir(parents=True,exist_ok=True)
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=all','-fbacktrace','-O0']
MODULE=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
USE=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for src in sorted((ROOT/'src').rglob('*.f90')):
    for mod in MODULE.findall(src.read_text(errors='replace')):
        if mod.lower() in providers:raise RuntimeError('Duplicate module '+mod)
        providers[mod.lower()]=src
order=[];visited=set();active=set()
def visit(src):
    if src in visited:return
    if src in active:raise RuntimeError('Cyclic module dependency '+str(src))
    active.add(src)
    for name in USE.findall(src.read_text(errors='replace')):
        if name.lower() in providers:visit(providers[name.lower()])
    active.remove(src);visited.add(src);order.append(src)
if args.all:
    for src in sorted(set(providers.values())):visit(src)
else:
    visit(providers['statsmodels_truncated_negbin']);visit(providers['statsmodels'])
objs=[]
for i,src in enumerate(order,1):
    obj=BUILD/(src.stem+'.o')
    if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
        print(f'Compiling {i}/{len(order)}: {src.name}',flush=True)
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),'-o',str(obj)],
                       cwd=BUILD,check=True)
    objs.append(str(obj))
for src,fixture in [(ROOT/'test'/'test_truncated_negbin.f90',ROOT/'test'/'fixtures'/'truncated_negbin_reference.dat'),
                    (ROOT/'example'/'truncated_negbin_example.f90',None)]:
    exe=BUILD/(src.stem+'.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),str(src),*objs,'-o',str(exe)],
                   cwd=BUILD,check=True)
    subprocess.run([str(exe),*([str(fixture)] if fixture else [])],cwd=ROOT,check=True)
if args.all:
    count=0
    for src in [*sorted((ROOT/'test').glob('*.f90')),*sorted((ROOT/'example').glob('*.f90'))]:
        obj=BUILD/('check_'+src.stem+'.o')
        if not obj.exists() or obj.stat().st_mtime<src.stat().st_mtime:
            subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),'-o',str(obj)],
                           cwd=BUILD,check=True)
        count+=1
    print(f'PASS: {len(order)} library source units and {count} test/example sources compile',flush=True)
