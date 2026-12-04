#!/usr/bin/env python3
"""Build/test binary treatment effects without FPM; --all also compiles all library and test/example sources."""
from __future__ import annotations
import argparse
import re
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true')
parser.add_argument('--build',type=Path,default=ROOT.parent/'treatment-effects-build')
args=parser.parse_args()
BUILD=args.build.resolve()
BUILD.mkdir(parents=True,exist_ok=True)
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=all','-fbacktrace','-O0']
MODULE=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
USE=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for src in sorted((ROOT/'src').rglob('*.f90')):
    for mod in MODULE.findall(src.read_text(errors='replace')):
        if mod.lower() in providers: raise RuntimeError('Duplicate Fortran module '+mod)
        providers[mod.lower()]=src
order=[];visited=set();active=set()
def visit(src):
    if src in visited:return
    if src in active:raise RuntimeError('Circular module dependency '+str(src))
    active.add(src)
    for mod in USE.findall(src.read_text(errors='replace')):
        if mod.lower() in providers:visit(providers[mod.lower()])
    active.remove(src);visited.add(src);order.append(src)
if args.all:
    for src in sorted(set(providers.values())):visit(src)
else:
    visit(providers['statsmodels_treatment_effects'])
    visit(providers['statsmodels'])
objs=[]
for i,src in enumerate(order,1):
    obj=BUILD/(src.stem+'.o')
    dependencies = {providers[m.lower()] for m in USE.findall(src.read_text(errors='replace'))
                    if m.lower() in providers and providers[m.lower()] != src}
    if (not obj.exists() or obj.stat().st_mtime_ns < src.stat().st_mtime_ns
            or any(obj.stat().st_mtime_ns < (BUILD/(dep.stem+'.o')).stat().st_mtime_ns
                   for dep in dependencies)):
        print(f'Compiling library {i}/{len(order)}: {src.relative_to(ROOT)}',flush=True)
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                        '-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
    objs.append(str(obj))
for src,fixture in [(ROOT/'test'/'test_treatment_effects.f90',ROOT/'test'/'fixtures'/'treatment_effects_reference.dat'),
                    (ROOT/'test'/'test_teffects_gmm.f90',ROOT/'test'/'fixtures'/'teffects_gmm_reference.dat'),
                    (ROOT/'test'/'test_teffects_targets.f90',ROOT/'test'/'fixtures'/'teffects_targets_reference.dat'),
                    (ROOT/'test'/'test_teffects_diagnostics.f90',ROOT/'test'/'fixtures'/'teffects_diagnostics_reference.dat'),
                    (ROOT/'test'/'test_teffects_probit.f90',ROOT/'test'/'fixtures'/'teffects_probit_reference.dat'),
                    (ROOT/'example'/'treatment_effects_example.f90',None),
                    (ROOT/'example'/'teffects_diagnostics_example.f90',None),
                    (ROOT/'example'/'teffects_probit_example.f90',None)]:
    exe=BUILD/(src.stem+'.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                    str(src),*objs,'-o',str(exe)],cwd=BUILD,check=True)
    subprocess.run([str(exe),*([str(fixture)] if fixture else [])],cwd=ROOT,check=True)
if args.all:
    count=0
    for src in [*sorted((ROOT/'test').glob('*.f90')),*sorted((ROOT/'example').glob('*.f90'))]:
        obj=BUILD/('check_'+src.stem+'.o')
        if (not obj.exists() or obj.stat().st_mtime_ns < src.stat().st_mtime_ns
                or any(obj.stat().st_mtime_ns < Path(lib).stat().st_mtime_ns for lib in objs)):
            subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                            '-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
        count+=1
    print(f'PASS: {len(order)} library source units and {count} test/example sources compile',flush=True)
