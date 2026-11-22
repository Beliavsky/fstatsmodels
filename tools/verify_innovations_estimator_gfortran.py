#!/usr/bin/env python3
"""Reproduce v0.198.0 innovations MA estimation Fortran checks.

Run from either package root:
    python tools/verify_innovations_estimator_gfortran.py
    python tools/verify_innovations_estimator_gfortran.py --all

When a compatible v0.197.0 object cache exists beside the package, copy its
previously verified modules/objects to avoid recompiling 150 unchanged files.
The innovations estimator and umbrella module are always rebuilt.
"""
from __future__ import annotations
import re
import shutil
import subprocess
import sys
from pathlib import Path
from time import monotonic

root = Path(__file__).resolve().parents[1]
name=root.name
base=root.parent
cache=base/('innovations-mle-build-'+name)
build=base/('innovations-estimator-build-'+name)
build.mkdir(exist_ok=True)
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=all','-O0','-fmax-errors=1']
libs=[] if name.endswith('portable') else ['-llapack','-lblas']
start=monotonic()
if cache.is_dir():
    for path in cache.iterdir():
        if path.suffix not in ('.o','.mod'):
            continue
        dest=build/path.name
        if dest.exists() or dest.is_symlink():
            continue
        if path.suffix=='.o':
            dest.symlink_to(path)
        else:
            shutil.copy2(path,dest)

module_re=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
use_re=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for path in sorted((root/'src').rglob('*.f90')):
    for m in module_re.findall(path.read_text(errors='replace')):
        if m.lower() in providers: raise RuntimeError('Duplicate module '+m)
        providers[m.lower()]=path
order=[]; seen=set(); active=set(); deps={}
def visit(p:Path):
    if p in seen:return
    if p in active: raise RuntimeError('Dependency cycle: '+str(p))
    active.add(p); dep=set()
    for m in use_re.findall(p.read_text(errors='replace')):
        ref=providers.get(m.lower())
        if ref is not None and ref != p:
            visit(ref);dep.add(ref)
    active.remove(p);seen.add(p);deps[p]=dep;order.append(p)
for p in sorted(set(providers.values())):visit(p)
changed={'innovations_estimator','statsmodels'}
rebuilt=set();objects=[]
def compile_source(src:Path,obj:Path):
    if obj.is_symlink():obj.unlink()
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    '-c',str(src),'-o',str(obj)],check=True,cwd=build)
for i,p in enumerate(order,1):
    obj=build/(p.stem+'.o')
    needs=(not obj.exists() or p.stem in changed or
           any(d in rebuilt for d in deps[p]) or
           (not cache.is_dir() and obj.stat().st_mtime<p.stat().st_mtime))
    if needs:
        compile_source(p,obj)
        rebuilt.add(p)
    objects.append(str(obj))
print(f'{name}: checked {len(order)} library modules ({len(rebuilt)} newly compiled)',flush=True)

def run_program(stem:str,folder:str='test'):
    src=root/folder/(stem+'.f90')
    if not src.exists():raise FileNotFoundError(src)
    exe=build/(stem+'.exe')
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    str(src),*objects,*libs,'-o',str(exe)],check=True,cwd=build)
    args=[]
    if stem=='test_innovations':
        args=[str(root/'test/fixtures/innovations_reference.dat'),
              str(root/'test/fixtures/innovations_filter_reference.dat')]
    subprocess.run([str(exe),*args],check=True,cwd=root)
    print(f'{name}: PASS {stem}',flush=True)

for stem, folder in [
    ('test_innovations_estimator','test'),
    ('innovations_estimator_example','example'),
    ('test_innovations_mle','test'),
    ('test_hannan_rissanen','test'),
    ('test_innovations','test'),
    ('test_arma_exact','test'),
    ('test_arima','test'),
    ('test_regression','test'),
    ('rates_example','example'),
]:
    if (root/folder/(stem+'.f90')).exists(): run_program(stem,folder)

if '--all' in sys.argv[1:]:
    files=sorted((root/'test').rglob('*.f90'))+sorted((root/'example').rglob('*.f90'))
    ncompiled=0
    for idx,p in enumerate(files,1):
        obj=build/('check_'+p.parent.name+'_'+p.stem+'.o')
        if p.stem in ('test_innovations_estimator','innovations_estimator_example') or not obj.exists() or (not cache.is_dir() and obj.stat().st_mtime<p.stat().st_mtime):
            compile_source(p,obj);ncompiled+=1
        if idx%100==0 or idx==len(files):
            print(f'{name}: {idx}/{len(files)} test/example source files checked ({ncompiled} newly compiled)',flush=True)
print(f'{name}: v0.198.0 verified in {monotonic()-start:.1f}s',flush=True)
