#!/usr/bin/env python3
"""Compile the rank-comparison dependency closure, compare fixtures, and test API."""
from pathlib import Path
import re
import subprocess
import tempfile

root=Path(__file__).resolve().parent.parent
srcdir=root/'src'
module_re=re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)',re.I|re.M)
use_re=re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)',re.I|re.M)
sources=list(srcdir.rglob('*.f90'))
mods={}
uses={}
for f in sources:
    content=f.read_text(errors='replace')
    for name in module_re.findall(content):
        name=name.lower()
        if name in mods: raise RuntimeError(f'Duplicate module {name}')
        mods[name]=f
    uses[f]={name.lower() for name in use_re.findall(content)}
selected=set()
def include(f):
    if f in selected:return
    selected.add(f)
    for name in uses[f]:
        if name in ('iso_fortran_env','ieee_arithmetic','iso_c_binding','ieee_exceptions'):continue
        if name not in mods:raise RuntimeError(f'Unresolved {name} in {f}')
        include(mods[name])
include(srcdir/'rank_compare.f90')
remaining=set(selected)
order=[]
while remaining:
    ready=sorted((f for f in remaining if all(mods.get(name,f) not in remaining or mods.get(name,f)==f
        for name in uses[f])),key=str)
    if not ready:raise RuntimeError('Circular dependency')
    order+=ready
    remaining.difference_update(ready)
with tempfile.TemporaryDirectory(prefix='sm-rank-compare-') as tmp:
    build=Path(tmp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface',f'-J{build}',f'-I{build}']
    objects=[]
    for f in order:
        obj=build/(f.stem+'.o')
        subprocess.run(['gfortran',*flags,'-c',str(f),'-o',str(obj)],cwd=build,check=True)
        objects.append(obj)
    exe=build/'test_rank_compare'
    subprocess.run(['gfortran',*flags,str(root/'test/test_rank_compare.f90'),
                    *(str(o) for o in objects),'-o',str(exe)],cwd=build,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/rank_compare_reference.dat')],cwd=build,check=True)
    subprocess.run([str(exe)],cwd=root,check=True)
    print(f'Rank comparison focused test PASS; dependency closure: {len(order)} modules')
