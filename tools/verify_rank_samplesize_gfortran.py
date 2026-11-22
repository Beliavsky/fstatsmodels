#!/usr/bin/env python3
"""Compile rank planning closure and test sample size / power against fixtures."""
from pathlib import Path
import re
import subprocess
import tempfile

root=Path(__file__).resolve().parent.parent
srcdir=root/'src'
mod_re=re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)',re.I|re.M)
use_re=re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)',re.I|re.M)
mods={}; uses={}
for path in srcdir.rglob('*.f90'):
    data=path.read_text(errors='replace')
    for mod in mod_re.findall(data):mods[mod.lower()]=path
    uses[path]={m.lower() for m in use_re.findall(data)}
selected=set()
def include(path):
    if path in selected:return
    selected.add(path)
    for name in uses[path]:
        if name in ('iso_fortran_env','ieee_arithmetic','iso_c_binding','ieee_exceptions'):continue
        if name not in mods:raise RuntimeError(f'Unknown module {name} in {path}')
        include(mods[name])
include(srcdir/'nonparametric.f90')
remaining=set(selected); order=[]
while remaining:
    ready=sorted((path for path in remaining if all(mods.get(name,path) not in remaining
        or mods.get(name,path)==path for name in uses[path])),key=str)
    if not ready:raise RuntimeError('Circular module dependency')
    order.extend(ready); remaining.difference_update(ready)
with tempfile.TemporaryDirectory(prefix='sm-rank-size-') as tmp:
    b=Path(tmp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface',f'-J{b}',f'-I{b}']
    objects=[]
    for path in order:
        obj=b/(path.stem+'.o')
        subprocess.run(['gfortran',*flags,'-c',str(path),'-o',str(obj)],cwd=b,check=True)
        objects.append(str(obj))
    exe=b/'test_rank_samplesize'
    subprocess.run(['gfortran',*flags,str(root/'test/test_rank_samplesize.f90'),
                    *objects,'-o',str(exe)],cwd=b,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/rank_samplesize_reference.dat')],cwd=b,check=True)
    subprocess.run([str(exe)],cwd=root,check=True)
    print(f'Rank planning focused test PASS; dependency closure: {len(order)} modules')
