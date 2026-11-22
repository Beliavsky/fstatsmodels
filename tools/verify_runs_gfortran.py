#!/usr/bin/env python3
"""Build run/sign/median algorithm dependency closure and check Python fixtures."""
from pathlib import Path
import re
import subprocess
import tempfile

root=Path(__file__).resolve().parent.parent
srcdir=root/'src'
module_re=re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)',re.I|re.M)
use_re=re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)',re.I|re.M)
mods={}; uses={}
for path in srcdir.rglob('*.f90'):
    data=path.read_text(errors='replace')
    for name in module_re.findall(data):mods[name.lower()]=path
    uses[path]={u.lower() for u in use_re.findall(data)}
selected=set()
def include(path):
    if path in selected:return
    selected.add(path)
    for name in uses[path]:
        if name in ('iso_fortran_env','ieee_arithmetic','iso_c_binding','ieee_exceptions'):continue
        if name not in mods:raise RuntimeError(f'Missing module {name} in {path}')
        include(mods[name])
include(srcdir/'nonparametric.f90')
remaining=set(selected); order=[]
while remaining:
    ready=sorted((path for path in remaining if all(mods.get(name,path) not in remaining
        or mods.get(name,path)==path for name in uses[path])),key=str)
    if not ready:raise RuntimeError('Circular module dependency')
    order.extend(ready); remaining.difference_update(ready)
with tempfile.TemporaryDirectory(prefix='sm-runs-') as tmp:
    b=Path(tmp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface',f'-J{b}',f'-I{b}']
    objects=[]
    for path in order:
        obj=b/(path.relative_to(srcdir).as_posix().replace('/','__').replace('.f90','.o'))
        subprocess.run(['gfortran',*flags,'-c',str(path),'-o',str(obj)],cwd=b,check=True)
        objects.append(str(obj))
    exe=b/'test_runs'
    subprocess.run(['gfortran',*flags,str(root/'test/test_runs.f90'),*objects,'-o',str(exe)],cwd=b,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/runs_reference.dat')],cwd=b,check=True)
    subprocess.run([str(exe)],cwd=b,check=True)
    print(f'Focused nonparametric tests PASS; closure: {len(order)} modules')
