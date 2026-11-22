#!/usr/bin/env python3
"""Compile the minimal SciFort dependency closure and test Pesaran-Timmermann reference fixture."""
import re
import subprocess
import tempfile
from pathlib import Path
root=Path(__file__).resolve().parent.parent
srcdir=root/'src'
mod_pattern=re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)',re.I|re.M)
use_pattern=re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)',re.I|re.M)
sourcefiles=list(srcdir.rglob('*.f90'))
mods={}; uses={}
for f in sourcefiles:
    data=f.read_text(errors='replace')
    for key in mod_pattern.findall(data):
        if key.lower() in mods: raise RuntimeError(f'duplicate {key}')
        mods[key.lower()]=f
    uses[f]={key.lower() for key in use_pattern.findall(data)}
selected=set()
def add(source):
    if source in selected: return
    selected.add(source)
    for key in uses[source]:
        if key in ('iso_fortran_env','ieee_arithmetic','iso_c_binding','ieee_exceptions'): continue
        if key not in mods: raise RuntimeError(f'missing module {key} from {source}')
        add(mods[key])
add(srcdir/'pesaran_timmermann.f90')
remaining=set(selected)
order=[]
while remaining:
    ready=sorted((f for f in remaining if all(mods.get(key,f) not in remaining or mods.get(key,f)==f
                   for key in uses[f])),key=str)
    if not ready: raise RuntimeError(f'circular dependency: {remaining}')
    order+=ready;remaining.difference_update(ready)
with tempfile.TemporaryDirectory(prefix='statsmodels-pt-') as tmp:
    build=Path(tmp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none','-Werror=implicit-interface',
           f'-J{build}',f'-I{build}']
    objs=[]
    for f in order:
        dest=build/(f.stem+'.o')
        subprocess.run(['gfortran',*flags,'-c',str(f),'-o',str(dest)],cwd=build,check=True)
        objs.append(dest)
    executable=build/'test_pt'
    subprocess.run(['gfortran',*flags,str(root/'test/test_pesaran_timmermann.f90'),
                    *(str(p) for p in objs),'-o',str(executable)],cwd=build,check=True)
    subprocess.run([str(executable),str(root/'test/fixtures/pesaran_timmermann_reference.dat')],cwd=build,check=True)
    # FPM invokes test executables from the package directory with no arguments.
    subprocess.run([str(executable)],cwd=root,check=True)
    print(f'Pesaran-Timmermann verification passed (dependency closure: {len(order)} modules)')
