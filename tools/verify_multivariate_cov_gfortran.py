#!/usr/bin/env python3
"""Compile minimal SciFort dependency closure and check statsmodels covariance tests.

Requires only gfortran and Python's standard library; reference fixtures are
pre-generated and checked into the FPM package. No installed statsmodels needed.
"""
import re
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parent.parent
srcdir = root/'src'
module_pattern=re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)', re.I|re.M)
use_pattern=re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)', re.I|re.M)

sources = list(srcdir.rglob('*.f90'))
owners={}
uses={}
for src in sources:
    txt=src.read_text(errors='replace')
    for mod in module_pattern.findall(txt):
        mod=mod.lower()
        if mod in owners: raise RuntimeError(f'Duplicate module {mod}')
        owners[mod]=src
    uses[src]={s.lower() for s in use_pattern.findall(txt)}

target=srcdir/'multivariate_cov.f90'
closure=set()
def add_dependencies(src):
    if src in closure: return
    closure.add(src)
    for dep in uses[src]:
        if dep in ('iso_fortran_env','ieee_arithmetic','iso_c_binding'): continue
        if dep not in owners: raise RuntimeError(f'Missing module {dep} used by {src.name}')
        add_dependencies(owners[dep])
add_dependencies(target)
remaining=set(closure)
order=[]
while remaining:
    ready=sorted((p for p in remaining if all(owners.get(dep,p) not in remaining or owners.get(dep,p)==p
                                             for dep in uses[p])),key=str)
    if not ready: raise RuntimeError(f'Circular module dependencies: {remaining}')
    for p in ready:
        remaining.remove(p)
        order.append(p)
with tempfile.TemporaryDirectory(prefix='sm-multivariate-cov-') as build:
    work=Path(build)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface',f'-J{work}',f'-I{work}']
    objects=[]
    for src in order:
        obj=work/(src.stem+'.o')
        subprocess.run(['gfortran',*flags,'-c',str(src),'-o',str(obj)],cwd=work,check=True)
        objects.append(obj)
    executable=work/'check_multivariate_cov'
    subprocess.run(['gfortran',*flags,str(root/'test/test_multivariate_cov.f90'),
                    *(str(obj) for obj in objects),'-o',str(executable)],cwd=work,check=True)
    subprocess.run([str(executable),str(root/'test/fixtures/multivariate_cov_statsmodels_reference.dat')],
                   cwd=work,check=True)
    print(f'Multivariate covariance test passed ({len(order)} compiled dependency modules)')
