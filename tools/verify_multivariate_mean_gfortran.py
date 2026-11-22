#!/usr/bin/env python3
"""Verify Hotelling tests, multivariate confidence intervals, and dependencies.

Requires GNU Fortran and Python 3 standard library only; uses stored reference
fixtures made from Python statsmodels and SciPy by make_multivariate_mean_reference.py.
"""
import re
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parent.parent
srcdir = root / 'src'
module_re = re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)([a-z]\w*)', re.I | re.M)
use_re = re.compile(r'^\s*use\b\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?([a-z]\w*)', re.I | re.M)
modules = {}
uses = {}
for src in srcdir.rglob('*.f90'):
    source = src.read_text(errors='replace')
    for mod in module_re.findall(source):
        mod = mod.lower()
        if mod in modules:
            raise RuntimeError(f'Module defined more than once: {mod}')
        modules[mod] = src
    uses[src] = {m.lower() for m in use_re.findall(source)}
closure = set()
def visit(src):
    if src in closure:
        return
    closure.add(src)
    for dep in uses[src]:
        if dep in ('iso_fortran_env', 'ieee_arithmetic', 'iso_c_binding'):
            continue
        if dep not in modules:
            raise RuntimeError(f'Unresolved dependency {dep} in {src.name}')
        visit(modules[dep])
visit(srcdir / 'multivariate_mean.f90')
remaining = set(closure)
order = []
while remaining:
    ready = sorted((p for p in remaining if all(modules.get(d, p) not in remaining or modules.get(d, p) == p
                                               for d in uses[p])), key=str)
    if not ready:
        raise RuntimeError('Module dependency cycle in ' + str(remaining))
    for p in ready:
        order.append(p)
        remaining.remove(p)
with tempfile.TemporaryDirectory(prefix='sm-mvmean-') as temp:
    work = Path(temp)
    flags = ['-std=f2018', '-O2', '-fcheck=all', '-ffree-line-length-none',
             '-Werror=implicit-interface', f'-J{work}', f'-I{work}']
    objects = []
    for src in order:
        obj = work / (src.stem + '.o')
        subprocess.run(['gfortran', *flags, '-c', str(src), '-o', str(obj)],
                       cwd=work, check=True)
        objects.append(obj)
    target = work / 'test_multivariate_mean'
    subprocess.run(['gfortran', *flags, str(root/'test/test_multivariate_mean.f90'),
                    *(str(obj) for obj in objects), '-o', str(target)], cwd=work, check=True)
    subprocess.run([str(target), str(root/'test/fixtures/multivariate_mean_statsmodels_reference.dat')],
                   cwd=work, check=True)
    print(f'Focused Hotelling/mean CI test passed; {len(order)} dependency modules compiled')
