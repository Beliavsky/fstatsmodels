#!/usr/bin/env python3
"""Focused Jonckheere-Terpstra tests with strict GNU Fortran interfaces."""
from pathlib import Path
import subprocess
import tempfile

root = Path(__file__).resolve().parent.parent
with tempfile.TemporaryDirectory(prefix='sm-jt-') as tmp:
    build = Path(tmp)
    flags = ['-std=f2018', '-O2', '-fcheck=all', '-Werror=implicit-interface',
             '-ffree-line-length-none', '-J'+str(build), '-I'+str(build)]
    obj = build/'statsmodels_jonckheere_terpstra.o'
    exe = build/'test_jonckheere_terpstra'
    subprocess.run(['gfortran', *flags, '-c',
        str(root/'src/jonckheere_terpstra.f90'), '-o', str(obj)],
        cwd=build, check=True)
    subprocess.run(['gfortran', *flags,
        str(root/'test/test_jonckheere_terpstra.f90'), str(obj), '-o', str(exe)],
        cwd=build, check=True)
    subprocess.run([str(exe), str(root/'test/fixtures/jonckheere_terpstra_reference.dat')],
        cwd=build, check=True)
    # Under FPM the test program may be invoked from the package root.
    subprocess.run([str(exe)],cwd=root,check=True)
    print('Jonckheere-Terpstra focused tests: PASS')
