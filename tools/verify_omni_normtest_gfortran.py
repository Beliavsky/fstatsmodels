#!/usr/bin/env python3
"""Standalone strict GNU Fortran test for the new omnibus-normality API."""
from pathlib import Path
import subprocess
import tempfile
root=Path(__file__).resolve().parent.parent
with tempfile.TemporaryDirectory(prefix='sm-omni-') as td:
    build=Path(td)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface','-J'+str(build),'-I'+str(build)]
    obj=build/'statsmodels_stattools.o'
    subprocess.run(['gfortran',*flags,'-c',str(root/'src/stattools.f90'),'-o',str(obj)],cwd=build,check=True)
    source=build/'test_omni_direct.f90'
    source.write_text((root/'test/test_omni_normtest.f90').read_text().replace(
        'use statsmodels, only :','use statsmodels_stattools, only :'))
    exe=build/'test_omni'
    subprocess.run(['gfortran',*flags,str(source),str(obj),'-o',str(exe)],cwd=build,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/omni_normtest_reference.dat')],cwd=build,check=True)
print('Standalone omni_normtest regression PASS')
