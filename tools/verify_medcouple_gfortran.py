#!/usr/bin/env python3
"""Strictly build the new exact medcouple module and compare Python references."""
from pathlib import Path
import subprocess
import tempfile
root=Path(__file__).resolve().parent.parent
with tempfile.TemporaryDirectory(prefix='sm-medcouple-') as temp:
    b=Path(temp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface','-J'+str(b),'-I'+str(b)]
    unit=b/'statsmodels_stattools.o'
    subprocess.run(['gfortran',*flags,'-c',str(root/'src/stattools.f90'),
                    '-o',str(unit)],cwd=b,check=True)
    content=(root/'test/test_medcouple.f90').read_text()
    content=content.replace('use statsmodels, only : medcouple',
                            'use statsmodels_stattools, only : medcouple')
    source=b/'test_medcouple_direct.f90'
    source.write_text(content)
    exe=b/'test_medcouple'
    subprocess.run(['gfortran',*flags,str(source),str(unit),'-o',str(exe)],cwd=b,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/medcouple_reference.dat')],cwd=b,check=True)
print('Focused medcouple tests PASS')
