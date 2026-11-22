#!/usr/bin/env python3
"""Build standalone robust-statistics module and verify statsmodels fixtures."""
from pathlib import Path
import subprocess
import tempfile
root=Path(__file__).resolve().parent.parent
with tempfile.TemporaryDirectory(prefix='sm-robust-moments-') as temp:
    b=Path(temp)
    flags=['-std=f2018','-O2','-fcheck=all','-ffree-line-length-none',
           '-Werror=implicit-interface','-J'+str(b),'-I'+str(b)]
    obj=b/'statsmodels_stattools.o'
    subprocess.run(['gfortran',*flags,'-c',str(root/'src/stattools.f90'),
                    '-o',str(obj)],cwd=b,check=True)
    source=b/'test_robust_direct.f90'
    source.write_text((root/'test/test_robust_moments.f90').read_text().replace(
        'use statsmodels, only :', 'use statsmodels_stattools, only :'))
    exe=b/'test_robust_moments'
    subprocess.run(['gfortran',*flags,str(source),str(obj),'-o',str(exe)],cwd=b,check=True)
    subprocess.run([str(exe),str(root/'test/fixtures/robust_moments_reference.dat'),
                    str(root/'test/fixtures/robust_kurtosis_baselines.dat')],cwd=b,check=True)
print('Focused robust-moments suite PASS')
