#!/usr/bin/env python3
"""Compile/verify the v0.197.0 innovations-likelihood ARMA estimator.

From either FPM package root:
    python tools/verify_innovations_mle_gfortran.py
    python tools/verify_innovations_mle_gfortran.py --all
    python tools/verify_innovations_mle_gfortran.py --all --reuse /path/to/previous/build

The optional --reuse path holds ABI-compatible object and module files from a
verified earlier build. The new and modified modules are always rebuilt.
"""
from __future__ import annotations
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
argv=sys.argv[1:]
check_all='--all' in argv
reuse=None
if '--reuse' in argv:
    idx=argv.index('--reuse')
    if len(argv)<=idx+1:
        raise SystemExit('--reuse requires a build directory')
    reuse=Path(argv[idx+1]).resolve()
    if not reuse.is_dir():
        raise SystemExit('No such build directory: '+str(reuse))
name=root.name
build=root.parent/('innovations-mle-build-'+name)
build.mkdir(parents=True,exist_ok=True)
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-O0','-fcheck=all']
libs=[] if name.endswith('portable') else ['-llapack','-lblas']
start=time.monotonic()
if reuse:
    for file in reuse.iterdir():
        if file.suffix not in ('.o','.mod') or file.name.startswith(('test_','example_')):
            continue
        dest=build/file.name
        if dest.exists() or dest.is_symlink():
            continue
        if file.suffix=='.o':
            dest.symlink_to(file)
        else:
            shutil.copy2(file,dest)

def compile_source(src:Path,obj:Path):
    if obj.is_symlink():obj.unlink()
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    '-c',str(src),'-o',str(obj)],check=True,cwd=build)

module_re=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
use_re=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
provided={}
for path in sorted((root/'src').rglob('*.f90')):
    for module in module_re.findall(path.read_text(errors='replace')):
        if module.lower() in provided:
            raise RuntimeError('Duplicate module '+module)
        provided[module.lower()]=path
visiting,visited,order,deps=set(),set(),[],{}
def visit(path):
    if path in visited:return
    if path in visiting:raise RuntimeError('Cyclic dependency for '+str(path))
    visiting.add(path)
    direct=set()
    for name in use_re.findall(path.read_text(errors='replace')):
        dep=provided.get(name.lower())
        if dep is not None and dep!=path:
            visit(dep);direct.add(dep)
    visiting.remove(path);visited.add(path);deps[path]=direct;order.append(path)
for path in sorted(set(provided.values())):visit(path)
changed={'innovations_mle','statsmodels'}
rebuilt=set()
objects=[]
for path in order:
    obj=build/(path.stem+'.o')
    stale=(not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime)
           or any(d in rebuilt for d in deps[path]))
    if reuse and path.stem in changed:stale=True
    if stale:
        compile_source(path,obj)
        rebuilt.add(path)
    objects.append(str(obj))
print(f'{name}: compiled/reused {len(order)} library source files ({len(rebuilt)} compiled)',flush=True)

def verify(test_name,folder='test'):
    source=root/folder/(test_name+'.f90')
    exe=build/(test_name+'.exe')
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    str(source),*objects,*libs,'-o',str(exe)],check=True,cwd=build)
    args=[]
    if test_name=='test_innovations':
        args=[str(root/'test/fixtures/innovations_reference.dat'),
              str(root/'test/fixtures/innovations_filter_reference.dat')]
    subprocess.run([str(exe),*args],check=True,cwd=root)
    print(f'{name}: PASS {test_name}',flush=True)

for test_name,folder in [
    ('test_innovations_mle','test'),
    ('innovations_mle_example','example'),
    ('test_hannan_rissanen','test'),
    ('test_innovations','test'),
    ('test_arima','test'),
    ('test_arma_exact','test'),
    ('test_regression','test'),
    ('test_simulation_smoother','test'),
    ('rates_example','example'),
]:
    if (root/folder/(test_name+'.f90')).exists():
        # The simulation smoother test needs an external CLI fixture, so skip
        # here; its own verifier is retained and runnable independently.
        if test_name=='test_simulation_smoother':continue
        verify(test_name,folder)
if check_all:
    paths=sorted((root/'test').rglob('*.f90'))+sorted((root/'example').rglob('*.f90'))
    compiled=0
    for count,path in enumerate(paths,1):
        obj=build/('check_'+path.parent.name+'_'+path.stem+'.o')
        stale=(not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime))
        if reuse and path.stem in ('test_innovations_mle','innovations_mle_example'):
            stale=True
        if stale:
            compile_source(path,obj)
            compiled+=1
        if count%100==0 or count==len(paths):
            print(f'{name}: {count}/{len(paths)} test/example sources checked ({compiled} compiled)',flush=True)
print(f'{name}: INNOVATIONS MLE VERIFIED in {time.monotonic()-start:.1f}s',flush=True)
