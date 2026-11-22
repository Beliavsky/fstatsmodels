#!/usr/bin/env python3
"""Verify Durbin--Koopman state-space simulation smoothing (v0.195.0).

Usage from either FPM package root:
    python tools/verify_simulation_smoother_gfortran.py
    python tools/verify_simulation_smoother_gfortran.py --all
    python tools/verify_simulation_smoother_gfortran.py --all --reuse /path/to/ABI-compatible-v0.194-build

--reuse loads previously compiled *unchanged* modules and test objects;
modified modules and their dependents are always recompiled.
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
args=sys.argv[1:]
check_all='--all' in args
reuse=None
if '--reuse' in args:
    idx=args.index('--reuse')
    if len(args)<=idx+1:
        raise SystemExit('--reuse requires a directory')
    reuse=Path(args[idx+1]).resolve()
    if not reuse.is_dir():
        raise SystemExit(f'No such build object directory: {reuse}')
name=root.name
build=root.parent/('simulation-smoother-build-'+name)
build.mkdir(parents=True,exist_ok=True)
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface','-O0','-fcheck=all']
libs=[] if name.endswith('portable') else ['-llapack','-lblas']
start=time.monotonic()
if reuse:
    for file in reuse.iterdir():
        if file.suffix not in ('.o','.mod'):
            continue
        dest=build/file.name
        if dest.exists() or dest.is_symlink():
            continue
        if file.suffix=='.o':
            dest.symlink_to(file)
        else:
            shutil.copy2(file,dest)


def compile_source(src:Path,obj:Path):
    if obj.is_symlink():
        obj.unlink()
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    '-c',str(src),'-o',str(obj)],check=True,cwd=build)

module_re=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
use_re=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
provided={}
for path in sorted((root/'src').rglob('*.f90')):
    for module in module_re.findall(path.read_text(errors='replace')):
        if module.lower() in provided:
            raise RuntimeError('Duplicate module: '+module)
        provided[module.lower()]=path
visiting,visited,order,deps=set(),set(),[],{}
def visit(path):
    if path in visited:return
    if path in visiting:raise RuntimeError('Cyclic module dependencies: '+str(path))
    visiting.add(path)
    direct=set()
    for name in use_re.findall(path.read_text(errors='replace')):
        dep=provided.get(name.lower())
        if dep is not None and dep!=path:
            visit(dep);direct.add(dep)
    visiting.remove(path);visited.add(path);deps[path]=direct;order.append(path)
for path in sorted(set(provided.values())):visit(path)
changed={'simulation_smoother','statsmodels'}
rebuilt=set();objects=[]
for path in order:
    obj=build/(path.stem+'.o')
    stale=(not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime)
           or any(d in rebuilt for d in deps[path]))
    if reuse and path.stem in changed:stale=True
    if stale:
        compile_source(path,obj)
        rebuilt.add(path)
    objects.append(str(obj))
print(f'{root.name}: compiled/reused {len(order)} library files ({len(rebuilt)} newly compiled)',flush=True)


def verify(exename,folder='test',fixture=None):
    src=root/folder/(exename+'.f90')
    if not src.exists():raise RuntimeError(f'Missing test/example: {src}')
    exe=build/(exename+'.exe')
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    str(src),*objects,*libs,'-o',str(exe)],check=True,cwd=build)
    command=[str(exe)]
    if fixture:command.append(str(root/'test'/'data'/fixture))
    subprocess.run(command,check=True,cwd=root)
    print(f'{root.name}: PASS {exename}'+(f' ({fixture})' if fixture else ''),flush=True)

verify('test_simulation_smoother',fixture='simulation_smoother_reference_0195.txt')
verify('test_simulation_smoother',fixture='simulation_smoother_dense_reference_0195.txt')
verify('simulation_smoother_example','example')
verify('test_news_timevarying',fixture='news_timevarying_reference_0194.txt')
verify('test_news',fixture='news_reference_0193.txt')
verify('test_news',fixture='news_correlated_reference_0193.txt')
for exename,folder,fixture in [
    ('test_sarimax_state','test',None),
    ('test_dynamic_factor_mq','test',None),
    ('test_varmax','test',None),
    ('test_tsa','test',None),
    ('test_regression','test',None),
    ('test_deterministic','test','deterministic_reference_0192.txt'),
    ('test_factor_rotation','test','factor_rotation_reference_0191.txt'),
    ('rates_example','example',None),
]:
    verify(exename,folder,fixture)

if check_all:
    paths=sorted((root/'test').rglob('*.f90'))+sorted((root/'example').rglob('*.f90'))
    compiled=0
    for count,path in enumerate(paths,1):
        obj=build/('check_'+path.parent.name+'_'+path.stem+'.o')
        stale=(not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime))
        if reuse and path.stem in ('test_simulation_smoother','simulation_smoother_example'):
            stale=True
        if stale:
            compile_source(path,obj)
            compiled+=1
        if count%100==0 or count==len(paths):
            print(f'{root.name}: {count}/{len(paths)} example/test files checked ({compiled} compiled)',flush=True)
print(f'{root.name}: SIMULATION SMOOTHER VERIFIED in {time.monotonic()-start:.1f}s',flush=True)
