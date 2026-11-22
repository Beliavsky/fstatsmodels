#!/usr/bin/env python3
"""Compile and test the statsmodels ROS implementation in an FPM source tree.

Run `python tools/verify_ros_gfortran.py --all` from either package. If a
v0.198.0 object cache is available in the parent directory, pass
`--cache /absolute/path/to/previous-build` to skip unchanged compilation.
Otherwise all modules are compiled afresh, in dependency order.
"""
from __future__ import annotations
import argparse
import re
import shutil
import subprocess
from pathlib import Path

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true',help='Compile every test and example source')
parser.add_argument('--cache',type=Path,default=None,help='Previously verified unchanged .o/.mod directory')
args=parser.parse_args()
root=Path(__file__).resolve().parents[1]
name=root.name
build=root.parent/('ros-build-'+name)
build.mkdir(parents=True,exist_ok=True)
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=all','-fmax-errors=1','-O0']
libs=[] if name.endswith('portable') else ['-llapack','-lblas']
changed={'ros','statsmodels'}
if args.cache is not None:
    cache=args.cache.resolve(strict=True)
    for old in cache.iterdir():
        if old.suffix not in ('.o','.mod'): continue
        dest=build/old.name
        if dest.exists(): continue
        if old.suffix=='.o': dest.symlink_to(old)
        else: shutil.copy2(old,dest)

module_re=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
use_re=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for p in sorted((root/'src').rglob('*.f90')):
    for match in module_re.findall(p.read_text(errors='replace')):
        if match.lower() in providers: raise RuntimeError(f'Duplicate module: {match}')
        providers[match.lower()]=p

order=[];done=set();active=set();deps={}
def visit(p):
    if p in done: return
    if p in active: raise RuntimeError(f'Dependency cycle: {p}')
    active.add(p);deps[p]=set()
    for mod in use_re.findall(p.read_text(errors='replace')):
        dep=providers.get(mod.lower())
        if dep and dep!=p:
            visit(dep);deps[p].add(dep)
    active.remove(p);done.add(p);order.append(p)
for p in sorted(set(providers.values())):visit(p)

def compile_source(p,obj):
    if obj.is_symlink(): obj.unlink()
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),'-c',str(p),'-o',str(obj)],
        cwd=build,check=True)

rebuilt=set();objects=[]
for i,p in enumerate(order,1):
    obj=build/(p.stem+'.o')
    need=(not obj.exists() or p.stem in changed or any(d in rebuilt for d in deps[p])
          or (args.cache is None and obj.stat().st_mtime < p.stat().st_mtime))
    if need:
        compile_source(p,obj);rebuilt.add(p)
    objects.append(str(obj))
print(f'{name}: {len(order)} library files verified, {len(rebuilt)} recompiled',flush=True)

suites=[
    ('test_ros','test'),('ros_example','example'),
    ('test_innovations_estimator','test'),('test_innovations_mle','test'),
    ('test_hannan_rissanen','test'),('test_mice','test'),
    ('test_bayes_mi','test'),('test_regression','test'),
    ('test_discretized_count','test'),('test_descriptivestats','test'),
    ('rates_example','example')]
for stem,kind in suites:
    source=root/kind/(stem+'.f90')
    if not source.exists():continue
    exe=build/(stem+'.exe')
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),str(source),
                    *objects,*libs,'-o',str(exe)],cwd=build,check=True)
    extra=[]
    if stem=='test_ros':extra=[str(root/'test/fixtures/ros_reference.dat')]
    subprocess.run([str(exe),*extra],cwd=root,check=True)
    print('PASS',stem,flush=True)

if args.all:
    sources=sorted((root/'test').rglob('*.f90'))+sorted((root/'example').rglob('*.f90'))
    built=0
    for i,source in enumerate(sources,1):
        obj=build/('check_'+source.parent.name+'_'+source.stem+'.o')
        if not obj.exists() or source.stem in ('test_ros','ros_example') or args.cache is None and obj.stat().st_mtime<source.stat().st_mtime:
            compile_source(source,obj);built+=1
        if i%100==0 or i==len(sources):
            print(f'{name}: compiled/checked {i}/{len(sources)} test/example files ({built} newly compiled)',flush=True)
print(name,'v0.199.0 ROS verification PASSED',flush=True)
