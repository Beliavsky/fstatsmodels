#!/usr/bin/env python3
"""Build and verify standalone discrete count distributions (GNU Fortran).

Run from either package directory:
    python tools/verify_discrete_distribution_gfortran.py --all

Optional --reuse /path/to/previous/verified/build may speed up unchanged sources.
Without --reuse, every library source is compiled by dependency order.
"""
from __future__ import annotations
import os
import re
import subprocess
import sys
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
variant=root.name
args=sys.argv[1:]
all_sources='--all' in args
reuse=None
if '--reuse' in args:
    idx=args.index('--reuse')
    if idx+1>=len(args): raise SystemExit('--reuse requires a build path')
    reuse=Path(args[idx+1]).resolve()
build=root.parent/('discrete-build-'+variant)
build.mkdir(exist_ok=True,parents=True)
flags=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface',
       '-fcheck=bounds','-O0']
libs=[] if variant.endswith('portable') else ['-llapack','-lblas']
start=time.monotonic()

if reuse is not None:
    if not reuse.is_dir(): raise SystemExit('Reuse directory does not exist: '+str(reuse))
    for original in reuse.iterdir():
        if original.suffix not in ('.o','.mod'): continue
        target=build/original.name
        if not target.exists() and not target.is_symlink():target.symlink_to(original)

def compile(path,output):
    if output.is_symlink(): output.unlink()
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    '-c',str(path),'-o',str(output)],check=True,cwd=build)

# Resolve modules, then build in dependency order for clean, stand-alone use.
module_re=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
use_re=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
provided={}
for path in sorted((root/'src').rglob('*.f90')):
    for name in module_re.findall(path.read_text(errors='replace')):
        if name.lower() in provided: raise RuntimeError('Duplicate module: '+name)
        provided[name.lower()]=path
visited=set();visiting=set();order=[];deps={}
def visit(path):
    if path in visited:return
    if path in visiting:raise RuntimeError('Module dependency cycle: '+str(path))
    visiting.add(path)
    dep_paths=set()
    for name in use_re.findall(path.read_text(errors='replace')):
        dep=provided.get(name.lower())
        if dep is not None and dep!=path:
            visit(dep);dep_paths.add(dep)
    deps[path]=dep_paths
    visiting.remove(path);visited.add(path);order.append(path)
for path in sorted(set(provided.values())):visit(path)

changed={'discrete_distributions','power_planning','statsmodels'}
rebuilt=set()
objects=[]
for path in order:
    obj=build/(path.stem+'.o')
    stale=(not obj.exists() or obj.stat().st_mtime<path.stat().st_mtime or
           any(dep in rebuilt for dep in deps[path]))
    # When reusing objects from v0.181.0, force modified v0.182.0/v0.183.0 sources.
    if reuse is not None and path.stem in changed:stale=True
    if stale:
        compile(path,obj)
        rebuilt.add(path)
    objects.append(str(obj))
print(variant,f'{len(order)} library modules compiled/reused, {len(rebuilt)} rebuilt',flush=True)

def run(name,folder):
    exe=build/(name+'.exe')
    src=root/folder/(name+'.f90')
    subprocess.run(['gfortran',*flags,'-I'+str(build),'-J'+str(build),
                    str(src),*objects,*libs,'-o',str(exe)],check=True,cwd=build)
    subprocess.run([str(exe)],check=True,cwd=root)
    print(variant,'PASSED',name,flush=True)

for name,folder in [
    ('test_discrete_distributions','test'),('discrete_distributions_example','example'),
    ('test_rate_equivalence','test'),('rate_equivalence_example','example'),
    ('test_power_planning','test'),('test_kernel_regression','test'),
    ('test_regression','test'),('test_anova_lm','test'),
    ('test_diagnostics','test'),('test_gof_discrete','test'),
    ('test_oaxaca','test'),('test_proportion','test'),('rates_example','example'),
]:run(name,folder)

if all_sources:
    paths=sorted((root/'test').rglob('*.f90'))+sorted((root/'example').rglob('*.f90'))
    changed_tests={'test_discrete_distributions','discrete_distributions_example',
                   'test_rate_equivalence','rate_equivalence_example'}
    rebuild_count=0
    for i,path in enumerate(paths,1):
        obj=build/('check_'+path.parent.name+'_'+path.stem+'.o')
        stale=not obj.exists() or obj.stat().st_mtime<path.stat().st_mtime
        if reuse is not None and path.stem in changed_tests: stale=True
        if stale:
            compile(path,obj);rebuild_count+=1
        if i%80==0 or i==len(paths):
            print(variant,f'{i}/{len(paths)} example/test sources checked, {rebuild_count} rebuilt',flush=True)
print(variant,'DISTRIBUTIONS VERIFIED',f'{time.monotonic()-start:.1f}s',flush=True)
