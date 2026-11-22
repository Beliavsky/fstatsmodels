#!/usr/bin/env python3
"""Verify extended numeric descriptive statistics against statsmodels and retained tests.

Run from either package root:
    python tools/verify_descriptivestats_gfortran.py --all
    python tools/verify_descriptivestats_gfortran.py --all --reuse PATH_TO_V0_186_OBJECT_CACHE

The reuse object cache must have been built with the same compiler/flags.
Without --reuse, all library source modules and example/test sources are built
from scratch in dependency order. The BLAS variant needs -llapack -lblas.
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

root = Path(__file__).resolve().parents[1]
variant = root.name
args = sys.argv[1:]
all_sources = '--all' in args
reuse = None
if '--reuse' in args:
    i = args.index('--reuse')
    if len(args) <= i+1:
        raise SystemExit('--reuse expects an existing object cache directory')
    reuse = Path(args[i+1]).resolve()
    if not reuse.is_dir():
        raise SystemExit(f'Object cache not found: {reuse}')
build = root.parent/('descriptivestats-build-' + variant)
build.mkdir(exist_ok=True)
flags = ['-std=f2018', '-ffree-line-length-none', '-Werror=implicit-interface',
         '-fcheck=bounds', '-O0']
libs = [] if variant.endswith('portable') else ['-llapack', '-lblas']
start = time.monotonic()

if reuse:
    for original in reuse.iterdir():
        dest = build / original.name
        if dest.exists() or dest.is_symlink() or original.suffix not in ('.o', '.mod'):
            continue
        if original.suffix == '.mod':
            shutil.copy2(original,dest)
        else:
            dest.symlink_to(original)


def compile_source(source: Path, output: Path):
    if output.is_symlink():
        output.unlink()
    subprocess.run(['gfortran', *flags, '-I'+str(build), '-J'+str(build),
                    '-c', str(source), '-o', str(output)],
                   check=True, cwd=build)


module_re = re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',
                       re.I|re.M)
use_re = re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',
                    re.I|re.M)
provided = {}
for path in sorted((root/'src').rglob('*.f90')):
    for name in module_re.findall(path.read_text(errors='replace')):
        if name.lower() in provided:
            raise RuntimeError('Duplicate Fortran module: '+name)
        provided[name.lower()] = path
visited, visiting, order, deps = set(), set(), [], {}


def visit(path):
    if path in visited:
        return
    if path in visiting:
        raise RuntimeError('Module dependency cycle at '+str(path))
    visiting.add(path)
    dep_paths = set()
    for name in use_re.findall(path.read_text(errors='replace')):
        dep = provided.get(name.lower())
        if dep is not None and dep != path:
            visit(dep)
            dep_paths.add(dep)
    visiting.remove(path)
    visited.add(path)
    deps[path] = dep_paths
    order.append(path)


for path in sorted(set(provided.values())):
    visit(path)
changed = {'statsmodels', 'descriptivestats'}
rebuilt = set()
objects = []
for path in order:
    obj = build/(path.stem+'.o')
    stale = (not obj.exists() or
             (not reuse and obj.stat().st_mtime<path.stat().st_mtime) or
             any(dep in rebuilt for dep in deps[path]))
    if reuse and path.stem in changed:
        stale = True
    if stale:
        compile_source(path,obj)
        rebuilt.add(path)
    objects.append(str(obj))
print(f'{variant}: {len(order)} library files compiled/reused, '
      f'{len(rebuilt)} compiled', flush=True)


def run(name: str, folder: str):
    src = root/folder/(name+'.f90')
    if not src.exists():
        raise RuntimeError('Missing test/example: '+str(src))
    exe = build/(name+'.exe')
    subprocess.run(['gfortran', *flags, '-I'+str(build), '-J'+str(build),
                    str(src), *objects, *libs, '-o', str(exe)],
                   check=True,cwd=build)
    subprocess.run([str(exe)],check=True,cwd=root)
    print(f'{variant}: PASSED {name}',flush=True)


for name, folder in [
    ('test_descriptivestats','test'),
    ('descriptivestats_example','example'),
    ('test_discretized_mle','test'),
    ('discretized_mle_example','example'),
    ('test_discretized_count','test'),
    ('discretized_count_example','example'),
    ('test_discrete_distributions','test'),
    ('test_edgeworth','test'),
    ('test_bernstein','test'),
    ('test_empirical_distribution','test'),
    ('test_moment_helpers','test'),
    ('test_power_planning','test'),
    ('test_regression','test'),
    ('test_gof_discrete','test'),
    ('rates_example','example'),
]:
    run(name,folder)

if all_sources:
    paths = sorted((root/'test').rglob('*.f90')) + sorted((root/'example').rglob('*.f90'))
    compiled = 0
    for i,path in enumerate(paths,1):
        obj = build/('check_'+path.parent.name+'_'+path.stem+'.o')
        stale = not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime)
        if reuse and path.stem in {'test_descriptivestats','descriptivestats_example'}:
            stale = True
        if stale:
            compile_source(path,obj)
            compiled+=1
        if i%80==0 or i==len(paths):
            print(f'{variant}: {i}/{len(paths)} example/test sources checked; '
                  f'{compiled} compiled',flush=True)
print(f'{variant}: DESCRIPTIVE STATISTICS VERIFIED in {time.monotonic()-start:.1f}s',flush=True)
