#!/usr/bin/env python3
"""Verify time-varying and smoother-based news against statsmodels 0.14.6.

Usage from a package root:
  python tools/verify_news_timevarying_gfortran.py
  python tools/verify_news_timevarying_gfortran.py --all
  python tools/verify_news_timevarying_gfortran.py --all --reuse /path/to/previous-build-objects

Without --reuse the source modules are compiled from scratch in dependency order.
BLAS/LAPACK is used by the standard variant; new news code itself is portable.
"""
from __future__ import annotations
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

root = Path(__file__).resolve().parents[1]
args = sys.argv[1:]
all_sources = '--all' in args
reuse = None
if '--reuse' in args:
    idx = args.index('--reuse')
    if len(args) <= idx + 1:
        raise SystemExit('--reuse requires a compiled-object directory')
    reuse = Path(args[idx + 1]).resolve()
    if not reuse.is_dir():
        raise SystemExit(f'No such object directory: {reuse}')
name = root.name
build = root.parent / ('news-timevarying-build-' + name)
build.mkdir(parents=True, exist_ok=True)
flags = ['-std=f2018', '-ffree-line-length-none', '-Werror=implicit-interface', '-O0', '-fcheck=all']
libs = [] if name.endswith('portable') else ['-llapack', '-lblas']
start = time.monotonic()

if reuse:
    for source in reuse.iterdir():
        if source.suffix not in ('.mod', '.o'):
            continue
        dest = build/source.name
        if dest.exists() or dest.is_symlink():
            continue
        if source.suffix == '.o':
            dest.symlink_to(source)
        else:
            shutil.copy2(source, dest)

def compile_source(path: Path, obj: Path):
    if obj.is_symlink():
        obj.unlink()
    subprocess.run(['gfortran', *flags, '-I'+str(build), '-J'+str(build),
                    '-c', str(path), '-o', str(obj)], check=True, cwd=build)

module_re = re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)', re.I | re.M)
use_re = re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)', re.I | re.M)
provided = {}
for path in sorted((root/'src').rglob('*.f90')):
    for module in module_re.findall(path.read_text(errors='replace')):
        if module.lower() in provided:
            raise RuntimeError('Duplicate Fortran module: '+module)
        provided[module.lower()] = path
visiting, visited, order, deps = set(), set(), [], {}

def visit(path: Path):
    if path in visited:
        return
    if path in visiting:
        raise RuntimeError('Cyclic module dependency at '+str(path))
    visiting.add(path)
    direct = set()
    for mod in use_re.findall(path.read_text(errors='replace')):
        dep = provided.get(mod.lower())
        if dep is not None and dep != path:
            visit(dep)
            direct.add(dep)
    visiting.remove(path)
    visited.add(path)
    deps[path] = direct
    order.append(path)

for path in sorted(set(provided.values())):
    visit(path)
changed = {'news', 'news_timevarying', 'statsmodels'}
rebuilt = set()
objects = []
for path in order:
    obj = build/(path.stem+'.o')
    stale = (not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime)
             or any(dep in rebuilt for dep in deps[path]))
    if reuse and path.stem in changed:
        stale = True
    if stale:
        compile_source(path, obj)
        rebuilt.add(path)
    objects.append(str(obj))
print(f'{name}: compiled/reused {len(order)} library files ({len(rebuilt)} compiled)', flush=True)

def verify_executable(exename: str, folder: str, fixture: str | None = None):
    src = root/folder/(exename+'.f90')
    exe = build/(exename+'.exe')
    if not src.exists():
        raise RuntimeError('Source missing: '+str(src))
    subprocess.run(['gfortran', *flags, '-I'+str(build), '-J'+str(build),
                    str(src), *objects, *libs, '-o', str(exe)], check=True, cwd=build)
    arguments = [str(exe)]
    if fixture:
        arguments.append(str(root/fixture))
    subprocess.run(arguments, check=True, cwd=root)
    print(f'{name}: PASS {exename}', flush=True)

verify_executable('test_news_timevarying', 'test', 'test/data/news_timevarying_reference_0194.txt')
verify_executable('news_timevarying_example', 'example')
verify_executable('test_news', 'test', 'test/data/news_reference_0193.txt')
verify_executable('test_news', 'test', 'test/data/news_correlated_reference_0193.txt')
verify_executable('news_example','example')
for exename, folder in [
    ('test_tsa','test'),
    ('test_regression','test'),
    ('test_sarimax_state','test'),
    ('test_dynamic_factor_mq','test'),
    ('test_varmax','test'),
    ('test_deterministic','test'),
    ('test_factor_rotation','test'),
    ('rates_example','example')
]:
    fixture = ('test/data/factor_rotation_reference_0191.txt'
               if exename == 'test_factor_rotation' else
               'test/data/deterministic_reference_0192.txt'
               if exename == 'test_deterministic' else None)
    verify_executable(exename,folder,fixture)

if all_sources:
    paths = sorted((root/'test').rglob('*.f90')) + sorted((root/'example').rglob('*.f90'))
    compiled = 0
    for i, path in enumerate(paths,1):
        obj = build/('check_'+path.parent.name+'_'+path.stem+'.o')
        stale = not obj.exists() or (not reuse and obj.stat().st_mtime<path.stat().st_mtime)
        if reuse and path.stem in {'test_news_timevarying', 'news_timevarying_example'}:
            stale = True
        if stale:
            compile_source(path,obj)
            compiled += 1
        if i%100==0 or i==len(paths):
            print(f'{name}: {i}/{len(paths)} example and test sources checked ({compiled} compiled)',flush=True)
print(f'{name}: TIME-VARYING NEWS VERIFIED in {time.monotonic()-start:.1f}s', flush=True)
