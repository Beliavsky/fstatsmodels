#!/usr/bin/env python3
"""Verify moving statistics with gfortran, with optional complete source compilation."""
from __future__ import annotations
import argparse,re,subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser()
p.add_argument('--all',action='store_true')
p.add_argument('--regressions',action='store_true',help='Run selected earlier runtime suites')
p.add_argument('--jobs',type=int,default=1,help='Parallel jobs for independent test/example compilation')
p.add_argument('--build',type=Path,default=ROOT.parent/'build_307')
args=p.parse_args(); BUILD=args.build.resolve(); BUILD.mkdir(parents=True,exist_ok=True)
FLAGS=['-std=f2018','-ffree-line-length-none','-Werror=implicit-interface','-fcheck=all','-fbacktrace','-O0']
MODULE=re.compile(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',re.I|re.M)
USE=re.compile(r'^\s*use\s*(?:,\s*(?:non_)?intrinsic\s*::\s*|::\s*)?(\w+)',re.I|re.M)
providers={}
for src in sorted((ROOT/'src').rglob('*.f90')):
    for mod in MODULE.findall(src.read_text(errors='replace')):
        key=mod.lower()
        if key in providers:raise RuntimeError('Duplicate Fortran module '+mod)
        providers[key]=src
order=[];visited=set();active=set()
def visit(src):
    if src in visited:return
    if src in active:raise RuntimeError('Circular module dependency '+str(src))
    active.add(src)
    for mod in USE.findall(src.read_text(errors='replace')):
        if mod.lower() in providers:visit(providers[mod.lower()])
    active.remove(src);visited.add(src);order.append(src)
visit(providers['statsmodels'])
if args.all:
    for src in sorted(set(providers.values())):visit(src)
def source_dependencies(src):
    return {providers[mod.lower()] for mod in USE.findall(src.read_text(errors='replace'))
            if mod.lower() in providers and providers[mod.lower()] != src}

def needs_rebuild(src,obj):
    if not obj.exists():
        return True
    stamp=obj.stat().st_mtime_ns
    if stamp<src.stat().st_mtime_ns:
        return True
    for dep in source_dependencies(src):
        depobj=BUILD/(dep.stem+'.o')
        if not depobj.exists() or depobj.stat().st_mtime_ns>stamp:
            return True
    return False

objs=[]
for i,src in enumerate(order,1):
    obj=BUILD/(src.stem+'.o')
    if needs_rebuild(src,obj):
        print(f'Library {i}/{len(order)}: {src.relative_to(ROOT)}',flush=True)
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
    objs.append(str(obj))
for src,fixtures in [
    (ROOT/'test'/'test_movstat.f90',
     [ROOT/'test'/'fixtures'/'movstat_reference.dat']),
    (ROOT/'example'/'movstat_example.f90', [])
]:
    exe=BUILD/(src.stem+'.exe')
    subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                    str(src),*objs,'-o',str(exe)],cwd=BUILD,check=True)
    subprocess.run([str(exe),*[str(item) for item in fixtures]],cwd=ROOT,check=True)

# Invalid arguments must terminate with a clear Fortran error stop.
for invalid in ('window','lag','ddof','rank','name','power','nonfinite','overflow'):
    r=subprocess.run([str(BUILD/'test_movstat.exe'),'--invalid',invalid],cwd=ROOT,
                     capture_output=True,text=True)
    if r.returncode==0 or 'ERROR STOP mov' not in r.stderr:
        raise RuntimeError('Invalid-input test failed: '+invalid+' '+r.stderr)
print('PASS: 8 invalid-input rejection checks',flush=True)

if args.all:
    allsrc=[*sorted((ROOT/'test').glob('*.f90')),*sorted((ROOT/'example').glob('*.f90'))]
    todo=[]
    for src in allsrc:
        obj=BUILD/('check_'+src.stem+'.o')
        if needs_rebuild(src,obj):
            todo.append((src,obj))
    def compile_test(pair):
        src,obj=pair
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),'-c',str(src),'-o',str(obj)],cwd=BUILD,check=True)
    if args.jobs == 1:
        for i,pair in enumerate(todo,1):
            compile_test(pair)
            if i%50==0:print(f'Checked {i}/{len(todo)} pending test/example sources',flush=True)
    else:
        with ThreadPoolExecutor(max_workers=args.jobs) as executor:
            jobs=[executor.submit(compile_test,pair) for pair in todo]
            for i,job in enumerate(as_completed(jobs),1):
                job.result()
                if i%50==0:print(f'Checked {i}/{len(todo)} pending test/example sources',flush=True)
    print(f'PASS: {len(order)} library units and {len(allsrc)} test/example sources compile',flush=True)

if args.regressions:
    names=['tsa','tsatools','rolling','rolling_incremental','filters','filtertools','hamilton_filter']
    for name in names:
        src=ROOT/'test'/('test_'+name+'.f90')
        exe=BUILD/(src.stem+'.exe')
        subprocess.run(['gfortran',*FLAGS,'-I'+str(BUILD),'-J'+str(BUILD),
                        str(src),*objs,'-o',str(exe)],cwd=BUILD,check=True)
        subprocess.run([str(exe)],cwd=ROOT,check=True)
    print(f'PASS: {len(names)} earlier runtime regression suites',flush=True)
