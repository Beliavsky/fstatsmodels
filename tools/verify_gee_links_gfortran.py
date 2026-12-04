"""Clean GNU Fortran verification using the actual library umbrella modules.

Run from anywhere: python tools/verify_gee_links_gfortran.py [--optimized] [--regressions]
No system BLAS/LAPACK or FPM is required. The new reference file is included.
Use --regressions after extracting the optional historical GEE fixture bundle.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import argparse
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TESTS = ('gee_links', 'gee_ar1_nogrid', 'gee_unstructured_extended', 'gee_stationary_extended', 'gee_nested_extended', 'gee_ar1_extended', 'gee_nb_tweedie', 'gee_positive', 'gee', 'gee_weighted', 'gee_bias_reduced', 'gee_qic', 'gee_nested', 'gee_unstructured', 'gee_stationary', 'gee_structured_weights', 'gee_ar1', 'gee_constrained', 'gee_score', 'glm', 'glm_cov_scaling')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--optimized', action='store_true')
    parser.add_argument('--regressions', action='store_true', help='Run historical GEE tests (requires optional fixtures)')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--build-dir', type=Path, help='Keep compiled objects in this directory')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    flags = ['-std=f2018', '-Werror=implicit-interface', '-I.', '-J.']
    flags += (['-O3', '-march=native'] if args.optimized else
              ['-O0', '-fcheck=all,no-array-temps', '-fbacktrace'])
    tests = TESTS if args.regressions else ('gee_links', 'gee_ar1_nogrid', 'gee_unstructured_extended', 'gee_stationary_extended', 'gee_nested_extended', 'gee_ar1_extended', 'gee_nb_tweedie', 'gee_positive', 'glm', 'glm_cov_scaling')
    files = sorted((ROOT/'src').rglob('*.f90'))
    providers, uses = {}, {}
    for path in files:
        code = '\n'.join(line.split('!')[0] for line in path.read_text(encoding='utf-8').splitlines())
        for mod in re.findall(r'^\s*module[ \t]+(\w+)[ \t]*$',code,re.M|re.I):
            if mod.lower() not in ('procedure','subroutine','function'):
                providers[mod.lower()] = path
        uses[path] = {m.lower() for m in re.findall(
            r'^\s*use(?:[ \t]*,[ \t]*non_intrinsic[ \t]*::[ \t]*|[ \t]+(?:::)?[ \t]*|[ \t]*::[ \t]*)([a-z]\w*)',
            code, re.M|re.I)}
    deps = {f:{providers[u] for u in uses[f] if u in providers and providers[u]!=f} for f in files}
    # File stems are unique in the current source tree.
    if len({f.stem for f in files}) != len(files):
        raise RuntimeError('Object file name collision')
    with tempfile.TemporaryDirectory(prefix='sm-gee-links-') as tmp:
        work = Path(tmp) if args.build_dir is None else args.build_dir.resolve()
        work.mkdir(parents=True, exist_ok=True)
        def compile_one(f):
            subprocess.run(['gfortran',*flags,'-c',str(f),'-o',f.stem+'.o'],cwd=work,check=True)
        remaining, done, active = set(files), set(), {}
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            while remaining or active:
                ready = sorted((f for f in remaining if deps[f]<=done),
                               key=lambda f:(-sum(f in d for d in deps.values()),-f.stat().st_size))
                for f in ready[:args.jobs-len(active)]:
                    remaining.remove(f)
                    active[pool.submit(compile_one,f)] = f
                if not active:
                    raise RuntimeError('Unresolved module dependencies')
                finished,_ = wait(active, return_when=FIRST_COMPLETED)
                for task in finished:
                    task.result()
                    done.add(active.pop(task))
        print(f'Compiled {len(done)} library source units', flush=True)
        objects=[str(work/(f.stem+'.o')) for f in files]
        # Archive the checked objects to avoid linking unused modules into
        # each test executable. No external numerical libraries are required.
        library=work/'libfsm_checked.a'
        if library.exists():
            library.unlink()
        subprocess.run(['ar','rcs',str(library),*objects],cwd=work,check=True)
        for source in [*(ROOT/'test'/f'test_{name}.f90' for name in tests),
                       ROOT/'example'/'gee_links_example.f90', ROOT/'example'/'gee_ar1_nogrid_example.f90', ROOT/'example'/'gee_unstructured_extended_example.f90', ROOT/'example'/'gee_stationary_extended_example.f90', ROOT/'example'/'gee_nested_extended_example.f90', ROOT/'example'/'gee_ar1_extended_example.f90', ROOT/'example'/'gee_nb_tweedie_example.f90',
                       ROOT/'example'/'gee_positive_example.f90', ROOT/'example'/'gee_correlated.f90']:
            exe=work/source.stem
            extra = ['-ffree-line-length-none'] if source.stem == 'test_discrete' else []
            subprocess.run(['gfortran',*flags,*extra,str(source),str(library),'-o',str(exe)],cwd=work,check=True)
            subprocess.run([str(exe)],cwd=ROOT,check=True)
        print(f'PASS: {len(tests)} regression programs and 9 examples', flush=True)


if __name__=='__main__':
    main()
