"""Clean GNU Fortran verification using the actual library umbrella modules.

Run from anywhere: python tools/verify_glm_cov_scaling_gfortran.py [--optimized]
No system BLAS/LAPACK or FPM is required. Reference files are included.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
import argparse
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TESTS = ('glm_cov_scaling','glm_refit_panel','glm_panel_hac','glm_constrained_aggregate','glm_refit_t','glm_wald_terms','glm_wald','glm_t_inference','glm_prediction','glm_score_methods','glm_constrained_influence','glm_constrained_prediction','glm_fully_constrained','glm_refit_inference','glm_discrete_scale','glm_gaussian_ridge_scale','glm_continuous_scale','glm_general_constrained','glm_general_score','glm_general_influence', 'tweedie_weighted_power', 'glm_tweedie_eql', 'glm_tweedie_likelihood', 'glm_tweedie_regularized', 'glm_gaussian_regularized', 'glm_tweedie_links', 'glm_gaussian', 'glm_all_link_margins', 'glm_nb_regularized', 'glm_nb_links', 'glm_nb_weighted', 'glm_binomial_domain_links_regularized', 'glm_binomial_domain_links', 'glm_poisson_links_regularized', 'glm_poisson_links', 'glm_binomial_links_regularized', 'glm_binomial_links', 'glm_regularized', 'glm_robust', 'sandwich_covariance', 'count_sandwich', 'panel_sandwich_covariance', 'glm_weighted', 'glm_constrained', 'glm_score', 'glm_influence', 'discrete', 'treatment_effects', 'zero_inflated', 'glm_power_weighted_regularized', 'glm_power_robust', 'glm_power_weights', 'glm_power_links_regularized', 'glm_links', 'glm_mean_margins', 'glm_power', 'glm_power_regularized', 'tweedie_power',
         'binary_marginal_effects', 'count_mean_marginal_effects', 'glm_negative_binomial', 'glm')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--optimized', action='store_true')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--build-dir', type=Path, help='Keep compiled objects in this directory')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    flags = ['-std=f2018', '-Werror=implicit-interface', '-I.', '-J.']
    flags += (['-O3', '-march=native'] if args.optimized else
              ['-O0', '-fcheck=all,no-array-temps', '-fbacktrace'])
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
    with tempfile.TemporaryDirectory(prefix='sm-glm-enet-') as tmp:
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
        for source in [*(ROOT/'test'/f'test_{name}.f90' for name in TESTS),
                       ROOT/'example'/'glm_cov_scaling_example.f90', ROOT/'example'/'glm_panel_hac_example.f90', ROOT/'example'/'glm_constrained_aggregate_example.f90', ROOT/'example'/'glm_refit_t_example.f90', ROOT/'example'/'glm_wald_terms_example.f90', ROOT/'example'/'glm_wald_example.f90', ROOT/'example'/'glm_t_inference_example.f90', ROOT/'example'/'glm_prediction_example.f90', ROOT/'example'/'glm_score_methods_example.f90', ROOT/'example'/'glm_constrained_influence_example.f90', ROOT/'example'/'glm_constrained_prediction_example.f90', ROOT/'example'/'glm_fully_constrained_example.f90', ROOT/'example'/'glm_refit_inference_example.f90', ROOT/'example'/'glm_discrete_scale_example.f90', ROOT/'example'/'glm_gaussian_ridge_scale_example.f90', ROOT/'example'/'glm_continuous_scale_example.f90', ROOT/'example'/'glm_general_constrained_example.f90', ROOT/'example'/'glm_general_score_example.f90', ROOT/'example'/'glm_general_influence_example.f90', ROOT/'example'/'tweedie_weighted_power_example.f90',
                       ROOT/'example'/'glm_tweedie_regularized_example.f90',
                       ROOT/'example'/'glm_tweedie_eql_example.f90',
                       ROOT/'example'/'glm_gaussian_regularized_example.f90',
                       ROOT/'example'/'glm_tweedie_links_example.f90', ROOT/'example'/'glm_gaussian_example.f90',
                       ROOT/'example'/'glm_all_link_margins_example.f90',
                       ROOT/'example'/'glm_nb_regularized_example.f90',
                       ROOT/'example'/'glm_nb_links_example.f90',
                       ROOT/'example'/'glm_nb_weighted_example.f90',
                       ROOT/'example'/'glm_negative_binomial_example.f90',
                       ROOT/'example'/'glm_binomial_domain_links_regularized_example.f90',
                       ROOT/'example'/'glm_binomial_domain_links_example.f90',
                       ROOT/'example'/'glm_poisson_links_regularized_example.f90',
                       ROOT/'example'/'glm_poisson_links_example.f90',ROOT/'example'/'glm_binomial_links_regularized_example.f90',ROOT/'example'/'glm_binomial_links_example.f90',ROOT/'example'/'glm_regularized_example.f90',ROOT/'example'/'glm_power_weights_example.f90',
                       ROOT/'example'/'glm_weighted_example.f90',
                       ROOT/'example'/'glm_robust_example.f90',
                       ROOT/'example'/'glm_power_weighted_regularized_example.f90']:
            exe=work/source.stem
            extra = ['-ffree-line-length-none'] if source.stem == 'test_discrete' else []
            subprocess.run(['gfortran',*flags,*extra,str(source),str(library),'-o',str(exe)],cwd=work,check=True)
            subprocess.run([str(exe)],cwd=ROOT,check=True)
        print(f'PASS: {len(TESTS)} regression programs and 41 examples', flush=True)


if __name__=='__main__':
    main()
