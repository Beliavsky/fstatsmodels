"""Generate attributed fixed numerical critical-value tables from statsmodels 0.14.6.

BSD-3-Clause tables originally computed from Monte Carlo reference distributions.
This generator is a release-maintainer tool, not a runtime dependency.
"""
from pathlib import Path
import numpy as np
from statsmodels.stats._lilliefors_critical_values import (
    PERCENTILES, normal_crit_vals, exp_crit_vals,
    normal_asymp_crit_vals, exp_asymp_crit_vals,
)

base = Path(__file__).resolve().parents[1] / "src"


def arr1(name, values, typ="real"):
    if typ == "real":
        vals = [f"{float(v):.17g}_dp" if '.' in f"{float(v):.17g}" or 'e' in f"{float(v):.17g}" else f"{int(v)}.0_dp" for v in values]
    else:
        vals = [str(int(v)) for v in values]
    nm = "dp" if typ == "real" else "integer"
    out = f"    {('real('+nm+')' if typ=='real' else nm)}, parameter :: {name}({len(vals)}) = [ &\n"
    for i in range(0,len(vals),4):
        out += "        " + ", ".join(vals[i:i+4]) + (", &\n" if i+4<len(vals) else " ]\n")
    return out


def mat(name, data):
    vals = [v for row in data for v in row]
    out = f"    real(dp), parameter :: {name}(n_alpha,{len(data)}) = reshape([ &\n"
    for i in range(0,len(vals),4):
        ns=[]
        for v in vals[i:i+4]:
            x=f"{float(v):.17g}"
            if not '.' in x and 'e' not in x: x+='.0'
            ns.append(x+'_dp')
        out += "        " + ", ".join(ns) + (", &\n" if i+4<len(vals) else " ], &\n")
    out += f"        [n_alpha,{len(data)}])\n"
    return out

norm_n=sorted(normal_crit_vals)
exp_n=sorted(exp_crit_vals)
text = """! SPDX-License-Identifier: BSD-3-Clause
! Tables transcribed from statsmodels 0.14.6
! statsmodels/stats/_lilliefors_critical_values.py (BSD-3-Clause).
! Keep licenses/statsmodels-BSD-3-Clause.txt with redistributed copies.
! Tables are based on 10,000,000-simulation critical values. Each column
! of critical_* below is a sample size; each row is a percentile (ascending).
module statsmodels_gof_tables
    use, intrinsic :: iso_fortran_env, only : real64
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: n_alpha = 14
    public :: lilliefors_table_pvalue

"""
text += arr1('percentile', PERCENTILES)
text += arr1('normal_sizes', norm_n, typ='integer')
text += arr1('exp_sizes', exp_n, typ='integer')
text += mat('critical_norm', [normal_crit_vals[n] for n in norm_n])
text += mat('critical_exp', [exp_crit_vals[n] for n in exp_n])
text += arr1('asympt_b_norm', [normal_asymp_crit_vals[p][0] for p in PERCENTILES])
text += arr1('asympt_b_exp', [exp_asymp_crit_vals[p][0] for p in PERCENTILES])
for key,values in [('normal_c1',normal_asymp_crit_vals),('normal_c2',normal_asymp_crit_vals),('exp_c1',exp_asymp_crit_vals),('exp_c2',exp_asymp_crit_vals)]:
    text += f"    real(dp), parameter :: {key} = {float(values[PERCENTILES[0]][1 if 'c1' in key else 2]):.17g}_dp\n"
text += """
contains

    pure function lilliefors_table_pvalue(statistic, nobs, exponential) result(pvalue)
        !! Simulation-calibrated Lilliefors right-tail probability.
        real(dp), intent(in) :: statistic             !! KS D statistic
        integer, intent(in) :: nobs                   !! sample size, >= 4 norm or >= 3 exp
        logical, intent(in) :: exponential           !! use exponential rather than normal table
        real(dp) :: pvalue                           !! p, bounded 0.001..0.99
        real(dp) :: critical(n_alpha)
        real(dp) :: weight, ln_n, c1, c2
        integer :: j, lo, hi, max_n

        if (exponential) then
            max_n=exp_sizes(size(exp_sizes))
        else
            max_n=normal_sizes(size(normal_sizes))
        end if
        if (nobs > max_n) then
            ln_n=log(real(nobs,dp))
            if (exponential) then
                c1=exp_c1
                c2=exp_c2
                critical=exp(asympt_b_exp+c1*ln_n+c2*ln_n**2)
            else
                c1=normal_c1
                c2=normal_c2
                critical=exp(asympt_b_norm+c1*ln_n+c2*ln_n**2)
            end if
        else
            if (exponential) then
                lo=1
                do j=2,size(exp_sizes)
                    if (nobs <= exp_sizes(j)) exit
                    lo=j
                end do
                hi=min(lo+1,size(exp_sizes))
                if (nobs==exp_sizes(lo)) hi=lo
                if (lo==hi) then
                    critical=critical_exp(:,lo)
                else
                    weight=real(nobs-exp_sizes(lo),dp)/real(exp_sizes(hi)-exp_sizes(lo),dp)
                    critical=(1.0_dp-weight)*critical_exp(:,lo)+weight*critical_exp(:,hi)
                end if
            else
                lo=1
                do j=2,size(normal_sizes)
                    if (nobs <= normal_sizes(j)) exit
                    lo=j
                end do
                hi=min(lo+1,size(normal_sizes))
                if (nobs==normal_sizes(lo)) hi=lo
                if (lo==hi) then
                    critical=critical_norm(:,lo)
                else
                    weight=real(nobs-normal_sizes(lo),dp)/real(normal_sizes(hi)-normal_sizes(lo),dp)
                    critical=(1.0_dp-weight)*critical_norm(:,lo)+weight*critical_norm(:,hi)
                end if
            end if
        end if

        ! Critical statistics increase with percentile; right-tail p decreases.
        if (statistic < critical(1)) then
            pvalue=1.0_dp-percentile(1)/100.0_dp
            return
        else if (statistic > critical(n_alpha)) then
            pvalue=1.0_dp-percentile(n_alpha)/100.0_dp
            return
        end if
        do j=1,n_alpha-1
            if (statistic <= critical(j+1)) then
                weight=(statistic-critical(j))/(critical(j+1)-critical(j))
                pvalue=1.0_dp-(percentile(j)+weight*(percentile(j+1)-percentile(j)))/100.0_dp
                return
            end if
        end do
        pvalue=1.0_dp-percentile(n_alpha)/100.0_dp
    end function lilliefors_table_pvalue
end module statsmodels_gof_tables
"""
path = base / 'gof_tables.f90'
path.write_text(text)
print('wrote',path,'lines',len(text.splitlines()),'bytes',len(text))
