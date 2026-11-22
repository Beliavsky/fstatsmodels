from statsmodels.tsa.ardl import pss_critical_values as v
from pathlib import Path
root=Path(__file__).resolve().parent.parent
# Params based on 0.14.6 tables: k=1:10, cases=1:5, lower/upper, percentiles=90,95,99,99.9
code=['! SPDX-License-Identifier: BSD-3-Clause',
      '! PSS asymptotic critical values and p-value response surfaces from statsmodels 0.14.6.',
      '! statsmodels is Copyright (c) 2009-2026 statsmodels developers.',
      'module statsmodels_pss_tables',
      '    use, intrinsic :: iso_fortran_env, only: real64',
      '    implicit none','    private', '    integer, parameter :: dp = real64',
      '    public :: pss_lookup']
def tensor(name, field, ncoef):
    vals=[]
    for k in range(1,11):
      for case in range(1,6):
       for upper in [False, True]:
        key=(k,case,upper)
        t = getattr(v,field)[key]
        vals.extend([float(x) for x in t])
    # layout (ncoef, 2,5,10)
    code.append(f'    real(dp), parameter :: {name}({ncoef},2,5,10) = reshape([ &')
    for i in range(0,len(vals),3):
        sep=', ' if i + 3 < len(vals) else ''
        code.append('        '+', '.join(f'{x:.16e}_dp' for x in vals[i:i+3])+sep+' &')
    # fix final line
    code[-1]=code[-1].replace(' &', ' ], [ '+str(ncoef)+',2,5,10 ])')
tensor('crit','crit_vals',4)
tensor('large','large_p',4)
tensor('small','small_p',3)
# thresholds (2,5,10)
vals=[float(v.stat_star[k,case,upper]) for k in range(1,11) for case in range(1,6) for upper in [False,True]]
code.append('    real(dp), parameter :: threshold(2,5,10) = reshape([ &')
for i in range(0,len(vals),3):
    code.append('        '+', '.join(f'{x:.16e}_dp' for x in vals[i:i+3])+ (', &' if i+3<len(vals) else ' ], [ 2,5,10 ])'))
code.extend(['contains',
'    subroutine pss_lookup(statistic, k, case, critical_values, p_values, status)',
'        real(dp), intent(in) :: statistic         !! positive PSS F statistic',
'        integer, intent(in) :: k                  !! number of levels in cointegrating relation, 1:10',
'        integer, intent(in) :: case               !! PSS deterministic case, 1:5',
'        real(dp), intent(out) :: critical_values(4,2) !! 90%, 95%, 99%, 99.9%; lower/upper bounds',
'        real(dp), intent(out) :: p_values(2)       !! lower/upper tail p-values',
'        integer, intent(out) :: status             !! 0 if tabulated and finite',
'        real(dp) :: z, logf, h, a(4)',
'        integer :: bound',
'        status = 1',
'        critical_values = 0.0_dp',
'        p_values = 0.0_dp',
'        if (k < 1 .or. k > 10 .or. case < 1 .or. case > 5 .or. statistic <= 0.0_dp) return',
'        critical_values = crit(:,:,case,k)',
'        logf = log(statistic)',
'        do bound = 1, 2',
'            if (statistic > threshold(bound,case,k)) then',
'                a = 0.0_dp',
'                a(1:3) = small(:,bound,case,k)',
'            else',
'                a = large(:,bound,case,k)',
'            end if',
'            z = ((a(4)*logf + a(3))*logf + a(2))*logf + a(1)',
'            p_values(bound) = 0.5_dp*erfc(z/sqrt(2.0_dp))',
'        end do',
'        status = 0',
'    end subroutine pss_lookup',
'end module statsmodels_pss_tables'])
text='\n'.join(code)+'\n'
(root/'src/pss_tables.f90').write_text(text)
print('PSS bytes', len(text), 'lines', len(code))
