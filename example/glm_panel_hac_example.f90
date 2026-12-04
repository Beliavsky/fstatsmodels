! SPDX-License-Identifier: MIT
program glm_panel_hac_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_poisson
    implicit none
    integer, parameter :: n=24
    real(dp) :: y(n), x(n,1)
    integer :: firm(n), period(n), i
    type(glm_results) :: panel, dk

    do i=1,n
        firm(i)=(i-1)/6+1
        period(i)=mod(i-1,6)
        x(i,1)=real(mod(i,7),dp)/7.0_dp
        y(i)=real(1+mod(3*i+firm(i),9),dp)
    end do
    panel=glm_poisson(y,x,add_intercept=.true.,cov_type='hac-panel', &
        groups=firm,hac_lags=2,use_t=.true.)
    dk=glm_poisson(y,x,add_intercept=.true.,cov_type='hac-groupsum', &
        time=period,hac_lags=2,hac_correction='cluster',use_t=.true.)
    if(panel%status/=0) error stop 'Panel HAC fit failed'
    if(dk%status/=0) error stop 'Group-sum HAC fit failed'
    print *, 'Coefficients: ',panel%params
    print *, 'Panel HAC standard errors: ',panel%bse
    print *, 'Driscoll-Kraay standard errors: ',dk%bse
    print *, 'Reference degrees of freedom: ',panel%df_resid_inference,dk%df_resid_inference
end program glm_panel_hac_example
