! SPDX-License-Identifier: MIT
program glm_refit_inference_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson_fit_regularized, glm_regularized_results
    implicit none
    integer, parameter :: n=36
    real(dp) :: x(n,2),y(n),freq(n),precision(n)
    integer :: i,groups(n)
    type(glm_regularized_results) :: fit
    do i=1,n
        x(i,1)=real(i-1,dp)/real(n-1,dp)
        x(i,2)=real(mod(i,5),dp)-2.0_dp
        y(i)=real(2+int(4*x(i,1))+mod(i,3),dp)
        freq(i)=1.0_dp+0.5_dp*real(mod(i,2),dp)
        precision(i)=0.8_dp+0.1_dp*real(mod(i,5),dp)
        groups(i)=(i-1)/6
    end do
    fit=glm_poisson_fit_regularized(y,x,add_intercept=.true., &
        alpha_vector=[0.0_dp,0.02_dp,10.0_dp],l1_wt=0.8_dp, &
        freq_weights=freq,var_weights=precision,refit=.true., &
        refit_scale_type='dev',cov_type='cluster',groups=groups)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Selected-model fit failed'
    end if
    print '(a,*(i4))','Selected columns: ',fit%regularization%selected
    print '(a,*(f12.6))','Refitted coefficients: ',fit%params
    print '(a,f12.6)','Refit dispersion: ',fit%scale
    print '(a,*(f12.6))','Clustered standard errors: ',fit%bse
    print '(a,f12.6)','Effective residual df: ',fit%df_resid
end program glm_refit_inference_example
