program glm_constrained_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_fit_constrained, glm_constrained_results
    implicit none
    integer, parameter :: dp=real64, n=12
    real(dp) :: y(n), x(n,2), r(1,3), q(1), t
    type(glm_constrained_results) :: fit
    integer :: i
    y=[1,2,1,3,2,4,3,3,2,5,4,6]
    do i=1,n
        t=real(i-1,dp)/real(n-1,dp)
        x(i,:)=[t,cos(4.0_dp*t)]
    end do
    ! Equal slopes, with a freely estimated intercept.
    r(1,:)=[0.0_dp,1.0_dp,-1.0_dp]
    q=0.0_dp
    fit=glm_fit_constrained(y,x,r,q,'poisson',add_intercept=.true.)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Constrained GLM failed'
    end if
    print *, 'Coefficients:',fit%params
    print *, 'Standard errors:',fit%bse
    if (fit%lr_available) print *, 'LR statistic, df, p:',fit%lr_statistic,fit%lr_df,fit%lr_pvalue
end program
