! Regression, cointegration-vector Wald inference and residual diagnostics.
program vecm_residual_inference
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_wald_results, &
        vecm_residual_test_results
    implicit none
    integer, parameter :: dp=real64, n=180
    real(dp) :: y(n,2), u, v, z, t, r_beta(1,1), q_beta(1), r_coint(1,2)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_wald_results) :: wald
    type(vecm_residual_test_results) :: portmanteau, normality

    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        u=.32_dp*sin(.71_dp*t)+.22_dp*cos(.19_dp*t*t)
        v=.31_dp*cos(.59_dp*t*t)+.14_dp*sin(.23_dp*t)
        if (i>1) y(i,1)=y(i-1,1)
        y(i,1)=y(i,1)+.025_dp+u
        z=.55_dp*z+v
        y(i,2)=.75_dp*y(i,1)+z
    end do

    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='ci')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'VECM fitting failed'
    end if

    ! beta(1,1) is normalized to one; beta(2,1) is freely estimated.
    r_beta(1,1)=1.0_dp
    q_beta(1)=-0.75_dp
    wald=fit%wald_beta(r_beta,q_beta)
    if (wald%status/=0) error stop 'Cointegration beta Wald failed'
    print *, 'Cointegration beta Wald chi-square, p-value:',wald%statistic,wald%pvalue

    ! Normalized cointegration rows here: beta(2,1), restricted constant.
    r_coint(1,:)=[0.0_dp,1.0_dp]
    wald=fit%wald_coint(r_coint)
    if (wald%status/=0) error stop 'Restricted constant Wald failed'
    print *, 'Restricted constant Wald chi-square, p-value:',wald%statistic,wald%pvalue

    portmanteau=fit%test_whiteness(nlags=8,adjusted=.true.)
    normality=fit%test_normality()
    if (portmanteau%status/=0 .or. normality%status/=0) &
        error stop 'Residual diagnostic failed'
    print *, 'Adjusted portmanteau chi-square, df, p-value:', &
        portmanteau%statistic,portmanteau%df,portmanteau%pvalue
    print *, 'Omnibus normality chi-square, df, p-value:', &
        normality%statistic,normality%df,normality%pvalue
end program vecm_residual_inference
