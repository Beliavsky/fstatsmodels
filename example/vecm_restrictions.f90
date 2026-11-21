! Demonstrate v0.17.0 cointegration-vector LR and weak-exogeneity tests.
program vecm_restrictions
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=260
    real(dp) :: y(n,4),u,v,z3,z4,t,e1,e2,e3,e4
    real(dp) :: restr(2,4)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_lr_results) :: beta_lr,weak_lr
    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.29_dp*sin(.33_dp*t*t)+.2_dp*cos(.91_dp*t)+.12_dp*sin(.07_dp*t)
        e2=.29_dp*cos(.38_dp*t*t)+.25_dp*sin(.72_dp*t)+.07_dp*cos(.081_dp*t)
        e3=.2_dp*sin(.69_dp*t*t)+.27_dp*cos(1.07_dp*t)+.13_dp*cos(.12_dp*t)
        e4=.22_dp*cos(.55_dp*t*t)+.18_dp*sin(.93_dp*t)+.16_dp*sin(.16_dp*t)
        u=u+.02_dp+e1
        v=v+.015_dp+e2
        z3=.48_dp*z3+e3
        z4=.65_dp*z4+e4
        y(i,:)=[u,v,.9_dp*u+.1_dp*v+z3,-.25_dp*u+.7_dp*v+z4]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'VECM estimation failed'
    end if

    ! H0: the fourth variable has no error-correction loading.
    weak_lr=fit%lr_weak_exogeneity([4])
    if (weak_lr%status/=0) then
        print *,trim(weak_lr%message)
        error stop 'Weak-exogeneity LR test failed'
    end if
    print *, 'Weak exogeneity LR = ',weak_lr%statistic
    print *, 'Weak exogeneity p-value = ',weak_lr%pvalue

    ! beta(1:2,1:2)=I and normalized lower rows are stored column-major:
    ! vec(beta(3:4,:)) = [beta31,beta41,beta32,beta42].
    ! H0 imposes separate restrictions on the two identified relationships.
    restr=0.0_dp
    restr(1,1)=1.0_dp
    restr(2,3)=1.0_dp
    beta_lr=fit%lr_beta(restr,[-1.05_dp,-.35_dp])
    if (beta_lr%status/=0) then
        print *,trim(beta_lr%message)
        error stop 'Cointegration beta LR test failed'
    end if
    print *, 'Separate beta restrictions LR = ',beta_lr%statistic
    print *, 'Beta restrictions p-value = ',beta_lr%pvalue
    print *, 'Restricted normalized beta:'
    do i=1,size(beta_lr%beta_restricted,1)
        print *,beta_lr%beta_restricted(i,:)
    end do
end program vecm_restrictions
