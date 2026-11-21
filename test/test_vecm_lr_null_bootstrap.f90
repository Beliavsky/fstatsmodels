! Independent reference data from tools/reference_vecm_lr_null_bootstrap.py
! via scipy.linalg.eigh and statsmodels.tsa.vector_ar.vecm.VECM 0.14.6.
program test_vecm_lr_null_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=240, k=3
    real(dp) :: y(n,k), z,t,e1,e2,e3,hspace(3,2),hci(4,2),rot(3,2)
    type(vecm_results) :: fit
    type(vecm_lr_bootstrap_results) :: boot,boot2
    real(dp) :: xe(n,1)
    integer :: i
    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.31_dp*sin(.39_dp*t*t)+.27_dp*cos(1.21_dp*t)+.12_dp*sin(.19_dp*t)
        e2=.19_dp*sin(.71_dp*t*t)+.31_dp*cos(.71_dp*t)+.16_dp*sin(1.1_dp*t)
        e3=.29_dp*cos(.57_dp*t*t)+.27_dp*sin(.99_dp*t)+.11_dp*cos(1.23_dp*t*t)
        z=.65_dp*z+e2
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.035_dp+e1
        y(i,2)=.75_dp*y(i,1)+z
        y(i,3)=y(i,3)+.022_dp+e3+.13_dp*e1
        xe(i,1)=sin(.083_dp*t)
    end do
    hspace=reshape([1.0_dp,0.0_dp,0.0_dp, &
                    0.0_dp,1.0_dp,0.0_dp], [3,2])
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='co')
    if (fit%status/=0) error stop 'Initial VECM co fit failed'
    boot=fit%lr_coint_space_bootstrap(hspace,40,seed=9137)
    if (boot%status/=0) then
        print *, trim(boot%message),boot%successful
        error stop 'Null-constrained bootstrap co failed'
    end if
    if (boot%successful/=40 .or. boot%replications/=40) error stop 'Bootstrap co replication count'
    call near('observed co LR',boot%observed%statistic,0.9082635031154869_dp,3.0e-5_dp)
    call near('co bootstrap p-value',boot%pvalue,0.4146341463414634_dp,1.0e-12_dp)
    call near('co q90',boot%critical_values(1),2.06016087_dp,3.0e-5_dp)
    call near('co q95',boot%critical_values(2),2.67992582_dp,3.0e-5_dp)
    call near('co q99',boot%critical_values(3),5.36732208_dp,3.0e-5_dp)
    call near('co first stat',boot%statistics(1),1.74301781_dp,3.0e-5_dp)
    call near('co last stat',boot%statistics(40),2.02844030_dp,3.0e-5_dp)
    if (any(boot%critical_values(1:2)>boot%critical_values(2:3))) error stop 'Critical value order'
    boot2=fit%lr_coint_space_bootstrap(hspace,40,seed=9137)
    if (boot2%status/=0) error stop 'Bootstrap replication failed'
    if (any(boot2%statistics/=boot%statistics)) error stop 'Bootstrap not reproducible'
    ! Same null space, different basis should have the same LR distribution.
    rot(:,1)=hspace(:,1)+0.3_dp*hspace(:,2)
    rot(:,2)=-0.25_dp*hspace(:,1)+hspace(:,2)
    boot2=fit%lr_coint_space_bootstrap(rot,12,seed=11)
    if (boot2%status/=0) error stop 'Rotated restriction was rejected'
    if (boot2%successful/=12) error stop 'Some rotated bootstrap fits failed'
    boot2=fit%lr_coint_space_bootstrap(hspace,8)
    if (boot2%status==0) error stop 'Accepted too few bootstrap replications'
    boot2=fit%lr_coint_space_bootstrap(hspace,12,significance=1.0_dp)
    if (boot2%status==0) error stop 'Accepted invalid significance'
    boot2=fit%lr_coint_space_bootstrap(hspace(:,1:1),12)
    if (boot2%status/=0) error stop 'Single-vector null space rejected'
    hci=0.0_dp
    hci(1,1)=1.0_dp
    hci(2,2)=1.0_dp
    fit=vecm_fit(y,1,1,deterministic='ci')
    if (fit%status/=0) error stop 'Initial VECM ci fit failed'
    boot=fit%lr_coint_space_bootstrap(hci,16,significance=.20_dp,seed=41)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Restricted-constant LR bootstrap failed'
    end if
    call near('ci observed LR',boot%observed%statistic,1.004733366773762_dp,3.0e-5_dp)
    call near('ci p-value',boot%pvalue,0.7058823529411765_dp,1.0e-12_dp)
    call near('ci q95',boot%critical_values(2),7.88213108_dp,4.0e-5_dp)
    call near('ci q80',boot%critical_value,2.6427016239302162_dp,4.0e-5_dp)
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'Initial rank-two VECM fit failed'
    boot=fit%lr_coint_space_bootstrap(hspace,16,seed=507)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Rank-two null LR bootstrap failed'
    end if
    call near('rank2 observed LR',boot%observed%statistic,9.556234651575458_dp,3.0e-5_dp)
    call near('rank2 p-value',boot%pvalue,0.11764705882352941_dp,1.0e-12_dp)
    call near('rank2 q95',boot%critical_values(2),8.76428499_dp,4.0e-5_dp)
    ! Verify nuisance regressors and seasonal indicators remain fixed in simulations.
    fit=vecm_fit(y,1,1,deterministic='co',exog=xe,seasons=4,first_season=2)
    if (fit%status/=0) error stop 'Seasonal/exogenous fit failed'
    boot=fit%lr_coint_space_bootstrap(hspace,12,seed=42)
    if (boot%status/=0 .or. boot%successful/=12) then
        print *,trim(boot%message),boot%successful
        error stop 'Seasonal/exogenous bootstrap failed'
    end if
    if (any(boot%statistics<0.0_dp)) error stop 'Negative bootstrap LR statistic'
    print *, 'test_vecm_lr_null_bootstrap: PASS'
contains
    subroutine near(label,got,expected,tolerance)
        character(len=*), intent(in) :: label             !! numerical assertion
        real(dp), intent(in) :: got                       !! computed value
        real(dp), intent(in) :: expected                  !! Python reference
        real(dp), intent(in) :: tolerance                 !! allowed difference
        if (abs(got-expected)>tolerance) then
            print *,trim(label),': got ',got, ' expected ',expected
            error stop 'Null LR bootstrap numerical mismatch'
        end if
    end subroutine near
end program test_vecm_lr_null_bootstrap
