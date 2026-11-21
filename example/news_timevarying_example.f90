program news_timevarying_example
    !! Explain nowcast changes from a release with varying observation loadings.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : statespace_news_from_time_varying_system, statespace_news_results
    implicit none
    integer, parameter :: nt=8
    real(dp) :: previous(nt,2),updated(nt,2),z(2,2,nt),tmat(2,2,nt-1), &
        q(2,2,1),h(2,2,1),m0(2),p0(2,2),nan
    type(statespace_news_results) :: result
    integer :: t
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    previous=nan
    previous(1:5,1)=[0.1_dp,0.4_dp,0.2_dp,-0.1_dp,0.3_dp]
    previous(1:4,2)=[0.5_dp,0.1_dp,0.2_dp,0.0_dp]
    updated=previous
    updated(3,2)=0.35_dp    ! Revision to an older value
    updated(5,2)=0.15_dp    ! New second-series observation
    updated(6,1)=0.42_dp   ! Newly released first-series observation
    z=0.0_dp
    tmat=0.0_dp
    do t=1,nt
        z(1,1,t)=1.0_dp
        z(2,2,t)=0.7_dp+0.04_dp*real(t,dp) ! Changing measurement loading
    end do
    do t=1,nt-1
        tmat(1,1,t)=0.75_dp
        tmat(2,2,t)=0.65_dp+0.02_dp*real(t,dp)
    end do
    q=0.0_dp;h=0.0_dp;p0=0.0_dp
    q(1,1,1)=0.2_dp;q(2,2,1)=0.25_dp
    h(1,1,1)=0.15_dp;h(2,2,1)=0.1_dp
    p0(1,1)=1.0_dp;p0(2,2)=1.0_dp
    m0=0.0_dp

    result=statespace_news_from_time_varying_system(previous,updated,[5,6,7,8], &
        z,tmat,q,h,m0,p0,method='auto')
    if (result%status/=0) then
        print *, trim(result%message)
        error stop 'Time-varying news calculation failed'
    end if
    print '(a,i0,a,i0)', 'New observations: ',result%nupdates, &
        '; revised observations: ',result%nrevisions
    do t=1,result%nimpacts
        print '(a,i0,a,i0,a,4f10.5)', 'Time ',result%impact_time(t), &
            ', series ',result%impact_variable(t),': ',result%prev_estimates(t), &
            result%revision_impacts(t),result%update_impacts(t),result%new_estimates(t)
    end do
end program news_timevarying_example
