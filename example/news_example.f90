! SPDX-License-Identifier: MIT
program news_example
    !! Demonstrate news and revision impacts with a fixed AR(1) state model.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : statespace_news_from_system, statespace_news_results
    implicit none
    type(statespace_news_results) :: news
    real(dp) :: old(8,1),updated(8,1),nan
    integer :: i
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    old(:,1)=[0.5_dp,-0.1_dp,0.7_dp,0.3_dp,nan,nan,nan,nan]
    updated=old
    updated(3,1)=0.65_dp   ! A previous observation is revised.
    updated(5,1)=0.42_dp   ! Two previously missing observations arrive.
    updated(6,1)=-0.15_dp
    news=statespace_news_from_system(old,updated,[4,5,6,7,8], &
        reshape([1.0_dp],[1,1]), &       ! Observation loading Z
        reshape([0.8_dp],[1,1]), &       ! State transition T
        reshape([0.2_dp],[1,1]), &       ! State innovation covariance Q
        reshape([0.1_dp],[1,1]), &       ! Measurement covariance H
        [0.0_dp],reshape([1.0_dp],[1,1]))
    if (news%status/=0) then
        print *, trim(news%message)
        error stop 'News decomposition failed'
    end if
    print '(a,i0,a,i0)', 'New observations: ',news%nupdates, &
        '; revised observations: ',news%nrevisions
    print '(a)', 't  previous      revisions       news          updated'
    do i=1,news%nimpacts
        print '(i0,4(1x,f13.6))',news%impact_time(i),news%prev_estimates(i), &
            news%revision_impacts(i),news%update_impacts(i),news%new_estimates(i)
    end do
    print '(a,es12.3)', 'Forecast reconciliation (max error): ', &
        maxval(abs(news%new_estimates-news%prev_estimates-news%total_impacts))
end program news_example
