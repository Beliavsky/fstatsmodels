! SPDX-License-Identifier: MIT
program denton_temporal_disaggregation
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : dentonm, denton_results, denton_results_matrix
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: indicator(22), annual(5)
    type(denton_results) :: fitted
    integer :: year

    indicator = [50.0_dp,100.0_dp,150.0_dp,100.0_dp, &
                 50.0_dp,100.0_dp,150.0_dp,100.0_dp, &
                 50.0_dp,100.0_dp,150.0_dp,100.0_dp, &
                 50.0_dp,100.0_dp,150.0_dp,100.0_dp, &
                 50.0_dp,100.0_dp,150.0_dp,100.0_dp, &
                 45.0_dp,55.0_dp]
    annual = [500.0_dp,400.0_dp,300.0_dp,400.0_dp,500.0_dp]
    fitted = dentonm(indicator,annual,freq='aq')
    if (fitted%status /= 0) then
        print *, trim(fitted%message)
        error stop 'Denton temporal disaggregation failed'
    end if
    print '(a)', 'Proportional Denton annual-to-quarterly example'
    do year=1,5
        print '(a,i0,a,4f11.4,a,f11.4)', ' Year ',year,': ', &
            fitted%adjusted(4*year-3:4*year), ' sum=',sum(fitted%adjusted(4*year-3:4*year))
    end do
    print '(a,2f11.4)', ' Two extrapolated quarters: ',fitted%adjusted(21:22)
    print '(a,es12.4)', ' Maximum annual-benchmark error: ',fitted%max_benchmark_error
end program denton_temporal_disaggregation
