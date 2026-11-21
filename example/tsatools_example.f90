! SPDX-License-Identifier: MIT
program tsatools_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : lagmat, lagmat2ds, lagmat_result, lagmat_results, add_trend, detrend
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(8,2)
    real(dp), allocatable :: lags(:,:), grouped(:,:), trend(:,:), residual(:,:)
    type(lagmat_results) :: result
    integer :: i, st

    do i=1,8
        x(i,1)=0.5_dp*real(i,dp) + sin(real(i,dp))
        x(i,2)=cos(real(i,dp))
    end do
    lags=lagmat(x,2,trim='forward',original='in',status=st)
    if (st /= 0) error stop 'lagmat failed'
    result=lagmat_result(x,2,trim='both',original='sep')
    if (result%status /= 0) error stop 'lagmat_result failed'
    grouped=lagmat2ds(x,2,maxlagex=3,dropex=1,status=st)
    if (st /= 0) error stop 'lagmat2ds failed'
    trend=add_trend(x,trend='ct',prepend=.true.,status=st)
    if (st /= 0) error stop 'add_trend failed'
    residual=detrend(x,order=1,status=st)
    if (st /= 0) error stop 'detrend failed'
    print '(a,2i5)','lagmat shape: ',shape(lags)
    print '(a,2i5)','lead shape: ',shape(result%leads)
    print '(a,2i5)','lagmat2ds shape: ',shape(grouped)
    print '(a,2i5)','trended shape: ',shape(trend)
    print '(a,es14.6)','detrended column-one mean: ',sum(residual(:,1))/real(size(x,1),dp)
    if (size(lags,2) /= 6 .or. size(grouped,2) /= 6 .or. size(trend,2) /= 4) &
        error stop 'Unexpected design-matrix dimensions'
end program tsatools_example
