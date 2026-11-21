program tsatools_extension_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : add_lag, lagmat, lagmat_result, lagmat_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(8,2)
    real(dp), allocatable :: augmented(:,:), selected(:,:), original(:,:)
    type(lagmat_results) :: result
    integer :: i, status

    do i=1,8
        x(i,1) = real(i,dp)
        x(i,2) = 10.0_dp*real(i,dp)
    end do
    augmented = add_lag(x,col=0,lags=2,insert=.true.,status=status)
    if (status /= 0) error stop 'add_lag failed'
    if (any(shape(augmented)/=[6,4])) error stop 'add_lag shape'
    if (any(augmented(1,:) /= [3.0_dp,2.0_dp,1.0_dp,30.0_dp])) error stop 'add_lag values'

    selected = lagmat(x,[3,1,0],trim='both',original='sep',leads=original,status=status)
    if (status /= 0) error stop 'selected lagmat failed'
    if (any(shape(selected)/=[5,4])) error stop 'selected lagmat shape'
    if (any(selected(1,:) /= [1.0_dp,10.0_dp,3.0_dp,30.0_dp])) error stop 'selected lagmat values'
    if (any(original(1,:) /= [4.0_dp,40.0_dp])) error stop 'selected lagmat leads'
    result=lagmat_result(x(:,1),[2,4],trim='both',original='in')
    if (result%status /= 0) error stop 'lagmat_result failed'
    if (any(shape(result%lags)/=[4,3])) error stop 'lagmat_result shape'

    print '(a)', 'PASS tsatools extension example: add_lag and selected-lag lagmat'
end program tsatools_extension_example
