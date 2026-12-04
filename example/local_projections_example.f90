program local_projections_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : local_projections_fit, local_projections_results, lp_success
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: y(n,2), e(n,2)
    real(dp), allocatable :: ci(:,:,:,:),cum(:,:,:)
    type(local_projections_results) :: fit
    integer :: i,h
    ! Deterministic pseudo-series for a portable, reproducible demonstration.
    do i=1,n
        e(i,:)=[sin(0.71_dp*i)+cos(1.17_dp*i),cos(0.28_dp*i)+sin(1.49_dp*i)]
    end do
    y(1,:)=e(1,:)
    do i=2,n
        y(i,1)=0.5_dp*y(i-1,1)+e(i,1)
        y(i,2)=0.4_dp*y(i-1,2)+0.6_dp*y(i,1)+e(i,2)
    end do
    fit=local_projections_fit(y,shock_idx=1,lags=2,horizons=8)
    if (fit%status/=lp_success) then
        print *, trim(fit%message)
        error stop 'Local projection fit failed'
    end if
    allocate(ci(0:fit%horizons,2,1,2),cum(0:fit%horizons,2,1))
    ci(:,:,:,:)=fit%conf_int(alpha=0.05_dp)
    cum(:,:,:)=fit%cumulative_effects()
    print '(a)', 'h    response      se          lower       upper       cumulative'
    do h=0,fit%horizons
        print '(i2,5f13.6)', h,fit%irfs(h,2,1),fit%stderr(h,2,1),ci(h,2,1,:),cum(h,2,1)
    end do
end program local_projections_example
