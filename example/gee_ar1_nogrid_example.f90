program gee_ar1_nogrid_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_results, gee_ar1_fit
    implicit none
    integer, parameter :: dp=real64, n=20
    real(dp) :: y(n),x(n,2),time(n)
    integer :: groups(n),i,j,k
    type(gee_results) :: fit
    real(dp), parameter :: schedule(4)=[0.0_dp,0.6_dp,2.1_dp,4.0_dp]
    real(dp), parameter :: values(4,5)=reshape([ &
        0.8_dp,1.2_dp,1.3_dp,1.6_dp, &
        1.8_dp,1.9_dp,2.2_dp,2.0_dp, &
        1.1_dp,0.9_dp,1.6_dp,1.8_dp, &
        0.4_dp,0.7_dp,1.0_dp,1.3_dp, &
        1.4_dp,1.6_dp,2.0_dp,2.3_dp],[4,5])
    do j=1,5
        do i=1,4
            k=4*(j-1)+i
            groups(k)=j
            time(k)=schedule(i)
            x(k,:)=[1.0_dp,0.2_dp*real(i-1,dp)]
            y(k)=values(i,j)
        end do
    end do
    fit=gee_ar1_fit(y,x,groups,family='gaussian',time=time,cov_type='bias_reduced')
    if (.not.fit%converged.or.fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Irregular-time GEE failed'
    end if
    print *, 'Distance-based AR(1) coefficients: ',fit%params
    print *, 'Robust bias-reduced standard errors: ',fit%bse
    print *, 'Association per time unit: ',fit%dep_params
    print *, 'Estimated dispersion: ',fit%scale
    fit=gee_ar1_fit(y,x,groups,family='gaussian',time=time,statsmodels_compat=.true.)
    if (.not.fit%converged.or.fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Compatible nongrid GEE failed'
    end if
    print *, 'Upstream-compatible coefficients: ',fit%params
end program gee_ar1_nogrid_example
