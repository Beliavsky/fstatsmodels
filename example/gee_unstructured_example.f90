! SPDX-License-Identifier: MIT
program gee_unstructured_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_unstructured_fit, gee_unstructured_results
    implicit none
    integer, parameter :: dp=real64, nmax=160
    real(dp) :: x(nmax,2), y(nmax), u, v, t
    integer :: group(nmax), time(nmax), g, j, i, n
    type(gee_unstructured_results) :: fit
    ! Forty subjects, four possible occasions, with some missing visits.
    n=0
    do g=1,40
        u=0.35_dp*sin(1.7_dp*real(g,dp))
        do j=0,3
            if (mod(g+j,7)==0) cycle
            n=n+1
            t=real(j,dp)
            v=0.45_dp*cos(2.1_dp*real(g+j*j,dp))
            x(n,:)=[1.0_dp,t]
            group(n)=g
            time(n)=j
            y(n)=1.0_dp+0.2_dp*t+u+v
        end do
    end do
    fit=gee_unstructured_fit(y(:n),x(:n,:),group(:n),time(:n), &
        family='gaussian',min_eigen=0.05_dp)
    if (fit%status/=0) error stop fit%message
    print '(a,*(f10.5,1x))','Coefficients: ',fit%params
    print '(a,*(f10.5,1x))','Robust SE:    ',fit%bse
    print '(a,*(i5,1x))','Occasions: ',fit%occasions
    print '(a)','Working correlation:'
    do i=1,size(fit%occasions)
        print '(*(f10.5,1x))',fit%correlation(i,:)
    end do
    print '(a,f10.5)','Shrinkage: ',fit%shrinkage
end program gee_unstructured_example
