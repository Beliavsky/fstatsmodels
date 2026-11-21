! SPDX-License-Identifier: MIT
program lowess_kde
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: lowess_fit, lowess_results, kde_univariate_fit, kde_results
    implicit none
    integer, parameter :: dp=real64, n=120
    real(dp) :: x(n), y(n), grid(5), locations(5)
    real(dp), allocatable :: density(:), cdf(:)
    type(lowess_results) :: smooth
    type(kde_results) :: model
    integer :: i

    do i=1,n
        x(i)=-3.0_dp+6.0_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=sin(x(i))+0.15_dp*cos(11.0_dp*x(i))
    end do
    y(25)=y(25)+3.0_dp
    y(95)=y(95)-4.0_dp

    locations=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp]
    smooth=lowess_fit(y,x,frac=0.25_dp,it=3,xvals=locations)
    if (smooth%status /= 0) then
        print *, trim(smooth%message)
        error stop 'LOWESS estimation failed'
    end if
    print '(a)', 'Robust LOWESS predictions at five x-values:'
    do i=1,size(locations)
        print '(2f12.6)', locations(i),smooth%eval_y(i)
    end do
    print '(a,i0)', 'Observations strongly downweighted: ', count(smooth%robust_weights<0.1_dp)

    model=kde_univariate_fit(y,kernel='gau',bw_method='silverman',gridsize=120)
    if (model%status/=0) then
        print *, trim(model%message)
        error stop 'KDE estimation failed'
    end if
    grid=[-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp]
    density=model%evaluate(grid)
    cdf=model%cdf_at(grid)
    print '(a,f10.6)', 'Gaussian KDE bandwidth: ',model%bw
    print '(a)', 'Density and exact kernel-mixture CDF:'
    do i=1,size(grid)
        print '(3f12.6)',grid(i),density(i),cdf(i)
    end do
end program lowess_kde
