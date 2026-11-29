! SPDX-License-Identifier: MIT
program multicontrast_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : simultaneous_contrasts, multicontrast_results, contrast_allpairs, max_t_invalid
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: means(3),cov(3,3)
    real(dp), allocatable :: contrasts(:,:)
    type(multicontrast_results) :: fit
    integer :: i
    ! Three group means and their estimated covariance matrix from a
    ! common-variance regression with 27 residual degrees of freedom.
    means=[10.0_dp,11.5_dp,13.0_dp]
    cov=0.0_dp
    do i=1,3
        cov(i,i)=0.36_dp
    end do
    contrasts=contrast_allpairs(3)
    fit=simultaneous_contrasts(means,cov,contrasts,df=27.0_dp,maxpts=65536,seed=123)
    if(fit%status==max_t_invalid) error stop 'Maximum-t inference failed'
    print '(a,i0,2a)', 'Contrast covariance rank = ',fit%rank,', ',trim(fit%message)
    print '(a,f10.6)', 'Global adjusted p-value: ',fit%pvalue_global
    print '(a,f10.6)', 'Simultaneous critical value: ',fit%critical
    print '(a)', '  Difference    Raw p    Adjusted p    Lower CI    Upper CI'
    do i=1,size(fit%estimate)
        print '(5f12.6)',fit%estimate(i),fit%pvalues_raw(i),fit%pvalues(i),fit%conf_low(i),fit%conf_high(i)
    end do
end program multicontrast_example
