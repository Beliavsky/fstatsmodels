! Fit an exponential distribution to grouped observations.
program binned_distribution_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_negative_inf
    use statsmodels, only : fitbinned, fitbinnedgmm, binned_distribution_results
    use scifort_math, only : expm1_safe
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: freq(*)=[41,32,14,8,5]
    real(dp) :: edges(6)
    type(binned_distribution_results) :: mle,gmm
    edges=[0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.5_dp,ieee_value(0.0_dp,ieee_positive_inf)]
    ! Parameter beta is log(scale); scale is exp(beta).
    mle=fitbinned(freq,edges,[0.0_dp],logtails=exponential_tails,logtails_jacobian=exponential_jac)
    gmm=fitbinnedgmm(freq,edges,[0.0_dp],logtails=exponential_tails,logtails_jacobian=exponential_jac)
    if (.not.mle%converged.or..not.gmm%converged) error stop 'Binned estimation failed'
    print '(a,f12.6)', 'MLE scale: ',exp(mle%params(1))
    if (mle%covariance_valid) print '(a,f12.6)', 'MLE scale standard error: ',exp(mle%params(1))*mle%bse(1)
    print '(a,f12.6)', 'GMM scale: ',exp(gmm%params(1))
    print '(a,*(f10.3))', 'MLE expected counts: ',mle%expected
    if (mle%gof_valid) print '(a,f12.6)', 'Pearson goodness-of-fit p-value: ',mle%pearson_pvalue
    if (gmm%j_valid) print '(a,f12.6)', 'GMM J p-value: ',gmm%j_pvalue
contains
    subroutine exponential_tails(beta,x,lc,ls)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: lc(:)
        real(dp), intent(out) :: ls(:)
        real(dp) :: t
        integer :: i
        do i=1,size(x)
            t=x(i)*exp(-beta(1))
            if (t<=0.0_dp) then
                lc(i)=ieee_value(0.0_dp,ieee_negative_inf); ls(i)=0.0_dp
            else
                ls(i)=-t; lc(i)=log(-expm1_safe(-t))
            end if
        end do
    end subroutine
    subroutine exponential_jac(beta,x,jc,js)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: jc(:,:)
        real(dp), intent(out) :: js(:,:)
        real(dp) :: lc(size(x)),ls(size(x))
        integer :: i
        call exponential_tails(beta,x,lc,ls)
        jc=0.0_dp; js=0.0_dp
        do i=1,size(x)
            if (x(i)<=0.0_dp) cycle
            js(i,1)=-ls(i); jc(i,1)=-js(i,1)*exp(ls(i)-lc(i))
        end do
    end subroutine
end program
