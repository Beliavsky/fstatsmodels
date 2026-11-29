program mps_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mps_fit, mps_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: x(*)=[-2.1_dp,-0.7_dp,0.2_dp,0.6_dp,0.9_dp,1.2_dp,1.7_dp,2.6_dp,3.9_dp]
    type(mps_results) :: fit
    ! Logistic distribution, with unconstrained location and log scale.
    fit=mps_fit(x,[0.0_dp,0.0_dp],logtails=logistic_tails,logtails_jacobian=logistic_jac)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'MPS fit failed'
    end if
    print '(a,f12.6)', 'Location: ',fit%params(1)
    print '(a,f12.6)', 'Scale:    ',exp(fit%params(2))
    if (fit%covariance_valid) print '(a,2f12.6)', 'SE (location, log scale): ',fit%bse
    if (fit%gof_valid) print '(a,f12.6)', 'Approximate Moran p-value: ',fit%gof_pvalue
contains
    elemental real(dp) function softplus(z) result(v)
        real(dp), intent(in) :: z
        v=max(z,0.0_dp)+log(1.0_dp+exp(-abs(z)))
    end function
    subroutine logistic_tails(beta,x,lcdf,lsf)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: lcdf(:)
        real(dp), intent(out) :: lsf(:)
        real(dp) :: z(size(x))
        z=(x-beta(1))*exp(-beta(2))
        lcdf=-softplus(-z)
        lsf=-softplus(z)
    end subroutine
    subroutine logistic_jac(beta,x,jcdf,jsf)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: jcdf(:,:)
        real(dp), intent(out) :: jsf(:,:)
        real(dp) :: lc(size(x)),ls(size(x)),z(size(x)),iscale
        call logistic_tails(beta,x,lc,ls)
        iscale=exp(-beta(2)); z=(x-beta(1))*iscale
        jcdf(:,1)=-exp(ls)*iscale; jcdf(:,2)=-exp(ls)*z
        jsf(:,1)=exp(lc)*iscale; jsf(:,2)=exp(lc)*z
    end subroutine
end program
