! SPDX-License-Identifier: MIT
program dist_quantiles_gmm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : dist_quantiles_gmm_fit, dist_quantiles_gmm_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: y(20)=[-1.2_dp,2.1_dp,0.3_dp,1.7_dp,-0.4_dp,1.1_dp, &
        0.9_dp,2.8_dp,-0.9_dp,0.6_dp,3.2_dp,0.2_dp,1.5_dp,0.1_dp,-0.1_dp, &
        1.3_dp,1.9_dp,-1.8_dp,0.4_dp,2.5_dp]
    real(dp), parameter :: probs(5)=[0.10_dp,0.25_dp,0.50_dp,0.75_dp,0.90_dp]
    type(dist_quantiles_gmm_results) :: fit,unweighted
    integer :: i

    ! Estimate mean and log standard deviation (an unconstrained scale parameter).
    fit=dist_quantiles_gmm_fit(y,[0.0_dp,0.0_dp],normal_cdf,probs,jacobian=normal_jac)
    unweighted=dist_quantiles_gmm_fit(y,[0.0_dp,0.0_dp],normal_cdf,probs,weight_method='identity')
    if (fit%status/=0.or.unweighted%status/=0) error stop 'quantile GMM fitting failed'
    print '(a,2f12.6)', 'Optimal GMM mean, sd:   ',fit%params(1),exp(fit%params(2))
    print '(a,2f12.6)', 'Identity GMM mean, sd:  ',unweighted%params(1),exp(unweighted%params(2))
    print '(a,2f12.6)', 'SE(mean), SE(sd):       ',fit%bse(1),exp(fit%params(2))*fit%bse(2)
    if (fit%j_test_valid) print '(a,f10.5,a,i0,a,f10.5)', 'J = ',fit%j_stat,', df = ',fit%df_j,', p = ',fit%j_pvalue
    print '(a)', 'Probability    Sample quantile    Fitted CDF'
    do i=1,size(probs)
        print '(3f17.6)',fit%pquant(i),fit%xquant(i),fit%fitted_cdf(i)
    end do
contains
    subroutine normal_cdf(beta,x,f)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        f=0.5_dp*erfc(-(x-beta(1))/(sqrt(2.0_dp)*exp(beta(2))))
    end subroutine normal_cdf

    subroutine normal_jac(beta,x,d)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: d(:,:)
        real(dp) :: z(size(x)),pdf(size(x))
        z=(x-beta(1))/exp(beta(2))
        pdf=exp(-0.5_dp*z*z)/sqrt(2.0_dp*acos(-1.0_dp))
        d(:,1)=-pdf/exp(beta(2))
        d(:,2)=-z*pdf
    end subroutine normal_jac
end program dist_quantiles_gmm_example
