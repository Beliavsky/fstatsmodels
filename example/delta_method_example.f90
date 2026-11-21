! SPDX-License-Identifier: MIT
program delta_method_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : nonlinear_delta_method, nonlinear_delta_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: params(2), cov_params(2,2)
    type(nonlinear_delta_results) :: answer

    params=[0.8_dp,0.3_dp]
    cov_params(1,:)=[0.04_dp,0.008_dp]
    cov_params(2,:)=[0.008_dp,0.02_dp]
    ! Inference for the nonlinear parameter transformation exp(beta_1-beta_2).
    answer=nonlinear_delta_method(params,cov_params,rate_ratio, &
        jacobian=rate_ratio_jacobian,null_value=[1.0_dp],alpha=0.05_dp)
    if (answer%status/=0) then
        print *, trim(answer%message)
        error stop 'Delta-method example failed'
    end if
    print '(a,f10.6)', 'Estimated rate ratio: ',answer%predicted(1)
    print '(a,f10.6)', 'Standard error:       ',answer%std_error(1)
    print '(a,2f10.6)', '95% confidence limits:',answer%conf_int(1,:)
    print '(a,f10.6)', 'Joint Wald p-value:   ',answer%wald_pvalue
contains
    function rate_ratio(x) result(y)
        real(dp), intent(in) :: x(:)         !! Regression coefficients, length 2
        real(dp), allocatable :: y(:)        !! Exponential of coefficient difference
        y=[exp(x(1)-x(2))]
    end function rate_ratio

    function rate_ratio_jacobian(x) result(deriv)
        real(dp), intent(in) :: x(:)         !! Regression coefficients, length 2
        real(dp), allocatable :: deriv(:,:)  !! Analytic Jacobian (1,2)
        real(dp) :: val
        val=exp(x(1)-x(2))
        allocate(deriv(1,2))
        deriv(1,:)=[val,-val]
    end function rate_ratio_jacobian
end program delta_method_example
