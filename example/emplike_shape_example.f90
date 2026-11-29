! SPDX-License-Identifier: MIT
program emplike_shape_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : empirical_likelihood_result, el_skew_test, el_kurt_test, el_joint_skew_kurt_test
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: x(*)=[-3.1_dp,-1.4_dp,-1.1_dp,-0.8_dp,-0.5_dp,-0.2_dp, &
        0.0_dp,0.2_dp,0.4_dp,0.7_dp,0.9_dp,1.3_dp,1.9_dp,3.3_dp]
    type(empirical_likelihood_result) :: fit
    fit=el_skew_test(x,0.0_dp)
    call show('Zero skewness',fit)
    fit=el_kurt_test(x,0.0_dp)
    call show('Zero excess kurtosis',fit)
    fit=el_joint_skew_kurt_test(x,0.0_dp,0.0_dp)
    call show('Joint zero skewness and excess kurtosis',fit)
    print '(A,2F12.6)', 'Constrained mean and variance: ',fit%nuisance
    print '(A,*(F9.5))', 'Constrained probabilities: ',fit%weights
contains
    subroutine show(label,r)
        character(len=*), intent(in) :: label
        type(empirical_likelihood_result), intent(in) :: r
        if (r%status/=0) then
            print *,trim(r%message)
            error stop 'Empirical likelihood shape test failed'
        end if
        print '(A,": LR=",F10.5,"  p=",F10.6)',label,r%statistic,r%pvalue
    end subroutine show
end program emplike_shape_example
