! SPDX-License-Identifier: MIT
program emplike_ci_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : empirical_likelihood_ci_result, el_mean_ci, el_variance_ci, &
        el_skew_ci, el_kurt_ci, el_correlation_ci
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: x(*)=[-2.3_dp,-1.4_dp,-0.9_dp,-0.1_dp,0.3_dp,0.8_dp,1.0_dp,1.7_dp,2.8_dp]
    real(dp), parameter :: y(*)=[-1.2_dp,0.2_dp,-1.0_dp,0.3_dp,1.1_dp,-0.6_dp,2.0_dp,0.9_dp,2.5_dp]
    type(empirical_likelihood_ci_result) :: ci
    call show('Mean',el_mean_ci(x))
    call show('Variance',el_variance_ci(x))
    call show('Skewness',el_skew_ci(x))
    call show('Excess kurtosis',el_kurt_ci(x))
    ci=el_correlation_ci(x,y,alpha=0.10_dp)
    call show('Correlation',ci)
    print '(A,*(F9.5))','Lower endpoint probabilities: ',ci%lower_weights
contains
    subroutine show(label,r)
        character(len=*), intent(in) :: label
        type(empirical_likelihood_ci_result), intent(in) :: r
        if (r%status/=0) then
            print *,trim(r%message)
            error stop 'Empirical likelihood CI failed'
        end if
        print '(A,": estimate=",F10.5," CI=[",F10.5,",",F10.5,"]")',label,r%estimate,r%lower,r%upper
    end subroutine show
end program emplike_ci_example
