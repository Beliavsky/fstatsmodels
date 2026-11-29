! SPDX-License-Identifier: MIT
program emplike_anova_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : empirical_likelihood_anova_result, el_anova
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: x(*)=[-2.0_dp,-0.5_dp,0.0_dp,1.5_dp, &
        -1.0_dp,0.6_dp,1.7_dp,2.4_dp, -0.8_dp,0.4_dp,0.9_dp,3.0_dp]
    integer, parameter :: group(*)=[1,1,1,1,2,2,2,2,3,3,3,3]
    type(empirical_likelihood_anova_result) :: fit
    fit=el_anova(x,group)
    call show('Estimated common mean',fit)
    fit=el_anova(x,group,mu=0.5_dp)
    call show('Specified common mean',fit)
contains
    subroutine show(label,r)
        character(len=*), intent(in) :: label
        type(empirical_likelihood_anova_result), intent(in) :: r
        if (r%status/=0) then
            print *, trim(r%message)
            error stop 'Empirical likelihood ANOVA failed'
        end if
        print '(A,": mean=",F10.5,", LR=",F10.5,", df=",I0,", p=",F10.6)', &
            label,r%common_mean,r%statistic,r%df,r%pvalue
        print '(A,*(F9.5))','Group LR contributions: ',r%group_statistics
    end subroutine show
end program emplike_anova_example
