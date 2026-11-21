! SPDX-License-Identifier: MIT
program granger_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : grangercausalitytests, granger_tests_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=160
    real(dp) :: sample(n,2)
    integer :: i,p
    type(granger_tests_results) :: outcome

    sample=0.0_dp
    do i=2,n
        sample(i,2)=0.6_dp*sample(i-1,2)+sin(real(i*i+3*i,dp)*1.613_dp)
        sample(i,1)=0.3_dp*sample(i-1,1)+0.7_dp*sample(i-1,2)+ &
            cos(real(i*i+7*i,dp)*1.137_dp)
    end do
    outcome=grangercausalitytests(sample,4)
    if (outcome%status/=0) error stop 'Granger test failed'
    print '(a)', 'Null hypothesis: second series does not Granger-cause first'
    print '(a)', 'lag   SSR-F          p-value          LR           LR p-value'
    do p=1,4
        print '(i2,4es16.7)',p,outcome%tests(p)%ssr_ftest, &
            outcome%tests(p)%ssr_ftest_pvalue,outcome%tests(p)%lrtest,outcome%tests(p)%lrtest_pvalue
    end do
end program granger_example
