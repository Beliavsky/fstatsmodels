! SPDX-License-Identifier: MIT
program runs_exact_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : runs_distribution, total_runs_prob, success_runs_prob, &
        exact_runs_test_results, runstest_exact, longest_run_results, longest_run_probability
    implicit none
    integer, parameter :: dp=real64
    integer :: r
    type(runs_distribution) :: law
    type(exact_runs_test_results) :: fit
    type(longest_run_results) :: tail

    fit=runstest_exact([0,0,0,1,1,1,0,0,1,1,1,1])
    if(fit%status/=0) error stop 'Exact runs test failed'
    print '(a,i0)', 'Observed runs: ',fit%n_runs
    print '(a,f10.6)', 'Expected runs: ',fit%expected_runs
    print '(a,f10.6)', 'Exact two-sided p-value: ',fit%pvalue
    print '(a,f10.6)', 'Lower-tail p-value: ',fit%p_less
    law=total_runs_prob(fit%n0,fit%n1)
    if(law%status/=0) error stop 'Conditional distribution failed'
    print '(a,f10.6)', 'Probability of observed run count: ',law%pmf(fit%n_runs)

    ! Number of distinct maximal runs of at least three successes in 20 trials.
    law=success_runs_prob(20,3,0.5_dp)
    if(law%status/=0) error stop 'Success-run distribution failed'
    print *, 'Count     Probability'
    do r=law%lower,law%upper
        print '(i5,f15.8)', r,law%pmf(r)
    end do
    tail=longest_run_probability(20,3,0.5_dp)
    if(tail%status/=0) error stop 'Longest-run probability failed'
    print '(a,f10.6)', 'P(longest success run >= 3): ',tail%prob_at_least
end program runs_exact_example
