! SPDX-License-Identifier: MIT
program binomial_power_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : binomial_rejection_result, binomial_power_result, &
        binom_test_reject_interval, binom_tost_reject_interval, power_binom_tost, power_ztost_prop
    implicit none
    integer, parameter :: dp=real64
    integer :: n
    type(binomial_rejection_result) :: region
    type(binomial_power_result) :: exact, normal, discrete_normal

    n=100
    region=binom_test_reject_interval(0.5_dp,n)
    if (region%status/=0) error stop 'Binomial test region failed'
    print '(A,I0,A,I0)', 'Equal-tail test rejects when count <= ',region%lower,' or >= ',region%upper
    region=binom_tost_reject_interval(0.4_dp,0.6_dp,n)
    if (region%status/=0) error stop 'TOST region failed'
    print '(A,I0,A,I0)', 'Exact equivalence test rejects from ',region%lower,' through ',region%upper

    print '(/,A)', 'Equivalence bounds: [0.4, 0.6], true proportion: 0.5, alpha: 0.05'
    print '(A)', '  n       exact TOST     normal TOST    normal TOST (binomial power)'
    do n=50,400,50
        exact=power_binom_tost(0.4_dp,0.6_dp,n)
        normal=power_ztost_prop(0.4_dp,0.6_dp,n,0.5_dp,continuity=1.0_dp)
        discrete_normal=power_ztost_prop(0.4_dp,0.6_dp,n,0.5_dp,dist='binom')
        if (exact%status/=0 .or. normal%status/=0 .or. discrete_normal%status/=0) error stop 'Power calculation failed'
        print '(I5,3(4X,F12.8))', n,exact%power,normal%power,discrete_normal%power
    end do
end program binomial_power_example
