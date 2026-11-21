! SPDX-License-Identifier: MIT
program gof_discrete_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : powerdiscrepancy, power_discrepancy_result, &
        gof_chisquare_discrete, discrete_gof_test_result
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: observations(*)=[0,1,2,3,2,1,4,0,3,5,1,2,1,3,2,4,0,1,2,3, &
        1,2,2,3,0,4,2,1,5,2,3,1,2,4,1,3,0,2,3,1]
    type(power_discrepancy_result) :: divergence
    type(discrete_gof_test_result) :: poisson_test

    divergence=powerdiscrepancy([14.0_dp,11.0_dp,15.0_dp], &
        [1.0_dp/3.0_dp,1.0_dp/3.0_dp,1.0_dp/3.0_dp],method='cressie_read')
    if (divergence%status/=0) error stop 'Cressie-Read divergence failed'
    print '(A,F12.6,A,F12.6)', 'Cressie-Read statistic ',divergence%statistic, &
        ' p-value ',divergence%pvalue

    poisson_test=gof_chisquare_discrete(observations,poisson_cdf,[2.2_dp],0,huge(0),nsupp=8)
    if (poisson_test%status/=0) error stop 'Discrete Pearson goodness-of-fit test failed'
    print '(A,I0,A,F12.6,A,F12.6)', 'Poisson GOF bins ',size(poisson_test%bins%observed), &
        ' chi-square ',poisson_test%statistic,' p-value ',poisson_test%pvalue
contains
    function poisson_cdf(x,parameters) result(p)
        integer, intent(in) :: x              !! Inclusive observation cutoff
        real(dp), intent(in) :: parameters(:)  !! Poisson mean as first entry
        real(dp) :: p,term
        integer :: j
        if (x<0) then
            p=0.0_dp
            return
        end if
        term=exp(-parameters(1))
        p=term
        do j=1,x
            term=term*parameters(1)/real(j,dp)
            p=p+term
        end do
        p=min(1.0_dp,p)
    end function poisson_cdf
end program gof_discrete_example
