! SPDX-License-Identifier: MIT
program oaxaca_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : oaxaca_two_fold, oaxaca_three_fold, oaxaca_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=40
    real(dp) :: x(n,3),y(n)
    type(oaxaca_results) :: two, three
    integer :: i

    ! Columns: group indicator, predictor, intercept. Two groups, 20 each.
    do i=1,n
        x(i,1)=0.0_dp
        if (i>20) x(i,1)=1.0_dp
        x(i,2)=real(mod(7*i,19),dp)/5.0_dp + 0.4_dp*x(i,1)
        x(i,3)=1.0_dp
        y(i)=1.0_dp + 0.8_dp*x(i,2) + 0.6_dp*x(i,1) + &
            0.3_dp*x(i,1)*x(i,2) + real(mod(i,5)-2,dp)*0.08_dp
    end do
    two=oaxaca_two_fold(y,x,bifurcate=1,method='pooled')
    three=oaxaca_three_fold(y,x,bifurcate=1)
    if (two%status/=0 .or. three%status/=0) error stop 'Oaxaca fit failed'
    if (abs(two%explained+two%unexplained-two%gap)>1.0e-10_dp) error stop 'Two-fold identity'
    if (abs(three%endowments+three%coefficients+three%interaction-three%gap)>1.0e-10_dp) &
        error stop 'Three-fold identity'
    print '(A,F12.6)', 'Mean gap: ',two%gap
    print '(A,2F12.6)', 'Two-fold unexplained/explained: ',two%unexplained,two%explained
    print '(A,3F12.6)', 'Three-fold endowments/coefficients/interaction: ', &
        three%endowments,three%coefficients,three%interaction
    print '(A)', 'OAXACA EXAMPLE PASSED'
end program oaxaca_example
