program genpareto_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : pot_fit, pot_results, pot_threshold_diagnostics, pot_threshold_result, genpareto_ppf
    implicit none
    integer, parameter :: n = 500
    real(dp) :: losses(n), probabilities(n), thresholds(3)
    type(pot_results) :: model
    type(pot_threshold_result), allocatable :: diagnostics(:)
    integer :: i
    ! Deterministic synthetic losses; use observed loss data in applications.
    probabilities = [( (real(i,dp)-0.5_dp)/real(n,dp), i=1,n )]
    losses = genpareto_ppf(probabilities,0.25_dp,2.0_dp)
    thresholds = genpareto_ppf([0.80_dp,0.85_dp,0.90_dp],0.25_dp,2.0_dp)
    diagnostics = pot_threshold_diagnostics(losses,thresholds)
    print '(a)', 'Threshold    Count    Mean excess     Shape     Modified scale'
    do i=1,size(diagnostics)
        model = diagnostics(i)%model
        print '(f10.4,i9,3f15.5)', model%threshold,model%nexceed,diagnostics(i)%empirical_mean_excess, &
            model%fit%shape,diagnostics(i)%modified_scale
    end do
    model = pot_fit(losses,thresholds(2))
    if (.not. model%fit%converged) error stop 'POT fit failed'
    print '(a,f12.5)', '99% value at risk:       ',model%var(0.99_dp)
    print '(a,f12.5)', '99% expected shortfall: ',model%expected_shortfall(0.99_dp)
    print '(a,f12.5)', '100-observation level:  ',model%return_level(100.0_dp)
end program genpareto_example
