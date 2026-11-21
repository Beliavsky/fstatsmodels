! SPDX-License-Identifier: MIT
! v0.53: simultaneous Monte Carlo confidence sequences over adaptive LR null grids.
program count_parametric_certified_refinement
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set
    implicit none
    integer, parameter :: dp=real64,nzi=240
    integer, parameter :: count_zip(nzi)=[ &
        1, 1, 3, 1, 0, 2, 0, 0, 0, 0, 4, 3, 0, 1, &
        1, 2, 0, 1, 2, 0, 2, 2, 0, 0, 3, 0, 3, 0, &
        0, 0, 1, 4, 1, 4, 5, 3, 0, 0, 0, 0, 0, 0, &
        0, 2, 0, 4, 1, 0, 0, 0, 4, 3, 5, 1, 0, 0, &
        1, 1, 0, 0, 1, 2, 0, 1, 0, 1, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 0, 2, 0, &
        0, 1, 1, 0, 1, 0, 1, 0, 2, 0, 0, 0, 0, 0, &
        0, 1, 0, 1, 0, 1, 2, 1, 1, 1, 0, 0, 0, 5, &
        4, 2, 3, 0, 2, 0, 6, 2, 0, 0, 0, 1, 5, 0, &
        4, 0, 0, 7, 0, 0, 0, 2, 3, 0, 0, 0, 0, 3, &
        0, 0, 4, 1, 2, 0, 1, 1, 0, 2, 4, 0, 0, 0, &
        0, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, &
        0, 1, 0, 1, 0, 0, 1, 2, 0, 2, 0, 1, 3, 0, &
        0, 1, 0, 0, 0, 0, 1, 2, 0, 0, 2, 0, 0, 1, &
        0, 2, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 3, &
        1, 4, 0, 4, 3, 0, 4, 0, 0, 3, 0, 0, 0, 2, &
        0, 2, 0, 2, 4, 2, 0, 0, 0, 2, 0, 0, 0, 0, &
        0, 0     ]
    real(dp) :: x(nzi,3),z(nzi,2),grid(3),t
    integer :: i
    type(zero_inflated_results) :: fit
    type(count_bootstrap_confidence_set) :: ci,legacy
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP example fit failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=fit%parametric_lr_confidence_set(4,grid, &
        confidence_level=0.80_dp,n_reps=19,seed=76543, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_sequence='beta_mixture',mc_control='simultaneous', &
        mc_error_rate=0.05_dp,max_iter=250,tol=1.0e-4_dp, &
        certification_aware=.true.)
    if (.not. allocated(ci%mc_evaluation_order)) error stop 'No simultaneous MC output'
    legacy=fit%parametric_lr_confidence_set(4,grid, &
        confidence_level=0.80_dp,n_reps=19,seed=76543, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_sequence='beta_mixture',mc_control='simultaneous', &
        mc_error_rate=0.05_dp,max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Certified-boundary parametric LR inversion (v0.54)'
    print '(a,i0,a,i0)', 'Legacy attempted simulations: ',legacy%n_total_simulations, &
        '; certified-boundary mode: ',ci%n_total_simulations
    print '(a,i0,a,i0,a,i0)', 'Initial nulls: ',size(grid),', evaluated: ',ci%n_evaluated, &
        ', inserted: ',ci%n_refinements
    print '(a,f8.5,a,f8.5)', 'Total MC error budget: ',ci%mc_error_rate, &
        '; spent on evaluated nulls: ',sum(ci%mc_null_error_rate)
    print '(a,i0,a,i0)', 'MC-certified decisions: ',ci%n_mc_resolved, &
        '; undecided at simulation cap: ',ci%n_budget_exhausted
    print '(a,i0)', 'Total simulated datasets: ',ci%n_total_simulations
    print '(a)', '    Null     Order   MC risk   Samples  p-value   Lower CS   Upper CS   Certified'
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) then
            print '(f10.5,2x,a)',ci%null_grid(i),'null fit failed'
        else
            print '(f10.5,i6,f10.5,i9,3f11.5,2x,a)',ci%null_grid(i), &
                ci%mc_evaluation_order(i),ci%mc_null_error_rate(i),ci%n_reps_used(i), &
                ci%pvalues(i),ci%mc_seq_ci_lower(i),ci%mc_seq_ci_upper(i), &
                certified_label(ci%mc_certified_accept(i),ci%mc_certified_reject(i))
        end if
    end do
    print '(a,i0,a,i0)', 'Priority batches: ',ci%n_priority_batches, &
        '; provisional boundary comparisons blocked: ',ci%n_blocked_refinements
    print '(a,i0,a,i0)', 'Certified brackets: ',ci%n_certified_boundaries, &
        '; blocked brackets: ',ci%n_blocked_boundaries
    print '(a)',trim(ci%message)
    print '(a)', 'MC certification controls simulation decisions, not model/coverage approximation.'
contains
    pure function certified_label(accepted,rejected) result(name)
        logical, intent(in) :: accepted !! CS entirely above test alpha
        logical, intent(in) :: rejected !! CS entirely below test alpha
        character(len=6) :: name      !! classification
        name='open'
        if (accepted) name='accept'
        if (rejected) name='reject'
    end function certified_label
end program count_parametric_certified_refinement
