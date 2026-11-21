! SPDX-License-Identifier: MIT
! v0.55: shared bootstrap budget across all evaluated null hypotheses.
program test_count_global_budget
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set
    implicit none
    integer, parameter :: dp=real64,nzi=240,nh=360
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
    integer, parameter :: count_hp(nh)=[ &
        0, 1, 0, 0, 0, 1, 2, 1, 0, 2, 0, 0, 2, 2, 2, &
        1, 2, 3, 2, 2, 0, 0, 3, 2, 0, 2, 1, 3, 4, 1, &
        2, 4, 2, 5, 1, 0, 3, 6, 5, 0, 4, 1, 0, 4, 3, &
        4, 1, 2, 4, 4, 4, 1, 2, 2, 5, 4, 5, 2, 3, 1, &
        0, 1, 3, 2, 2, 3, 2, 0, 5, 0, 4, 2, 0, 1, 2, &
        0, 2, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 1, 2, &
        1, 0, 1, 3, 2, 4, 0, 1, 0, 0, 0, 0, 0, 0, 0, &
        0, 2, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, &
        1, 1, 1, 2, 0, 0, 0, 0, 1, 0, 1, 1, 1, 2, 0, &
        0, 3, 3, 1, 0, 1, 1, 0, 0, 2, 1, 6, 0, 2, 3, &
        1, 3, 4, 4, 2, 3, 1, 1, 1, 2, 4, 3, 4, 2, 5, &
        1, 7, 4, 6, 4, 1, 0, 3, 5, 5, 3, 3, 6, 4, 5, &
        2, 9, 6, 8, 2, 4, 5, 5, 5, 3, 0, 0, 3, 8, 2, &
        2, 0, 7, 1, 4, 0, 3, 3, 2, 1, 1, 0, 5, 2, 0, &
        2, 0, 0, 1, 1, 1, 0, 0, 2, 0, 2, 2, 2, 2, 1, &
        0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 2, 1, 0, &
        0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, &
        1, 1, 1, 1, 1, 0, 0, 1, 2, 0, 4, 0, 1, 0, 1, &
        0, 0, 3, 0, 2, 0, 3, 3, 3, 0, 2, 2, 2, 3, 4, &
        5, 2, 2, 2, 2, 1, 1, 3, 7, 6, 0, 3, 2, 3, 3, &
        2, 1, 3, 4, 3, 1, 4, 4, 6, 6, 9, 6, 3, 3, 2, &
        5, 0, 2, 2, 3, 4, 2, 4, 5, 2, 3, 2, 5, 1, 2, &
        4, 1, 2, 2, 1, 0, 3, 0, 7, 1, 4, 5, 1, 3, 5, &
        1, 1, 3, 4, 1, 2, 4, 1, 1, 2, 0, 2, 0, 0, 1 &
        ]
    real(dp) :: x(nzi,3),z(nzi,2),grid(3),xh(nh,3),hgrid(3),t
    integer :: i
    type(zero_inflated_results) :: fit
    type(hurdle_results) :: hurdle
    type(count_bootstrap_confidence_set) :: short,medium,again,ample,reference,bad,ci_hurdle
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP regression failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ! A shared budget exactly equal to the three pilot costs permits no extra
    ! draws or midpoint nulls, and does not fabricate certified boundaries.
    short=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=57)
    call check_budget(short,57)
    if (short%n_total_simulations/=57 .or. short%n_evaluated/=3) &
        error stop 'Pilot-only global budget did not preserve the three fixed initial tests'
    if (.not.short%global_budget_exhausted .or. short%total_reps_remaining/=0) &
        error stop 'Pilot-only budget must be exhausted'
    ! The pilot-only cap excludes all 10-rep continuation batches.
    if (short%n_priority_batches/=0) error stop 'Shared cap was exceeded by a continuation batch'
    medium=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=120)
    call check_budget(medium,120)
    if (medium%n_priority_batches<1) error stop 'No shared-budget continuation prioritized'
    if (medium%n_budget_skipped_refinements<1 .or. medium%n_evaluated<4) &
        error stop 'Insufficient budget must block midpoint pilots, not create partial tests'
    if (medium%status==0) error stop 'Unresolved shared-budget CI incorrectly declared complete'
    again=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=120)
    if (size(medium%null_grid)/=size(again%null_grid)) error stop 'Shared-budget grid is nondeterministic'
    if (any(medium%null_grid/=again%null_grid) .or. any(medium%n_extreme/=again%n_extreme) .or. &
        any(medium%n_reps_used/=again%n_reps_used) .or. &
        any(medium%mc_evaluation_order/=again%mc_evaluation_order) .or. &
        any(medium%mc_stream_seed/=again%mc_stream_seed) .or. &
        any(medium%mc_certified_accept.neqv.again%mc_certified_accept)) &
        error stop 'Shared-budget continuation RNG streams are not deterministic'
    ! A nonbinding global budget should reproduce certified accepted grid and
    ! the uncapped model, while conserving its own accounting diagnostics.
    reference=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp,certification_aware=.true.)
    ample=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=1000)
    call check_budget(ample,1000)
    if (size(ample%null_grid)/=size(reference%null_grid)) error stop 'Ample cap changed null-grid size'
    if (any(ample%null_grid/=reference%null_grid) .or. &
        any(ample%n_reps_used/=reference%n_reps_used) .or. &
        any(ample%mc_certified_accept.neqv.reference%mc_certified_accept)) &
        error stop 'Nonbinding shared cap changed certified inference'
    ! An insufficient initial-grid budget must be rejected, never silently
    ! shrink the pilot sample or report fewer tests than the supplied grid.
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        mc_control='simultaneous',certification_aware=.true.,max_total_reps=56)
    if (bad%status==0 .or. allocated(bad%null_grid)) error stop 'Insufficient pilot budget accepted'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19,max_total_reps=80)
    if (bad%status==0 .or. allocated(bad%null_grid)) error stop 'Nonadaptive shared budget accepted'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19,adaptive_reps=.true., &
        mc_control='simultaneous',max_total_reps=80)
    if (bad%status==0 .or. allocated(bad%null_grid)) error stop 'Noncertified shared budget accepted'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19,adaptive_reps=.true., &
        certification_aware=.true.,max_total_reps=80)
    if (bad%status==0 .or. allocated(bad%null_grid)) error stop 'Pointwise shared budget accepted'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19,adaptive_reps=.true., &
        mc_control='simultaneous',certification_aware=.true.,max_total_reps=100000001)
    if (bad%status==0 .or. allocated(bad%null_grid)) error stop 'Oversized shared cap accepted'
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    hurdle=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hurdle%status/=0) error stop 'Hurdle model fit failed'
    hgrid=hurdle%params(5)+hurdle%bse(5)*[-2.5_dp,0.0_dp,2.5_dp]
    ci_hurdle=hurdle%parametric_lr_confidence_set(5,hgrid,n_reps=19,seed=19847, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=57)
    call check_budget(ci_hurdle,57)
    if (ci_hurdle%n_evaluated/=3 .or. any(ci_hurdle%test_status/=0)) &
        error stop 'Hurdle wrapper failed to forward shared cap'
    print '(a)', 'Shared global bootstrap budgets: ZIP and hurdle Poisson PASS'
    print '(a,i0,a,i0,a,i0)', 'ZIP short: ',short%n_total_simulations, &
        '; medium: ',medium%n_total_simulations,'; unlimited cap: ',ample%n_total_simulations
    print '(a,i0,a,i0)', 'Medium continuation batches: ',medium%n_priority_batches, &
        '; evaluated nulls: ',medium%n_evaluated
contains
    subroutine check_budget(result,cap)
        type(count_bootstrap_confidence_set), intent(in) :: result !! inversion with global budget
        integer, intent(in) :: cap !! shared max attempted samples
        if (.not.result%global_rep_budget.or.result%max_total_reps/=cap) &
            error stop 'Missing shared-budget result metadata'
        if (result%n_total_simulations>cap .or. result%n_total_simulations<0) &
            error stop 'Global bootstrap simulation budget exceeded'
        if (result%total_reps_remaining/=cap-result%n_total_simulations) &
            error stop 'Incorrect shared-budget remaining capacity'
        if (result%global_budget_exhausted.neqv.(result%n_total_simulations==cap)) &
            error stop 'Incorrect global-budget exhausted flag'
        if (result%n_total_simulations/=sum(result%n_reps_used)) &
            error stop 'Per-null simulation accounting inconsistent'
        if (any(result%n_reps_used>result%max_reps) .or. &
            any(result%n_reps_used<0)) error stop 'Per-null cap violated'
        if (sum(result%mc_null_error_rate)>result%mc_error_rate+1.0e-12_dp) &
            error stop 'Global MC error risk overspent'
        if (any(result%accepted.neqv.result%mc_certified_accept)) &
            error stop 'An uncertified null was included in the confidence set'
    end subroutine check_budget
end program test_count_global_budget
