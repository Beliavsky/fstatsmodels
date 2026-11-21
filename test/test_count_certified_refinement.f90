! SPDX-License-Identifier: MIT
! v0.53: simultaneous Monte Carlo confidence sequences over adaptive LR null grids.
program test_count_certified_refinement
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
    integer :: i, j, left, right, k
    type(zero_inflated_results) :: fit
    type(count_bootstrap_confidence_set) :: ci, again, legacy, bad, certified,ci_hurdle
    type(hurdle_results) :: hurdle
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP fit failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=fit%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.)
    call verify(ci)
    if (ci%n_priority_batches<1) error stop 'No uncertain boundary was prioritized'
    if (ci%n_blocked_refinements<1) error stop 'No uncertified boundary refinement blocked'
    if (ci%n_blocked_boundaries<1) error stop 'No unresolved boundary was withheld'
    if (ci%status==0) error stop 'Uncertified confidence boundaries incorrectly declared complete'
    if (ci%n_refinements/=2 .or. ci%n_evaluated/=5) &
        error stop 'Certified ZIP example changed refinement count'
    if (ci%n_total_simulations/=165) error stop 'Certified ZIP simulation budget changed'
    if (ci%n_certified_boundaries/=0) error stop 'Uncertified ZIP bracket reported as certified'
    ! A deliberately coarse grid with two fully certified opposite edges
    ! must still produce finite, correctly oriented confidence-set brackets.
    certified=fit%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=5.0_dp*fit%bse(4),max_refinements=0, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.)
    if (certified%status/=0 .or. certified%n_certified_boundaries/=2 .or. &
        certified%n_blocked_boundaries/=0 .or. .not.certified%resolution_met .or. &
        certified%n_evaluated/=3 .or. certified%n_total_simulations/=87) &
        error stop 'Fully certified coarse confidence-set brackets not recognized'
    if (.not.all(ieee_is_finite(certified%lower_bracket)) .or. &
        .not.all(ieee_is_finite(certified%upper_bracket))) &
        error stop 'Certified interval has missing/nonfinite boundaries'
    if (abs(certified%lower_bracket(1,1)-grid(1))>1.0e-12_dp .or. &
        abs(certified%lower_bracket(1,2)-grid(2))>1.0e-12_dp .or. &
        abs(certified%upper_bracket(1,1)-grid(2))>1.0e-12_dp .or. &
        abs(certified%upper_bracket(1,2)-grid(3))>1.0e-12_dp) &
        error stop 'Certified coarse interval brackets contain wrong nulls'
    ! Changing an existing seed stream during cached continuation would cause
    ! the second call to differ. Check every exposed count and p-value.
    again=fit%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.)
    if (any(again%null_grid/=ci%null_grid) .or. any(again%n_extreme/=ci%n_extreme) .or. &
        any(again%n_reps_used/=ci%n_reps_used) .or. &
        any(again%mc_evaluation_order/=ci%mc_evaluation_order) .or. &
        any(again%mc_stream_seed/=ci%mc_stream_seed) .or. &
        any(again%mc_certified_accept.neqv.ci%mc_certified_accept)) &
        error stop 'Certification-aware inversion is not deterministic'
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) cycle
        if (ci%pvalues(i)/=again%pvalues(i)) error stop 'Cached bootstrap p-values changed'
    end do
    legacy=fit%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp)
    if (legacy%certification_aware .or. allocated(legacy%provisional_accepted)) &
        error stop 'Legacy inversion behavior did not remain the default'
    if (legacy%n_refinements/=4 .or. legacy%n_total_simulations/=233) &
        error stop 'Legacy results changed after certification-aware addition'
    if (legacy%n_total_simulations<=ci%n_total_simulations) &
        error stop 'Certification-aware refinement did not save simulations'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19, &
        certification_aware=.true.,adaptive_reps=.true.)
    if (bad%status==0 .or. allocated(bad%null_grid)) &
        error stop 'Pointwise MC control incorrectly accepted certification_aware'
    bad=fit%parametric_lr_confidence_set(4,grid,n_reps=19, &
        certification_aware=.true.,mc_control='simultaneous')
    if (bad%status==0 .or. allocated(bad%null_grid)) &
        error stop 'Nonadaptive MC incorrectly accepted certification_aware'
    ! The censored-Poisson/Poisson hurdle wrapper must pass the same
    ! certification-aware option through to the shared confidence-set engine.
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    hurdle=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hurdle%status/=0) error stop 'Hurdle Poisson fit failed'
    hgrid=hurdle%params(5)+hurdle%bse(5)*[-2.5_dp,0.0_dp,2.5_dp]
    ci_hurdle=hurdle%parametric_lr_confidence_set(5,hgrid,n_reps=19,seed=19847, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.)
    if (.not.ci_hurdle%certification_aware .or. .not.allocated(ci_hurdle%provisional_accepted) .or. &
        ci_hurdle%n_evaluated/=3 .or. any(ci_hurdle%test_status/=0) .or. &
        any(ci_hurdle%accepted.neqv.ci_hurdle%mc_certified_accept)) &
        error stop 'Hurdle Poisson certification-aware option failed'
    print '(a)', 'Certified refinement: ZIP and hurdle Poisson boundary guards PASS' 
contains
    subroutine verify(result)
        type(count_bootstrap_confidence_set), intent(in) :: result !! fitted grid and certificates
        integer :: k,j,left,right
        if (.not.result%certification_aware .or. result%mc_control/='simultaneous') &
            error stop 'Certifying mode metadata missing'
        if (.not. allocated(result%provisional_accepted)) &
            error stop 'Provisional diagnostic classifications missing'
        if (any(result%accepted.neqv.result%mc_certified_accept)) &
            error stop 'Certified public confidence-set membership is inconsistent'
        if (any(result%mc_certified_accept.and.result%mc_certified_reject)) &
            error stop 'Null simultaneously certified accepted and rejected'
        if (result%n_evaluated/=size(result%provisional_accepted)) &
            error stop 'Provisional classification size wrong'
        if (result%n_mc_uncertain<1) &
            error stop 'Expected unresolved Monte Carlo decisions not tested'
        if (result%resolution_met) error stop 'Uncertified boundary falsely met resolution target'
        if (result%n_priority_batches<=0) error stop 'Priority resampling not exercised'
        do k=1,result%n_components
            left=0
            right=0
            do j=1,result%n_evaluated
                if (result%null_grid(j)==result%grid_lower(k)) left=j
                if (result%null_grid(j)==result%grid_upper(k)) right=j
            end do
            if (left==0 .or. right==0) error stop 'Wrong confidence-set component endpoints'
            if (left>1) then
                if (all(ieee_is_finite(result%lower_bracket(k,:)))) then
                    if (.not.result%mc_certified_reject(left-1) .or. &
                        .not.result%mc_certified_accept(left)) &
                        error stop 'Left bracket uses an uncertified decision'
                end if
            end if
            if (right<result%n_evaluated) then
                if (all(ieee_is_finite(result%upper_bracket(k,:)))) then
                    if (.not.result%mc_certified_reject(right+1) .or. &
                        .not.result%mc_certified_accept(right)) &
                        error stop 'Right bracket uses an uncertified decision'
                end if
            end if
        end do
    end subroutine verify
end program test_count_certified_refinement
