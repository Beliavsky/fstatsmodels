! SPDX-License-Identifier: MIT
! v0.53: simultaneous Monte Carlo error control over adaptively selected nulls.
program test_count_simultaneous_mc
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set, &
        count_parametric_lr_results, count_mc_sequential_bounds, count_mc_alpha_spend
    implicit none
    integer, parameter :: dp=real64, nzi=240, nh=360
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
    type(zero_inflated_results) :: zip
    type(hurdle_results) :: hp
    type(count_bootstrap_confidence_set) :: ci,ci_repeat,ci_pointwise,ci_hoeffding,ci_bad,ci_hurdle
    type(count_parametric_lr_results) :: single
    real(dp) :: x(nzi,3),z(nzi,2),xh(nh,3),grid(3),hgrid(3)
    real(dp) :: delta,alloc_sum,lower,upper,t
    integer :: i,j,k
    delta=0.05_dp
    call close(count_mc_alpha_spend(1,delta),0.5_dp*delta,1.0e-15_dp)
    call close(count_mc_alpha_spend(2,delta),delta/6.0_dp,1.0e-15_dp)
    call close(count_mc_alpha_spend(3,delta),delta/12.0_dp,1.0e-15_dp)
    if (count_mc_alpha_spend(0,delta)/=0.0_dp .or. &
        count_mc_alpha_spend(1,-0.5_dp)/=0.0_dp) &
        error stop 'Invalid familywise alpha-spending input not rejected'
    alloc_sum=0.0_dp
    do j=1,100000
        alloc_sum=alloc_sum+count_mc_alpha_spend(j,delta)
    end do
    call close(alloc_sum,delta*100000.0_dp/100001.0_dp,2.0e-13_dp)
    if (alloc_sum>delta) error stop 'Alpha-spending exceeds total MC risk'
    ! At every evaluation order j the beta-mixture CS uses delta_j, and
    ! must therefore become wider for later, more conservatively allocated nulls.
    call count_mc_sequential_bounds(4,39,0,lower,upper,mc_error_rate=count_mc_alpha_spend(1,delta))
    if (lower>=upper) error stop 'Degenerate first MC confidence sequence'
    call close(lower,0.01032300994003046_dp,1.0e-12_dp)
    call close(upper,0.3350814683866014_dp,1.0e-12_dp)
    call check_later_bounds(lower,upper,count_mc_alpha_spend(5,delta))
    call count_mc_sequential_bounds(4,39,0,lower,upper, &
        mc_error_rate=count_mc_alpha_spend(3,delta))
    call close(lower,0.006369703290791391_dp,1.0e-12_dp)
    call close(upper,0.37665126092029566_dp,1.0e-12_dp)

    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    zip=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (zip%status/=0) error stop 'ZIP fit unsuccessful'
    grid=zip%params(4)+zip%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*zip%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=delta)
    call verify_metadata(ci,delta)
    if (ci%n_refinements<1) error stop 'ZIP midpoint refinement was not exercised'
    ! Every valid null's sequential bounds are recomputed using the *assigned*
    ! budget, not the original unadjusted pointwise budget.
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) cycle
        call count_mc_sequential_bounds(ci%n_extreme(i),ci%n_reps_used(i), &
            ci%n_failed_reps(i),lower,upper, &
            method=ci%mc_sequence,mc_error_rate=ci%mc_null_error_rate(i))
        call close(ci%mc_seq_ci_lower(i),lower,2.0e-14_dp)
        call close(ci%mc_seq_ci_upper(i),upper,2.0e-14_dp)
        if (ci%decision_uncertain(i).neqv.(lower<=0.20_dp.and.upper>=0.20_dp)) &
            error stop 'Simultaneous decision uncertainty inconsistent with CS'
        ! A one-shot bootstrap with the exposed null-specific seed must match
        ! the continuation's Bernoulli draws and LR test exactly.
        single=zip%parametric_lr_bootstrap(4,null_value=ci%null_grid(i), &
            n_reps=ci%n_reps_used(i),seed=ci%mc_stream_seed(i), &
            confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp)
        if (single%status/=0 .or. single%n_extreme/=ci%n_extreme(i) .or. &
            single%n_success/=ci%n_success(i) .or. single%pvalue/=ci%pvalues(i)) &
            error stop 'Batched null-specific bootstrap differs from one-shot draws'
    end do
    ci_repeat=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*zip%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=delta)
    if (any(ci_repeat%null_grid/=ci%null_grid) .or. &
        any(ci_repeat%mc_evaluation_order/=ci%mc_evaluation_order) .or. &
        any(ci_repeat%mc_stream_seed/=ci%mc_stream_seed) .or. &
        any(ci_repeat%mc_null_error_rate/=ci%mc_null_error_rate) .or. &
        any(ci_repeat%n_reps_used/=ci%n_reps_used) .or. &
        any(ci_repeat%test_status/=ci%test_status)) &
        error stop 'Simultaneous bootstrap is not reproducible'
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) cycle
        if (ci_repeat%pvalues(i)/=ci%pvalues(i)) &
            error stop 'Simultaneous null p-values are not reproducible'
    end do
    ci_pointwise=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=10)
    if (ci_pointwise%mc_control/='pointwise') error stop 'Pointwise default changed'
    if (any(ci_pointwise%mc_null_error_rate/=delta)) &
        error stop 'Pointwise MC risk unexpectedly allocated across nulls'
    ci_hoeffding=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',mc_sequence='hoeffding',mc_error_rate=delta)
    call verify_metadata(ci_hoeffding,delta)
    if (any(ci_hoeffding%test_status/=0)) &
        error stop 'Simultaneous finite-look Hoeffding null fit failed'
    do i=1,ci_hoeffding%n_evaluated
        call count_mc_sequential_bounds(ci_hoeffding%n_extreme(i), &
            ci_hoeffding%n_reps_used(i),ci_hoeffding%n_failed_reps(i), &
            lower,upper,method='hoeffding',mc_error_rate=ci_hoeffding%mc_null_error_rate(i),nlooks=1)
        call close(ci_hoeffding%mc_seq_ci_lower(i),lower,2.0e-14_dp)
        call close(ci_hoeffding%mc_seq_ci_upper(i),upper,2.0e-14_dp)
    end do
    ci_bad=zip%parametric_lr_confidence_set(4,grid,n_reps=19, &
        mc_control='simultaneous')
    if (ci_bad%status==0 .or. allocated(ci_bad%null_grid)) &
        error stop 'Simultaneous control without adaptive_reps accepted'
    ci_bad=zip%parametric_lr_confidence_set(4,grid,n_reps=19, &
        adaptive_reps=.true.,mc_control='not_a_mode')
    if (ci_bad%status==0 .or. allocated(ci_bad%null_grid)) &
        error stop 'Invalid Monte Carlo control mode accepted'

    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    hp=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hp%status/=0) error stop 'Hurdle fit unsuccessful'
    hgrid=hp%params(5)+hp%bse(5)*[-2.5_dp,0.0_dp,2.5_dp]
    ci_hurdle=hp%parametric_lr_confidence_set(5,hgrid,n_reps=19,seed=19847, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',mc_error_rate=delta)
    call verify_metadata(ci_hurdle,delta)
    if (any(ci_hurdle%test_status/=0)) error stop 'Hurdle simultaneous fit failed'
    print '(a,i0,a,i0,a,f9.6)', &
        'Simultaneous MC regression passed; ZIP nulls=',ci%n_evaluated, &
        ', total attempts=',ci%n_total_simulations,', allocated risk=', &
        sum(ci%mc_null_error_rate)
contains
    subroutine close(value,expected,tolerance)
        real(dp), intent(in) :: value        !! computed value
        real(dp), intent(in) :: expected     !! independent reference
        real(dp), intent(in) :: tolerance    !! comparison absolute tolerance
        if (.not.ieee_is_finite(value) .or. abs(value-expected)>tolerance) then
            print *, 'actual / expected',value,expected
            error stop 'Numerical reference mismatch'
        end if
    end subroutine close
    subroutine check_later_bounds(first_l,first_u,small_risk)
        real(dp), intent(in) :: first_l    !! earlier less conservative bound
        real(dp), intent(in) :: first_u    !! earlier less conservative bound
        real(dp), intent(in) :: small_risk !! later risk allocation
        real(dp) :: later_l,later_u       !! more conservative bounds
        call count_mc_sequential_bounds(4,39,0,later_l,later_u,mc_error_rate=small_risk)
        if (later_l>=first_l .or. later_u<=first_u) &
            error stop 'Familywise alpha spending did not widen CS'
    end subroutine check_later_bounds
    subroutine verify_metadata(result,family_risk)
        type(count_bootstrap_confidence_set), intent(in) :: result !! inversion diagnostics
        real(dp), intent(in) :: family_risk !! requested total anytime risk
        integer :: k,j,m
        real(dp) :: total
        if (result%mc_control/='simultaneous' .or. .not.result%adaptive_replications) &
            error stop 'Simultaneous MC metadata missing'
        m=result%n_evaluated
        if (.not. allocated(result%mc_null_error_rate) .or. &
            .not. allocated(result%mc_evaluation_order) .or. &
            .not. allocated(result%mc_stream_seed)) &
            error stop 'Per-null MC allocation metadata not exposed'
        if (size(result%mc_null_error_rate)/=m .or. &
            size(result%mc_evaluation_order)/=m .or. &
            size(result%mc_stream_seed)/=m) &
            error stop 'Per-null MC diagnostics have incorrect size'
        if (.not. allocated(result%mc_certified_accept) .or. &
            .not. allocated(result%mc_certified_reject)) &
            error stop 'Certified Monte Carlo decisions not exposed'
        if (size(result%mc_certified_accept)/=m .or. size(result%mc_certified_reject)/=m) &
            error stop 'Certified decisions have incorrect dimension'
        do k=1,m
            if (result%test_status(k)/=0) then
                if (result%mc_certified_accept(k) .or. result%mc_certified_reject(k)) &
                    error stop 'Failed refit incorrectly certified'
                cycle
            end if
            if (result%mc_certified_accept(k).neqv.(result%mc_seq_ci_lower(k)>0.20_dp)) &
                error stop 'Incorrect certified acceptance'
            if (result%mc_certified_reject(k).neqv.(result%mc_seq_ci_upper(k)<0.20_dp)) &
                error stop 'Incorrect certified rejection'
            if (result%decision_uncertain(k).eqv. &
                (result%mc_certified_accept(k).or.result%mc_certified_reject(k))) &
                error stop 'Certification contradicts uncertainty status'
        end do
        total=0.0_dp
        do k=1,m
            j=result%mc_evaluation_order(k)
            if (j<1 .or. j>m) error stop 'Invalid null evaluation order'
            if (count(result%mc_evaluation_order==j)/=1) &
                error stop 'Duplicate or lost evaluation serial during refinement'
            if (result%mc_stream_seed(k)<1 .or. result%mc_stream_seed(k)>=2147483647) &
                error stop 'Invalid Park-Miller stream seed'
            if (count(result%mc_stream_seed==result%mc_stream_seed(k))/=1) &
                error stop 'Null-specific streams are not distinct'
            call close(result%mc_null_error_rate(k),count_mc_alpha_spend(j,family_risk),1.0e-15_dp)
            total=total+result%mc_null_error_rate(k)
        end do
        if (total>family_risk*(1.0_dp+1.0e-12_dp)) &
            error stop 'Global MC risk budget exceeded'
        if (result%n_mc_resolved/=count(.not.result%decision_uncertain.and.result%test_status==0)) &
            error stop 'Resolved-null diagnostic is inconsistent'
    end subroutine verify_metadata
end program test_count_simultaneous_mc
