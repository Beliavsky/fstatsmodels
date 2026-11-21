! SPDX-License-Identifier: MIT
! v0.50: grid inversion of simulated-outcome LR tests and MC uncertainty.
program test_count_parametric_ci
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set, count_parametric_lr_results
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
    integer, parameter :: count_zinb(nzi)=[ &
        0, 0, 0, 0, 1, 0, 0, 2, 0, 2, 2, 2, 0, 4, &
        1, 2, 2, 0, 3, 3, 0, 1, 0, 0, 1, 0, 0, 3, &
        5, 3, 4, 2, 5, 0, 0, 0, 7, 0, 12, 0, 0, 2, &
        3, 0, 2, 1, 0, 3, 3, 0, 0, 5, 0, 0, 0, 0, &
        0, 3, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 2, 0, &
        3, 0, 0, 1, 0, 0, 0, 0, 0, 3, 1, 3, 1, 1, &
        0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 6, &
        2, 13, 0, 0, 0, 0, 0, 4, 20, 6, 4, 0, 8, 2, &
        3, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 1, 3, &
        0, 3, 0, 1, 0, 0, 0, 0, 5, 2, 2, 1, 2, 0, &
        5, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, &
        3, 0, 0, 1, 2, 1, 0, 0, 0, 0, 1, 0, 0, 1, &
        0, 1, 1, 1, 0, 0, 2, 1, 1, 0, 1, 1, 0, 0, &
        0, 0, 3, 0, 0, 0, 2, 0, 2, 0, 0, 5, 5, 0, &
        0, 0, 1, 0, 0, 0, 7, 10, 2, 0, 0, 3, 10, 2, &
        0, 0, 0, 2, 0, 9, 0, 1, 0, 2, 0, 0, 0, 2, &
        0, 4     ]
    integer, parameter :: count_hnb(nh)=[ &
        0, 1, 0, 5, 2, 0, 3, 6, 0, 0, 0, 1, 0, 2, 1, &
        0, 0, 3, 0, 1, 2, 2, 0, 1, 0, 14, 10, 0, 0, 10, &
        2, 2, 0, 9, 6, 5, 3, 0, 10, 0, 7, 0, 0, 8, 3, &
        0, 0, 8, 2, 8, 5, 0, 5, 10, 3, 0, 1, 6, 13, 5, &
        2, 1, 16, 7, 1, 3, 2, 0, 1, 5, 2, 0, 3, 2, 3, &
        0, 1, 0, 3, 0, 0, 2, 1, 0, 4, 0, 3, 0, 4, 1, &
        1, 0, 2, 2, 0, 0, 0, 0, 0, 2, 0, 0, 7, 2, 0, &
        0, 0, 0, 5, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, &
        0, 4, 1, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 8, 0, &
        0, 1, 0, 1, 0, 1, 0, 0, 1, 3, 8, 3, 0, 1, 6, &
        0, 0, 3, 1, 12, 5, 0, 4, 4, 1, 2, 3, 3, 4, 1, &
        2, 3, 5, 7, 4, 0, 6, 1, 8, 1, 2, 5, 10, 9, 13, &
        0, 1, 2, 40, 2, 7, 4, 7, 5, 1, 11, 11, 7, 2, 2, &
        0, 0, 2, 1, 9, 4, 1, 8, 2, 13, 2, 4, 3, 1, 16, &
        0, 0, 0, 0, 4, 0, 1, 0, 1, 3, 1, 2, 1, 0, 3, &
        1, 1, 2, 0, 0, 0, 2, 1, 0, 0, 0, 0, 2, 0, 0, &
        0, 1, 0, 1, 2, 3, 0, 0, 0, 5, 2, 2, 0, 0, 0, &
        1, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 6, 0, 2, &
        1, 1, 4, 1, 4, 0, 3, 3, 2, 2, 0, 1, 3, 0, 2, &
        4, 1, 2, 3, 3, 2, 8, 5, 0, 1, 0, 6, 3, 8, 2, &
        4, 10, 32, 2, 0, 0, 5, 20, 4, 9, 0, 10, 5, 14, 2, &
        0, 10, 3, 1, 19, 1, 4, 0, 6, 0, 11, 1, 1, 3, 4, &
        0, 1, 13, 2, 1, 0, 4, 2, 9, 1, 11, 11, 0, 0, 16, &
        0, 0, 1, 1, 1, 1, 4, 1, 0, 2, 2, 1, 1, 2, 0 &
        ]
    real(dp) :: x(nzi,3),z(nzi,2),xh(nh,3),t,grid(3),grid_h(3),grid_alpha(3),level,se
    integer :: i,j
    type(zero_inflated_results) :: zip,zinb
    type(hurdle_results) :: hp
    type(count_bootstrap_confidence_set) :: ci,ci2,ci_grid,invalid
    type(count_parametric_lr_results) :: b,b2
    level=0.80_dp
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    zip=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (zip%status/=0) error stop 'ZIP initial fit failed'
    b=zip%parametric_lr_bootstrap(4,null_value=zip%params(4),n_reps=39, &
        seed=76543,confidence_level=level,max_iter=250,tol=1.0e-4_dp)
    if (b%status/=0 .or. b%n_success/=39) error stop 'Parametric LR at MLE failed'
    if (b%observed_lr>1.0e-5_dp) error stop 'LR at MLE is nonzero'
    if (b%n_extreme<0 .or. b%n_extreme>b%n_success) error stop 'Invalid exceedance count'
    if (abs(b%pvalue-real(1+b%n_extreme,dp)/real(1+b%n_success,dp))>1.0e-15_dp) &
        error stop 'Incorrect Monte Carlo p-value'
    if (abs(b%pvalue_resolution-1.0_dp/40.0_dp)>1.0e-15_dp) &
        error stop 'Incorrect MC p-value resolution'
    se=(real(b%n_extreme,dp)+0.5_dp)/real(b%n_success+1,dp)
    se=sqrt(se*(1.0_dp-se)/real(b%n_success+1,dp))
    if (abs(b%mc_standard_error-se)>1.0e-14_dp) error stop 'Incorrect MC SE'
    if (b%mc_ci_lower<0.0_dp .or. b%mc_ci_upper>1.0_dp .or. &
        b%mc_ci_lower>b%mc_ci_upper) error stop 'Bad Wilson interval'
    if (b%n_extreme==39) then
        ! 95% Wilson for 39 successes / 39 draws (SciPy binomtest reference).
        if (abs(b%mc_ci_lower-0.9103331462924286_dp)>1.0e-12_dp) &
            error stop 'Wilson lower limit disagrees with SciPy'
        if (abs(b%mc_ci_upper-1.0_dp)>1.0e-14_dp) error stop 'Wilson upper limit wrong'
    end if
    b2=zip%parametric_lr_bootstrap(4,null_value=zip%params(4),n_reps=39, &
        seed=76543,confidence_level=level,max_iter=250,tol=1.0e-4_dp)
    if (any(b%bootstrap_lr/=b2%bootstrap_lr) .or. b%mc_ci_lower/=b2%mc_ci_lower) &
        error stop 'LR MC diagnostics not reproducible'
    grid=zip%params(4)+zip%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci_grid=zip%parametric_lr_confidence_set(4,grid,n_reps=39,seed=76543, &
        confidence_level=level,max_iter=250,tol=1.0e-4_dp)
    if (.not. allocated(ci_grid%pvalues)) error stop 'Parametric LR CI did not return grid'
    if (size(ci_grid%pvalues)/=3 .or. ci_grid%n_evaluated/=3 .or. &
        ci_grid%n_refinements/=0) error stop 'Parametric grid baseline incorrect'
    if (ci_grid%confidence_level/=level .or. ci_grid%test_method/='parametric_lr') &
        error stop 'Parametric LR CI metadata incorrect'
    do j=1,3
        if (ci_grid%test_status(j)/=0) cycle
        b=zip%parametric_lr_bootstrap(4,null_value=grid(j),n_reps=39,seed=76543, &
            confidence_level=level,max_iter=250,tol=1.0e-4_dp)
        if (b%status/=0) error stop 'Inversion/single-null status disagrees'
        if (ci_grid%pvalues(j)/=b%pvalue .or. ci_grid%n_extreme(j)/=b%n_extreme .or. &
            ci_grid%mc_standard_error(j)/=b%mc_standard_error .or. &
            ci_grid%mc_ci_lower(j)/=b%mc_ci_lower .or. ci_grid%mc_ci_upper(j)/=b%mc_ci_upper .or. &
            (ci_grid%decision_uncertain(j).eqv.b%decision_stable)) &
            error stop 'Inversion does not reproduce individual LR inference'
    end do
    ci=zip%parametric_lr_confidence_set(4,grid,n_reps=39,seed=76543, &
        confidence_level=level,boundary_tol=0.3_dp*zip%bse(4),max_refinements=4, &
        max_iter=250,tol=1.0e-4_dp)
    if (.not. allocated(ci%pvalues)) error stop 'Adaptive inversion did not return grid'
    if (size(ci%pvalues)/=ci%n_evaluated .or. size(ci%mc_ci_lower)/=ci%n_evaluated) &
        error stop 'Adaptive CI array dimension mismatch'
    if (ci%n_refinements<1) error stop 'No adaptive nulls evaluated despite boundary changes'
    if (ci%n_mc_uncertain>0 .and. ci%status==0) &
        error stop 'MC-ambiguous confidence set incorrectly returned OK status'
    if (ci%n_components>0 .and. ci%resolution_met) then
        do j=1,ci%n_components
            if (ci%lower_unbracketed(j) .or. ci%upper_unbracketed(j)) cycle
            if (ci%lower_bracket(j,2)-ci%lower_bracket(j,1)>ci%boundary_tol .or. &
                ci%upper_bracket(j,2)-ci%upper_bracket(j,1)>ci%boundary_tol) &
                error stop 'Parametric LR boundary brackets wider than requested'
        end do
    end if
    if (any(ci%null_grid(2:)-ci%null_grid(:size(ci%null_grid)-1)<=0.0_dp)) &
        error stop 'Adaptive null grid is not ordered'
    if (any(ci%test_status/=0)) then
        print *, 'Warning: failed null tests in adaptive ZIP inversion'
    else
        if (any(.not.ieee_is_finite(ci%pvalues))) error stop 'Nonfinite p-values at valid nulls'
    end if
    ci2=zip%parametric_lr_confidence_set(4,grid,n_reps=39,seed=76543, &
        confidence_level=level,boundary_tol=0.3_dp*zip%bse(4),max_refinements=4, &
        max_iter=250,tol=1.0e-4_dp)
    if (any(ci%null_grid/=ci2%null_grid) .or. any(ci%test_status/=ci2%test_status)) &
        error stop 'Adaptive parametric LR CI is not deterministic'
    if (any(ci%pvalues/=ci2%pvalues .and. ci%test_status==0)) &
        error stop 'Adaptive parametric p-values are not deterministic'
    invalid=zip%parametric_lr_confidence_set(4,[0.0_dp,1.0_dp,2.0_dp], &
        n_reps=19,confidence_level=1.0_dp)
    if (invalid%status==0) error stop 'Invalid confidence level accepted'
    invalid=zip%parametric_lr_confidence_set(4,[0.0_dp,0.0_dp,1.0_dp],n_reps=19)
    if (invalid%status==0) error stop 'Repeated null accepted'
    invalid=zip%parametric_lr_confidence_set(4,[0.0_dp,1.0_dp,2.0_dp], &
        n_reps=19,boundary_tol=-0.2_dp)
    if (invalid%status==0) error stop 'Negative boundary tolerance accepted'
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,exog_infl=z)
    if (zinb%status/=0) error stop 'ZINB fit failed in parametric inversion test'
    grid_alpha=zinb%alpha*[0.9_dp,1.0_dp,1.1_dp]
    ci_grid=zinb%parametric_lr_confidence_set(size(zinb%params),grid_alpha, &
        n_reps=19,seed=19361,confidence_level=level,max_iter=250,tol=1.0e-4_dp)
    if (.not. allocated(ci_grid%pvalues)) error stop 'Positive-dispersion ZINB grid not evaluated'
    if (ci_grid%test_status(2)/=0) error stop 'ZINB dispersion null at MLE failed'
    if (abs(ci_grid%null_grid(2)-zinb%alpha)>1.0e-12_dp) &
        error stop 'ZINB dispersion grid returned in log units'
    invalid=zinb%parametric_lr_confidence_set(size(zinb%params),[-1.0_dp,0.0_dp,1.0_dp],n_reps=19)
    if (invalid%status==0) error stop 'ZINB alpha <= 0 grid accepted'
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    hp=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hp%status/=0) error stop 'Hurdle initial fit failed'
    grid_h=hp%params(5)+hp%bse(5)*[-2.5_dp,0.0_dp,2.5_dp]
    ci_grid=hp%parametric_lr_confidence_set(5,grid_h,n_reps=19,seed=19847, &
        confidence_level=level,max_iter=250,tol=1.0e-4_dp)
    if (.not. allocated(ci_grid%pvalues)) error stop 'Hurdle parametric LR inversion failed'
    if (size(ci_grid%null_grid)/=3 .or. ci_grid%test_method/='parametric_lr') &
        error stop 'Hurdle parametric LR results wrong'
    if (ci_grid%test_status(2)/=0) error stop 'Hurdle null at MLE did not converge'
    print '(a,i0,a,i0,a,i0)', 'Parametric LR CI tests passed: initial=',3, &
        ', refined=',ci%n_evaluated,', MC-uncertain=',ci%n_mc_uncertain
end program test_count_parametric_ci
