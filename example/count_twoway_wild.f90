! SPDX-License-Identifier: MIT
! Two-way cluster sandwich inference and one-way Rademacher wild-score bootstrap.
! Data are deterministic fixed reference fixtures from earlier count-model examples.
program count_twoway_wild
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_negative_binomial_fit, hurdle_negative_binomial_fit, &
        zero_inflated_results, hurdle_results, count_marginal_effects, count_wild_bootstrap_results
    implicit none
    integer, parameter :: dp=real64,nzi=240,nh=360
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
        0, 4 ]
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
    real(dp) :: xzi(nzi,3), zzi(nzi,2), xh(nh,3), t
    type(zero_inflated_results) :: zinb,zinb_cluster
    type(hurdle_results) :: hurdle
    type(count_marginal_effects) :: effect,effect_cluster
    type(count_wild_bootstrap_results) :: boot_params,boot_joint
    integer :: i,groups_zi(nzi),groups_h(nh),groups2_zi(nzi),groups2_h(nh)
    do i=1,nzi
        t=real(i,dp)
        xzi(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        groups_zi(i)=-101+137*mod(7*i+3,23)
        groups2_zi(i)=-503+97*mod(11*i+1,19)
    end do
    zzi=xzi(:,1:2)
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        groups_h(i)=-101+137*mod(7*i+3,23)
        groups2_h(i)=-503+97*mod(11*i+1,19)
    end do
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),xzi,exog_infl=zzi,cov_type='cluster2', &
        groups=groups_zi,groups2=groups2_zi)
    if (zinb%status/=0) then
        print *, trim(zinb%message)
        error stop 'robust ZINB fit failed'
    end if
    print '(a,4i6)', '  G1, G2, pair intersections and df: ', &
        zinb%n_groups,zinb%n_groups2,zinb%n_intersections,zinb%df_inference
    effect=zinb%joint_marginal_effects(xzi(1:10,:),new_exog_infl=zzi(1:10,:), &
        count_columns=[2],gate_columns=[2],confidence_level=0.95_dp)
    print '(a)', 'Zero-inflated NB2, two-way CR1 covariance:'
    print '(a,2f12.6)', '  Count coefficient X2 and clustered SE: ', zinb%params(4),zinb%bse(4)
    print '(a,f12.6)', '  Nonrobust SE for same coefficient: ',sqrt(zinb%cov_params_nonrobust(4,4))
    print '(a,2f12.6)', '  Shared X2 joint AME and clustered SE: ',effect%ame_joint(1),effect%ame_se_joint(1)
    print '(a,2f12.6)', '  Shared X2 joint 95% t CI: ',effect%ame_ci_lower_joint(1),effect%ame_ci_upper_joint(1)
    hurdle=hurdle_negative_binomial_fit(real(count_hnb,dp),xh,cov_type='cluster2', &
        groups=groups_h,groups2=groups2_h)
    if (hurdle%status/=0) then
        print *, trim(hurdle%message)
        error stop 'robust hurdle fit failed'
    end if
    print '(a,4i6)', '  G1, G2, pair intersections and df: ', &
        hurdle%n_groups,hurdle%n_groups2,hurdle%n_intersections,hurdle%df_inference
    effect=hurdle%joint_marginal_effects(xh(1:10,:),count_columns=[2],gate_columns=[2])
    print '(a)', 'Hurdle NB2, Poisson zero process, two-way CR1 covariance:'
    print '(a,2f12.6)', '  Count coefficient X2 and clustered SE: ', hurdle%params(5),hurdle%bse(5)
    print '(a,2f12.6)', '  Shared X2 joint AME and clustered SE: ',effect%ame_joint(1),effect%ame_se_joint(1)
    print '(a,2f12.6)', '  Shared X2 joint 95% t CI: ',effect%ame_ci_lower_joint(1),effect%ame_ci_upper_joint(1)
    ! The wild-score multiplier bootstrap is currently a ONE-WAY procedure.
    ! It resamples cluster score sums rather than refitting restricted models.
    zinb_cluster=zero_inflated_negative_binomial_fit(real(count_zinb,dp),xzi,exog_infl=zzi, &
        cov_type='cluster',groups=groups_zi)
    if (zinb_cluster%status/=0) error stop 'One-way ZINB fit failed'
    boot_params=zinb_cluster%wild_bootstrap(n_reps=999,seed=20261114,simultaneous=.true.)
    if (boot_params%status/=0) error stop 'Wild-score coefficient bootstrap failed'
    effect_cluster=zinb_cluster%joint_marginal_effects(xzi(1:10,:),new_exog_infl=zzi(1:10,:), &
        count_columns=[2],gate_columns=[2])
    boot_joint=effect_cluster%wild_bootstrap_joint(zinb_cluster%cov_params_nonrobust, &
        zinb_cluster%score_obs,groups_zi,n_reps=999,seed=20261114)
    if (boot_joint%status/=0) error stop 'Wild-score AME bootstrap failed'
    print '(a)', 'One-way ZINB Rademacher wild-score multiplier (999 reps):'
    print '(a,2f12.6)', '  Count X2 estimate and cluster SE: ', &
        boot_params%estimate(4),boot_params%se(4)
    print '(a,2f12.6)', '  Simultaneous p-value and critical value: ', &
        boot_params%pvalues(4),boot_params%critical_value(4)
    print '(a,2f12.6)', '  Shared X2 joint AME and wild-score SE: ', &
        boot_joint%estimate(1),boot_joint%se(1)
    print '(a,2f12.6)', '  Shared X2 joint wild-score 95% interval: ', &
        boot_joint%ci_lower(1),boot_joint%ci_upper(1)
end program count_twoway_wild
