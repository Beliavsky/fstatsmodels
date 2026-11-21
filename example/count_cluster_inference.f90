! SPDX-License-Identifier: MIT
! Cluster-robust CR1 inference and cluster-aware joint marginal-effect confidence intervals.
program count_cluster_inference
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_negative_binomial_fit, hurdle_negative_binomial_fit, &
        zero_inflated_results, hurdle_results, count_marginal_effects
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
    type(zero_inflated_results) :: zinb
    type(hurdle_results) :: hurdle
    type(count_marginal_effects) :: effect
    integer :: i,groups_zi(nzi),groups_h(nh)
    do i=1,nzi
        t=real(i,dp)
        xzi(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        groups_zi(i)=-101+137*mod(7*i+3,23)
    end do
    zzi=xzi(:,1:2)
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        groups_h(i)=-101+137*mod(7*i+3,23)
    end do
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),xzi,exog_infl=zzi,cov_type='cluster',groups=groups_zi)
    if (zinb%status/=0) then
        print *, trim(zinb%message)
        error stop 'robust ZINB fit failed'
    end if
    print '(a,2i6)', '  Clusters and inference df: ',zinb%n_groups,zinb%df_inference
    effect=zinb%joint_marginal_effects(xzi(1:10,:),new_exog_infl=zzi(1:10,:), &
        count_columns=[2],gate_columns=[2],confidence_level=0.95_dp)
    print '(a)', 'Zero-inflated NB2 with cluster-robust CR1 covariance:'
    print '(a,2f12.6)', '  Count coefficient X2 and clustered SE: ', zinb%params(4),zinb%bse(4)
    print '(a,f12.6)', '  Nonrobust SE for same coefficient: ',sqrt(zinb%cov_params_nonrobust(4,4))
    print '(a,2f12.6)', '  Shared X2 joint AME and clustered SE: ',effect%ame_joint(1),effect%ame_se_joint(1)
    print '(a,2f12.6)', '  Shared X2 joint 95% t CI: ',effect%ame_ci_lower_joint(1),effect%ame_ci_upper_joint(1)
    hurdle=hurdle_negative_binomial_fit(real(count_hnb,dp),xh,cov_type='cluster',groups=groups_h)
    if (hurdle%status/=0) then
        print *, trim(hurdle%message)
        error stop 'robust hurdle fit failed'
    end if
    print '(a,2i6)', '  Clusters and inference df: ',hurdle%n_groups,hurdle%df_inference
    effect=hurdle%joint_marginal_effects(xh(1:10,:),count_columns=[2],gate_columns=[2])
    print '(a)', 'Hurdle NB2 (Poisson zero process) with cluster CR1 covariance:'
    print '(a,2f12.6)', '  Count coefficient X2 and clustered SE: ', hurdle%params(5),hurdle%bse(5)
    print '(a,2f12.6)', '  Shared X2 joint AME and clustered SE: ',effect%ame_joint(1),effect%ame_se_joint(1)
    print '(a,2f12.6)', '  Shared X2 joint 95% t CI: ',effect%ame_ci_lower_joint(1),effect%ame_ci_upper_joint(1)
end program count_cluster_inference
