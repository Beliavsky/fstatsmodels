! SPDX-License-Identifier: MIT
! Independent numerical references: Python statsmodels 0.14.6, HurdleCountModel,
! zerodist='negbin', pzero=2, dist='poisson' or 'negbin' (p=2).
program test_hurdle_zero_nb
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, &
        hurdle_results, count_marginal_effects
    implicit none
    integer, parameter :: dp=real64,n=960
    integer, parameter :: count_p(n)=[ &
        0, 0, 2, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 0, 2, 0, 0, 0, 0, 2, &
        2, 0, 1, 2, 1, 0, 3, 0, 0, 0, 1, 1, 2, 0, 0, 0, 2, 0, 0, 2, &
        3, 0, 1, 2, 0, 0, 1, 0, 3, 0, 2, 2, 4, 3, 0, 1, 3, 2, 5, 0, &
        0, 0, 4, 2, 4, 1, 1, 0, 4, 1, 0, 5, 4, 3, 0, 0, 1, 1, 1, 1, &
        0, 2, 7, 2, 4, 3, 2, 0, 2, 3, 0, 0, 7, 6, 3, 4, 5, 0, 0, 7, &
        3, 3, 4, 3, 4, 3, 2, 6, 5, 6, 4, 2, 4, 2, 6, 1, 4, 4, 6, 7, &
        0, 6, 0, 1, 0, 3, 1, 0, 2, 3, 3, 5, 0, 2, 1, 7, 2, 0, 2, 4, &
        1, 5, 2, 5, 3, 3, 0, 0, 0, 1, 1, 4, 0, 1, 1, 1, 0, 0, 3, 5, &
        2, 0, 0, 0, 0, 1, 0, 4, 0, 4, 0, 3, 3, 2, 1, 0, 0, 0, 0, 0, &
        1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, &
        1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, &
        1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 2, 0, 1, 0, 1, &
        0, 5, 2, 4, 0, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 3, 4, 5, 0, 0, &
        0, 2, 1, 2, 0, 3, 0, 0, 4, 6, 0, 4, 5, 3, 1, 1, 3, 2, 4, 2, &
        4, 3, 4, 0, 4, 6, 3, 5, 5, 3, 1, 2, 4, 3, 0, 3, 8, 2, 7, 3, &
        4, 3, 4, 4, 3, 3, 2, 3, 4, 7, 6, 3, 4, 3, 6, 2, 4, 5, 5, 7, &
        1, 6, 3, 8, 1, 5, 1, 4, 3, 3, 2, 2, 3, 3, 0, 3, 6, 2, 0, 4, &
        2, 4, 1, 3, 4, 6, 0, 2, 4, 3, 0, 3, 2, 2, 4, 4, 1, 5, 4, 0, &
        2, 3, 5, 3, 3, 7, 3, 5, 3, 0, 2, 3, 2, 0, 1, 0, 0, 4, 3, 0, &
        1, 3, 0, 4, 0, 1, 3, 1, 1, 3, 2, 0, 0, 0, 0, 0, 0, 2, 0, 1, &
        1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, &
        0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, &
        0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 1, 0, 0, &
        2, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 5, 0, 0, 2, 0, 0, 0, 0, &
        1, 0, 3, 0, 0, 1, 1, 1, 1, 2, 5, 2, 0, 0, 0, 3, 1, 2, 4, 2, &
        2, 0, 3, 0, 0, 0, 3, 3, 3, 3, 4, 4, 3, 0, 3, 5, 0, 1, 0, 6, &
        3, 0, 6, 4, 3, 4, 3, 5, 0, 2, 3, 2, 1, 3, 5, 0, 0, 6, 6, 3, &
        2, 2, 8, 2, 4, 0, 3, 0, 0, 2, 1, 0, 3, 2, 0, 10, 3, 4, 3, 4, &
        2, 3, 2, 1, 2, 3, 4, 2, 5, 7, 2, 3, 4, 5, 0, 1, 2, 3, 2, 3, &
        3, 6, 4, 1, 3, 8, 7, 2, 5, 2, 0, 3, 3, 0, 2, 2, 2, 1, 0, 4, &
        4, 5, 0, 3, 3, 3, 0, 2, 2, 2, 5, 5, 3, 0, 3, 2, 0, 3, 3, 0, &
        4, 1, 2, 1, 2, 2, 0, 3, 0, 0, 0, 1, 0, 2, 1, 4, 4, 0, 7, 0, &
        3, 0, 0, 0, 1, 0, 0, 1, 2, 0, 0, 1, 0, 0, 3, 0, 1, 2, 1, 3, &
        0, 0, 3, 0, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 2, 0, &
        1, 0, 3, 6, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 2, 3, 0, 0, 0, &
        0, 0, 0, 3, 0, 1, 2, 0, 1, 0, 1, 0, 0, 0, 0, 3, 2, 0, 0, 0, &
        0, 0, 4, 2, 3, 3, 0, 1, 1, 0, 0, 0, 0, 0, 2, 3, 0, 4, 0, 1, &
        1, 2, 0, 1, 0, 0, 3, 0, 0, 2, 0, 2, 0, 2, 2, 2, 0, 1, 2, 3, &
        1, 3, 0, 0, 3, 5, 2, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 4, 1, 0, &
        0, 3, 0, 1, 1, 0, 0, 0, 1, 0, 2, 2, 1, 0, 0, 2, 2, 2, 0, 1, &
        2, 0, 1, 0, 0, 3, 1, 0, 0, 3, 0, 0, 1, 3, 2, 2, 0, 1, 2, 0, &
        0, 0, 4, 0, 0, 3, 1, 3, 0, 2, 0, 1, 1, 1, 2, 0, 0, 0, 3, 0, &
        5, 6, 1, 1, 2, 4, 0, 0, 0, 3, 1, 0, 2, 3, 4, 3, 0, 0, 3, 0 &
    ]
    integer, parameter :: count_nb(n)=[ &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 7, 0, 1, 0, 0, 1, &
        0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 4, 1, 1, 1, 0, 0, 0, 3, 7, 1, &
        1, 3, 0, 2, 1, 3, 4, 0, 0, 2, 0, 0, 2, 0, 4, 1, 0, 3, 2, 3, &
        0, 1, 11, 7, 4, 3, 4, 5, 0, 1, 8, 7, 0, 3, 0, 0, 14, 8, 1, 0, &
        5, 3, 0, 0, 1, 2, 4, 0, 3, 7, 6, 1, 1, 1, 3, 0, 5, 6, 1, 4, &
        0, 1, 1, 3, 4, 0, 1, 16, 1, 4, 2, 5, 6, 3, 6, 5, 1, 7, 6, 7, &
        1, 9, 0, 5, 0, 1, 3, 8, 2, 10, 4, 14, 3, 1, 0, 5, 0, 0, 3, 4, &
        0, 15, 11, 1, 0, 2, 7, 7, 0, 0, 0, 0, 5, 2, 7, 0, 3, 0, 0, 0, &
        1, 0, 0, 0, 1, 2, 0, 1, 1, 2, 0, 0, 2, 0, 0, 2, 0, 0, 3, 0, &
        0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, &
        0, 1, 4, 0, 0, 3, 2, 2, 0, 0, 0, 1, 1, 0, 0, 0, 5, 0, 5, 3, &
        5, 2, 0, 0, 1, 0, 0, 0, 0, 0, 2, 1, 2, 1, 6, 1, 2, 0, 0, 1, &
        2, 3, 16, 0, 8, 0, 1, 4, 5, 1, 3, 3, 3, 3, 0, 4, 1, 7, 6, 0, &
        1, 6, 1, 0, 8, 2, 11, 3, 22, 5, 2, 4, 3, 1, 4, 4, 12, 4, 11, 5, &
        8, 3, 0, 2, 19, 1, 5, 3, 8, 0, 0, 13, 7, 16, 11, 5, 1, 4, 2, 6, &
        8, 0, 5, 5, 3, 1, 29, 0, 3, 11, 7, 10, 9, 3, 7, 3, 14, 6, 12, 10, &
        0, 0, 5, 2, 1, 1, 3, 0, 5, 9, 6, 2, 4, 4, 22, 5, 2, 1, 5, 0, &
        3, 1, 2, 2, 3, 3, 1, 7, 3, 2, 0, 1, 1, 0, 3, 6, 1, 0, 3, 0, &
        0, 11, 0, 0, 5, 0, 0, 0, 8, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, &
        3, 1, 0, 0, 0, 0, 0, 2, 3, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, &
        0, 3, 0, 0, 0, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 3, 0, 0, &
        2, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 2, &
        3, 0, 6, 2, 0, 1, 1, 0, 2, 0, 0, 2, 0, 2, 0, 4, 0, 0, 1, 1, &
        5, 0, 0, 2, 0, 0, 0, 0, 8, 1, 2, 0, 2, 0, 0, 4, 1, 4, 3, 3, &
        0, 1, 0, 0, 1, 4, 2, 1, 1, 1, 2, 1, 2, 1, 1, 2, 1, 1, 1, 7, &
        6, 0, 9, 0, 4, 0, 3, 1, 4, 1, 2, 5, 6, 0, 3, 0, 3, 0, 1, 3, &
        8, 3, 1, 8, 1, 2, 0, 4, 9, 1, 0, 9, 4, 2, 11, 9, 5, 0, 3, 1, &
        12, 4, 0, 0, 9, 3, 0, 2, 9, 1, 2, 4, 0, 6, 4, 4, 0, 8, 2, 0, &
        3, 4, 3, 13, 0, 4, 0, 11, 7, 3, 3, 1, 11, 1, 5, 4, 1, 5, 1, 5, &
        13, 5, 2, 4, 9, 1, 2, 0, 1, 3, 6, 2, 0, 3, 2, 3, 0, 2, 1, 0, &
        0, 1, 13, 1, 0, 2, 3, 0, 2, 0, 1, 5, 7, 6, 1, 2, 1, 4, 5, 0, &
        1, 3, 0, 3, 0, 4, 0, 3, 2, 0, 2, 2, 4, 4, 10, 0, 0, 3, 0, 0, &
        2, 3, 0, 0, 1, 1, 1, 7, 0, 0, 2, 1, 1, 0, 2, 0, 2, 0, 0, 0, &
        0, 0, 1, 1, 0, 1, 1, 3, 3, 0, 0, 0, 0, 1, 0, 4, 3, 0, 0, 0, &
        1, 7, 5, 0, 0, 3, 4, 0, 6, 0, 3, 0, 2, 1, 0, 0, 0, 1, 5, 0, &
        0, 0, 0, 0, 0, 1, 0, 1, 0, 5, 1, 3, 0, 0, 0, 3, 0, 6, 0, 0, &
        5, 3, 4, 3, 1, 10, 0, 1, 2, 0, 1, 6, 0, 4, 3, 2, 3, 4, 3, 1, &
        2, 0, 2, 2, 1, 1, 2, 6, 2, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 1, &
        2, 2, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 2, 3, 1, 2, 0, 1, 1, 6, &
        4, 2, 4, 0, 2, 2, 0, 0, 3, 0, 9, 9, 0, 3, 7, 3, 3, 4, 2, 7, &
        2, 1, 1, 9, 0, 12, 1, 3, 0, 3, 1, 0, 0, 1, 0, 6, 10, 1, 0, 6, &
        3, 4, 0, 1, 0, 1, 4, 0, 5, 2, 1, 8, 2, 1, 0, 1, 1, 8, 2, 2 &
    ]
    real(dp) :: x(n,3),y(n),t,p(3,50),xnew(3,3),off(3),expo(3)
    type(hurdle_results) :: hp,hn,failed
    type(count_marginal_effects) :: eff,eff90,joint
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(t/49.0_dp)+t/2200.0_dp
        x(i,3)=cos(t/39.0_dp)-t/2350.0_dp
    end do
    xnew=x(1:3,:)
    y=real(count_p,dp)
    hp=hurdle_poisson_fit(y,x,zero_dist='negbin',max_iter=600)
    call must_fit('censored NB2 + truncated Poisson',hp)
    if (hp%zero_dist/='negbin' .or. hp%alpha/=0.0_dp) error stop 'NB zero-model flags'
    call chk('H-NB Poisson parameters',hp%params,[ &
        -0.59580116638298_dp,1.50533350527896_dp,-1.04319881906242_dp,0.86481235810586_dp, &
         0.42155715426915_dp,0.53904245051715_dp,-0.34840831453179_dp],0.0035_dp)
    call chk('H-NB Poisson bse',hp%bse,[ &
        0.19108931981578_dp,0.30945583547261_dp,0.22229979220585_dp,0.55319640449015_dp, &
        0.06506973829251_dp,0.05980685249064_dp,0.05295053960696_dp],0.001_dp)
    call check('H-NB Poisson llf',hp%llf,-1324.464714366523_dp,4.0e-5_dp)
    call chk('H-NB Poisson mean',hp%predict(xnew), &
        [0.27704515611229_dp,0.2862966550735_dp,0.29601960064681_dp],1.0e-4_dp)
    call chk('H-NB Poisson zero probability',hp%predict_prob_zero(xnew), &
        [0.83117133089383_dp,0.82645109332653_dp,0.82152750956326_dp],1.0e-4_dp)
    call chk('H-NB Poisson variance',hp%variance(xnew), &
        [0.50181141178446_dp,0.51959714903525_dp,0.53828442126824_dp],2.0e-4_dp)
    call check('H-NB Poisson logpmf fit',sum(hp%logpmf(count_p,x)),hp%llf,2.0e-8_dp)
    if (abs(hp%params(hp%n_zero+1)-hp%alpha_zero)>1.0e-13_dp) error stop 'zero alpha param order'
    joint=hp%joint_marginal_effects(xnew,count_columns=[2,3],gate_columns=[2,3])
    call chk('censored-NB2/Poisson joint AME',joint%ame_joint, &
        joint%ame_count(2:3)+joint%ame_gate(2:3),1.0e-12_dp)
    if (any(joint%ame_se_joint<=0.0_dp)) error stop 'censored NB2 joint SE'
    eff=hp%marginal_effects(xnew)
    call check('H-NB Poisson gate AME',eff%ame_gate(2),0.36078482860866_dp,5.0e-4_dp)
    call check('H-NB Poisson count AME',eff%ame_count(2),0.06974041270644_dp,1.0e-4_dp)
    call check('H-NB Poisson gate AME SE',eff%ame_se_gate(2),0.05534475406327_dp,1.0e-4_dp)
    call check('H-NB Poisson count AME SE',eff%ame_se_count(2),0.01312248315793_dp,2.0e-5_dp)
    call check_wald(eff)
    eff90=hp%marginal_effects(xnew,confidence_level=0.90_dp)
    call check('90% confidence level',eff90%confidence_level,0.9_dp,0.0_dp)
    if (any(eff90%ame_ci_lower_count<eff%ame_ci_lower_count) .or. &
        any(eff90%ame_ci_upper_count>eff%ame_ci_upper_count)) &
        error stop '90% interval cannot be wider than 95%'
    ! Prediction offset and exposure agree with their combined log-offset.
    off=[-0.1_dp,0.2_dp,0.05_dp]
    expo=[0.8_dp,1.3_dp,1.1_dp]
    call chk('NB2 zero predictions with exposure',hp%predict(xnew,offset=off,exposure=expo), &
        hp%predict(xnew,offset=off+log(expo)),1.0e-13_dp)
    p=hp%predict_prob(xnew,49)
    call chk('NB2 zero p0 PMF',p(:,1),hp%predict_prob_zero(xnew),1.0e-14_dp)
    call chk('NB2 zero PMF normalization',sum(p,dim=2),[1.0_dp,1.0_dp,1.0_dp],1.0e-12_dp)
    call chk('NB2 zero CDF 0',hp%cdf([0,0,0],xnew),hp%predict_prob_zero(xnew),1.0e-14_dp)
    ! Existing Poisson-zero default remains available and distinct.
    failed=hurdle_poisson_fit(y,x,zero_dist='unknown')
    if (failed%status==0) error stop 'Invalid hurdle zero_dist accepted'
    failed=hurdle_poisson_fit(y,x,exog_zero=x(:,1:1),zero_dist='negbin')
    if (failed%status==0) error stop 'Unidentified constant NB2 zero gate accepted'

    y=real(count_nb,dp)
    hn=hurdle_negative_binomial_fit(y,x,zero_dist='negbin',max_iter=600)
    call must_fit('censored NB2 + truncated NB2',hn)
    if (hn%zero_dist/='negbin' .or. hn%alpha<=0.0_dp .or. hn%alpha_zero<=0.0_dp) &
        error stop 'H-NB/NB dispersion flags'
    call chk('H-NB NB2 parameters',hn%params,[ &
        0.60028147034729_dp,2.59341668583075_dp,-1.71287629178748_dp,3.03289340689263_dp, &
        0.49744577604204_dp,0.64467291593186_dp,-0.39648700976308_dp,0.7882761110413_dp],0.005_dp)
    call chk('H-NB NB2 bse',hn%bse,[ &
        0.62788652501504_dp,0.71721651073147_dp,0.47271748554687_dp,1.22876338050142_dp, &
        0.0945205832518_dp,0.08357202877648_dp,0.07796837743887_dp,0.13442653494862_dp],0.002_dp)
    call check('H-NB NB2 llf',hn%llf,-1643.4349668434756_dp,4.0e-5_dp)
    call chk('H-NB NB2 mean',hn%predict(xnew), &
        [0.42895884737426_dp,0.44764713557111_dp,0.46724498831404_dp],2.0e-4_dp)
    call chk('H-NB NB2 zero probability',hn%predict_prob_zero(xnew), &
        [0.78876977095552_dp,0.7811641939349_dp,0.77327989368606_dp],2.0e-4_dp)
    call chk('H-NB NB2 variance',hn%variance(xnew), &
        [1.10528622160374_dp,1.15773445567862_dp,1.21290408075004_dp],5.0e-4_dp)
    call check('H-NB NB2 logpmf fit',sum(hn%logpmf(count_nb,x)),hn%llf,2.0e-8_dp)
    joint=hn%joint_marginal_effects(xnew,count_columns=[2,3],gate_columns=[2,3])
    call chk('censored-NB2/NB2 joint AME',joint%ame_joint, &
        joint%ame_count(2:3)+joint%ame_gate(2:3),1.0e-12_dp)
    if (any(joint%ame_se_joint<=0.0_dp)) error stop 'censored NB2/NB2 joint SE'
    eff=hn%marginal_effects(xnew)
    call check('H-NB NB2 gate AME',eff%ame_gate(2),0.72033485488742_dp,1.0e-3_dp)
    call check('H-NB NB2 count AME',eff%ame_count(2),0.15052625286463_dp,1.0e-4_dp)
    call check('H-NB NB2 gate AME SE',eff%ame_se_gate(2),0.14014837195217_dp,5.0e-4_dp)
    call check('H-NB NB2 count AME SE',eff%ame_se_count(2),0.03153462438693_dp,1.0e-4_dp)
    call check_wald(eff)
    call chk('H-NB NB2 PMF normalization',sum(hn%predict_prob(xnew,999),dim=2), &
        [1.0_dp,1.0_dp,1.0_dp],1.0e-11_dp)
    print *, 'Censored NB2 hurdle Poisson/NB2 and delta-method inference: OK'
contains
    subroutine must_fit(label,fit)
        character(len=*), intent(in) :: label
        type(hurdle_results), intent(in) :: fit
        if (fit%status/=0) then
            print *, trim(label),trim(fit%message),fit%gradient_inf_norm
            error stop 'Fitted NB2 zero hurdle did not converge'
        end if
        if (.not. all(ieee_is_finite(fit%cov_params))) error stop 'Nonfinite hurdle covariance'
    end subroutine must_fit
    subroutine check(label,a,b,tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a,b,tol
        if (abs(a-b)>tol) then
            print *, trim(label), a,b,'error',abs(a-b),'tol',tol
            error stop 'Reference mismatch'
        end if
    end subroutine check
    subroutine chk(label,a,b,tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:),b(:),tol
        if (size(a)/=size(b)) error stop 'Reference size mismatch'
        if (maxval(abs(a-b))>tol) then
            print *, trim(label),'diff',maxval(abs(a-b)),'tol',tol
            error stop 'Reference mismatch'
        end if
    end subroutine chk
    subroutine check_wald(eff)
        type(count_marginal_effects), intent(in) :: eff
        real(dp), parameter :: z95=1.959963984540054_dp
        if (.not. all(ieee_is_finite(eff%ame_se_count)) .or. &
            .not. all(ieee_is_finite(eff%ame_se_gate))) error stop 'Nonfinite AME SE'
        if (minval(eff%ame_se_count)<=0.0_dp .or. minval(eff%ame_se_gate)<=0.0_dp) &
            error stop 'Nonpositive AME SE'
        call chk('count AME Wald CI lower',eff%ame_ci_lower_count, &
            eff%ame_count-z95*eff%ame_se_count,1.0e-7_dp)
        call chk('gate AME Wald CI upper',eff%ame_ci_upper_gate, &
            eff%ame_gate+z95*eff%ame_se_gate,1.0e-7_dp)
        if (any(eff%se_dmean_dx_count<0.0_dp) .or. any(eff%se_dmean_dx_gate<0.0_dp)) &
            error stop 'Negative pointwise standard errors'
    end subroutine check_wald
end program test_hurdle_zero_nb
