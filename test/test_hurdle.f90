! Frozen reference counts and estimators from Python statsmodels 0.14.6.
program test_hurdle
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results, &
        count_marginal_effects, zero_inflated_diagnostics, compare_count_models, count_model_comparison_results
    implicit none
    integer, parameter :: dp=real64,n=360
    integer, parameter :: count_p(n)=[ &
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
    integer, parameter :: count_nb(n)=[ &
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
    real(dp) :: x(n,3),z(n,2),y(n),t,off(n),expo(n),xnew(3,3),xpert(3,3), &
        znew(3,2),zpert(3,2),step
    real(dp), allocatable :: p(:,:),base(:)
    type(hurdle_results) :: hp,hn,hp_nb,hp_separate,fit
    type(count_marginal_effects) :: effect,joint_effect
    type(zero_inflated_diagnostics) :: diag
    type(count_model_comparison_results) :: comparison
    integer :: i,j
    step=1.0e-6_dp
    do i=1,n
        t=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(t/23.0_dp)+t/750.0_dp
        x(i,3)=cos(t/19.0_dp)-t/800.0_dp
    end do
    z(:,1)=1.0_dp
    z(:,2)=x(:,3)
    xnew=x(1:3,:)
    znew=z(1:3,:)

    y=real(count_p,dp)
    hp=hurdle_poisson_fit(y,x)
    call must_fit('hurdle Poisson',hp)
    call check_vector('H-Poisson params',hp%params, &
        [-0.01584053224205_dp,0.59909406549653_dp,-0.28330364786417_dp, &
          0.22834369861822_dp,0.54931727897102_dp,-0.43369210324544_dp],4.0e-5_dp)
    call check_vector('H-Poisson bse',hp%bse, &
        [0.08417271137554_dp,0.12226345205225_dp,0.11849536794415_dp, &
         0.09526293984742_dp,0.09729823595481_dp,0.08152675312392_dp],3.0e-5_dp)
    call check('H-Poisson LL',hp%llf,-576.5715661808995_dp,1.0e-5_dp)
    call check('H-Poisson AIC',hp%aic,1165.143132361799_dp,1.0e-5_dp)
    call check('H-Poisson BIC',hp%bic,1188.4597565504998_dp,1.0e-5_dp)
    call check_vector('H-Poisson prediction',hp%predict(xnew), &
        [0.78687358942786_dp,0.80968143222065_dp,0.83385873739073_dp],2.0e-5_dp)
    call check_vector('H-Poisson P0',hp%predict_prob_zero(xnew), &
        [0.46664342537728_dp,0.45653827378104_dp,0.44612562787223_dp],2.0e-5_dp)
    call check_vector('H-Poisson mu',hp%predict_main(xnew), &
        [0.83560648574625_dp,0.85839383079043_dp,0.88277688199433_dp],2.0e-5_dp)
    call check_vector('H-Poisson var',hp%variance(xnew), &
        [0.82522021847712_dp,0.84912295686153_dp,0.87464955968538_dp],3.0e-5_dp)
    if (hp%alpha/=0.0_dp .or. .not. hp%default_zero_design) error stop 'H-Poisson model flags'
    ! Auto-intercept mode must reproduce the full design fit and predictions.
    fit=hurdle_poisson_fit(real(count_p,dp),x(:,2:3),add_intercept=.true.)
    call must_fit('H-Poisson inserted intercept',fit)
    if (.not. fit%inserted_intercept) error stop 'Expected automatic hurdle intercept'
    call check_vector('H-Poisson inserted intercept params',fit%params,hp%params,2.0e-6_dp)
    call check_vector('H-Poisson inserted intercept predict',fit%predict(xnew(:,2:3)), &
        hp%predict(xnew),2.0e-6_dp)
    call check_vector('H-Poisson inserted intercept full design',fit%predict(xnew), &
        hp%predict(xnew),2.0e-6_dp)

    call check('H-Poisson exact sample log likelihood', &
        sum(hp%logpmf(count_p,x)),hp%llf,2.0e-9_dp)
    p=hp%predict_prob(xnew,6)
    call check_vector('H-Poisson probability normalization', &
        sum(hp%predict_prob(xnew(1:1,:),65),dim=2),[1.0_dp],1.0e-11_dp)
    call check_vector('H-Poisson PMF 0-6',p(1,:),[ &
            0.4666434253772758_dp, 0.3411973764577064_dp, &
            0.1425533703438306_dp, 0.0397061736080969_dp, &
            0.0082946840477730_dp, 0.0013862183575070_dp, &
            0.0001930555083656_dp],5.0e-5_dp)
    call check_vector('H-Poisson CDF 3',hp%cdf([ &
            3,3,3],xnew),[0.9901003457869099_dp, 0.9891505764569924_dp, 0.9880746475106775_dp],5.0e-5_dp)
    call check_vector('H-Poisson negative PMF',hp%pmf([-1,-2,-3],xnew), &
        [0.0_dp,0.0_dp,0.0_dp],0.0_dp)
    call check_vector('H-Poisson negative CDF',hp%cdf([-1,-2,-3],xnew), &
        [0.0_dp,0.0_dp,0.0_dp],0.0_dp)
    diag=hp%diagnose(y,uniforms=spread(0.35_dp,1,n))
    if (diag%status/=0) error stop 'H-Poisson diagnostics failed'
    call check('H-Poisson log score',diag%mean_log_score,hp%llf/real(n,dp),2.0e-11_dp)
    call check('H-Poisson sample zero rate',diag%observed_zero_rate, &
        real(count(count_p==0),dp)/real(n,dp),1.0e-14_dp)
    if (any(diag%pit_upper<diag%pit_lower) .or. .not. all(ieee_is_finite(diag%quantile_resid))) &
        error stop 'H-Poisson PIT inconsistent'
    diag=hp%diagnose(y,uniforms=spread(1.0_dp,1,n))
    if (diag%status==0) error stop 'Invalid randomized PIT accepted'

    y=real(count_nb,dp)
    hn=hurdle_negative_binomial_fit(y,x)
    call must_fit('hurdle NB2',hn)
    call check_vector('H-NB2 params',hn%params, &
        [-0.19650283442216_dp,0.38440401829967_dp,-0.41936078499351_dp, &
         0.54147576379935_dp,0.64766538418030_dp,-0.31516495351622_dp,1.13886933247766_dp],5.0e-5_dp)
    call check_vector('H-NB2 bse',hn%bse, &
        [0.08749741953190_dp,0.12284976761865_dp,0.12081922769849_dp, &
         0.14657737966904_dp,0.14907927977994_dp,0.13715166119171_dp,0.29352615770603_dp],4.0e-5_dp)
    call check('H-NB2 llf',hn%llf,-727.1297495647939_dp,1.0e-5_dp)
    call check('H-NB2 AIC',hn%aic,1468.2594991295878_dp,1.0e-5_dp)
    call check('H-NB2 BIC',hn%bic,1495.462227349739_dp,1.0e-5_dp)
    call check_vector('H-NB2 prediction',hn%predict(xnew), &
        [0.99729046757601_dp,1.02983218884074_dp,1.06491327191781_dp],3.0e-5_dp)
    call check_vector('H-NB2 P0',hn%predict_prob_zero(xnew), &
        [0.57685499693620_dp,0.57065422835993_dp,0.56404770441542_dp],3.0e-5_dp)
    call check_vector('H-NB2 var',hn%variance(xnew), &
        [2.75853409844676_dp,2.90364342626275_dp,3.06206352021095_dp],6.0e-5_dp)
    call check('H-NB2 alpha equals final param',hn%alpha,hn%params(size(hn%params)),1.0e-14_dp)
    call check('H-NB2 exact sample log likelihood',sum(hn%logpmf(count_nb,x)),hn%llf,2.0e-9_dp)
    p=hn%predict_prob(xnew,6)
    call check_vector('H-NB2 PMF 0-6',p(1,:),[ &
            0.5768549969361955_dp, 0.1823311116196271_dp, &
            0.1019353413982913_dp, 0.0582220637463728_dp, &
            0.0336067258191670_dp, 0.0195203375073760_dp, &
            0.0113855499886080_dp],5.0e-5_dp)
    call check_vector('H-NB2 CDF 3',hn%cdf([ &
            3,3,3],xnew),[0.9193435137004867_dp, 0.9150295530175467_dp, 0.9103986773314793_dp],6.0e-5_dp)
    call check_vector('H-NB2 probability normalization', &
        sum(hn%predict_prob(xnew(1:1,:),600),dim=2),[1.0_dp],1.0e-11_dp)
    diag=hn%diagnose(y,uniforms=spread(0.35_dp,1,n))
    if (diag%status/=0) error stop 'H-NB2 diagnostics failed'
    call check('H-NB2 log score',diag%mean_log_score,hn%llf/real(n,dp),2.0e-11_dp)

    ! The total change for a shared count/zero covariate is the sum of both partial effects.
    joint_effect=hp%joint_marginal_effects(xnew,count_columns=[2,3],gate_columns=[2,3])
    call check_vector('H-Pois joint AME',joint_effect%ame_joint, &
        joint_effect%ame_count(2:3)+joint_effect%ame_gate(2:3),1.0e-12_dp)
    if (any(joint_effect%ame_se_joint<=0.0_dp)) error stop 'H-Pois nonpositive joint SE'
    effect=hp%marginal_effects(xnew)
    call check_vector('H-Poisson marginal predicted mean',effect%mean,hp%predict(xnew),1.0e-13_dp)
    call check_vector('H-Poisson average count effects',effect%ame_count, &
        sum(effect%dmean_dx_count,dim=1)/3.0_dp,1.0e-14_dp)
    do j=2,3
        xpert=xnew
        xpert(:,j)=xpert(:,j)+step
        base=(hp%predict(xpert)-hp%predict(xnew))/step
        call check_vector('H-Poisson combined derivative',base, &
            effect%dmean_dx_count(:,j)+effect%dmean_dx_gate(:,j),4.0e-6_dp)
    end do
    joint_effect=hn%joint_marginal_effects(xnew,count_columns=[2,3],gate_columns=[2,3])
    call check_vector('H-NB2 joint AME',joint_effect%ame_joint, &
        joint_effect%ame_count(2:3)+joint_effect%ame_gate(2:3),1.0e-12_dp)
    if (any(joint_effect%ame_se_joint<=0.0_dp)) error stop 'H-NB2 nonpositive joint SE'
    effect=hn%marginal_effects(xnew)
    do j=2,3
        xpert=xnew
        xpert(:,j)=xpert(:,j)+step
        base=(hn%predict(xpert)-hn%predict(xnew))/step
        call check_vector('H-NB2 combined derivative',base, &
            effect%dmean_dx_count(:,j)+effect%dmean_dx_gate(:,j),4.0e-6_dp)
    end do

    ! A separate zero design has distinct partial derivatives.
    hp_separate=hurdle_poisson_fit(real(count_p,dp),x,exog_zero=z)
    call must_fit('H-Poisson separate zero design',hp_separate)
    if (hp_separate%default_zero_design) error stop 'H-Poisson separate design flag'
    ! X3 is Z2 in this model; column positions differ across designs.
    joint_effect=hp_separate%joint_marginal_effects(xnew,new_exog_zero=znew, &
        count_columns=[3],gate_columns=[2])
    call check('H-Pois mapped joint AME',joint_effect%ame_joint(1), &
        joint_effect%ame_count(3)+joint_effect%ame_gate(2),1.0e-12_dp)
    xpert=xnew
    zpert=znew
    xpert(:,3)=xpert(:,3)+step
    zpert(:,2)=zpert(:,2)+step
    call check_vector('H-Pois nonidentity joint derivative', &
        (hp_separate%predict(xpert,new_exog_zero=zpert)- &
         hp_separate%predict(xnew,new_exog_zero=znew))/step, &
        joint_effect%dmean_dx_joint(:,1),4.0e-6_dp)
    effect=hp_separate%marginal_effects(xnew,new_exog_zero=znew)
    do j=2,3
        xpert=xnew
        xpert(:,j)=xpert(:,j)+step
        base=(hp_separate%predict(xpert,new_exog_zero=znew) &
             -hp_separate%predict(xnew,new_exog_zero=znew))/step
        call check_vector('H-Poisson partial count derivative',base,effect%dmean_dx_count(:,j),4.0e-6_dp)
    end do
    zpert=znew
    zpert(:,2)=zpert(:,2)+step
    base=(hp_separate%predict(xnew,new_exog_zero=zpert) &
        -hp_separate%predict(xnew,new_exog_zero=znew))/step
    call check_vector('H-Poisson partial zero derivative',base,effect%dmean_dx_gate(:,2),4.0e-6_dp)

    ! Offset + log(exposure) is algebraically the same as a single combined offset.
    do i=1,n
        off(i)=0.15_dp*sin(real(i,dp)/43.0_dp)
        expo(i)=0.7_dp+0.4_dp*real(i,dp)/real(n,dp)
    end do
    fit=hurdle_poisson_fit(real(count_p,dp),x,offset=off,exposure=expo)
    call must_fit('H-Poisson offsets and exposures',fit)
    hp_nb=hurdle_poisson_fit(real(count_p,dp),x,offset=off+log(expo))
    call must_fit('H-Poisson combined offset',hp_nb)
    call check_vector('H-Poisson offset/exposure equivalent params',fit%params,hp_nb%params,2.0e-6_dp)
    call check('H-Poisson offset/exposure equivalent LL',fit%llf,hp_nb%llf,2.0e-8_dp)
    call check_vector('H-Poisson prediction offset/exposure equivalent', &
        fit%predict(xnew,offset=off(1:3),exposure=expo(1:3)), &
        fit%predict(xnew,offset=off(1:3)+log(expo(1:3))),1.0e-13_dp)
    fit=hurdle_poisson_fit(real(count_p,dp),x,exposure=spread(-1.0_dp,1,n))
    if (fit%status==0) error stop 'Hurdle accepted negative exposure'
    fit=hurdle_poisson_fit(real(count_p,dp)+0.5_dp,x)
    if (fit%status==0) error stop 'Hurdle accepted fractional counts'
    fit=hurdle_negative_binomial_fit(real(count_nb,dp),x,max_iter=1)
    if (fit%status==0) error stop 'Hurdle accepted insufficient optimizer iterations'

    ! All six model comparison slots are supported; compare same response and sample only.
    hp_nb=hurdle_poisson_fit(real(count_nb,dp),x)
    call must_fit('H-Poisson comparison on NB data',hp_nb)
    comparison=compare_count_models(hurdle_poisson=hp_nb,hurdle_nb2=hn)
    if (comparison%status/=0 .or. comparison%nmodels/=2) error stop 'Hurdle IC comparison failed'
    if (trim(comparison%names(1))/='HurdlePois' .or. trim(comparison%names(2))/='HurdleNB2') &
        error stop 'Hurdle model comparison labels'
    call check('H-NB2 IC comparison',comparison%aic(2),hn%aic,1.0e-13_dp)
    print *, 'Hurdle Poisson/NB2 statsmodels numeric, distribution and marginal tests: OK'
contains
    subroutine must_fit(label,fit)
        character(len=*), intent(in) :: label
        type(hurdle_results), intent(in) :: fit
        if (fit%status/=0) then
            print *, trim(label), ': ',trim(fit%message), ' grad=',fit%gradient_inf_norm
            error stop 'Expected converged hurdle regression'
        end if
        if (.not. fit%converged .or. .not. all(ieee_is_finite(fit%params))) error stop 'Invalid fitted hurdle'
    end subroutine must_fit
    subroutine check(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: actual,expected,tolerance
        if (.not. ieee_is_finite(actual)) error stop 'Nonfinite count-model numerical reference'
        if (abs(actual-expected)>tolerance) then
            print *, trim(label),'actual=',actual,'expected=',expected,'tol=',tolerance
            error stop 'Count-model scalar reference mismatch'
        end if
    end subroutine check
    subroutine check_vector(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: actual(:),expected(:),tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Array length mismatch'
        do j=1,size(actual)
            call check(trim(label),actual(j),expected(j),tolerance)
        end do
    end subroutine check_vector
end program test_hurdle
