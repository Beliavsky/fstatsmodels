! Frozen statsmodels 0.14.6 numerical references from tools/reference_zero_inflated.py.
program test_zero_inflated
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results, zero_inflated_diagnostics, count_marginal_effects, &
        glm_poisson, negative_binomial_fit, glm_results, discrete_results, &
        compare_count_models, count_model_comparison_results
    implicit none
    integer, parameter :: dp=real64, n=240
    integer, parameter :: count_zip(n)=[ &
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
        0, 0 ]
    integer, parameter :: count_zinb(n)=[ &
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
    real(dp) :: x(n,2),design(n,3),infl(n,2),t,xnew(2,2),znew(2,2),new_design(2,3)
    real(dp) :: off(2),expo(2),off_sample(n),expo_sample(n),xpert(2,3),zpert(2,2),step_margin
    real(dp), allocatable :: prediction(:),mu(:),pi(:),zero_prob(:),v(:),prob_table(:,:)
    type(zero_inflated_results) :: fit,zip_saved,zinb_saved
    type(zero_inflated_diagnostics) :: diag
    type(count_marginal_effects) :: margins,joint_effect
    type(count_model_comparison_results) :: comparison
    type(glm_results) :: poisson_fit
    type(discrete_results) :: nb2_fit
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/17.0_dp)+t/270.0_dp
        x(i,2)=cos(t/13.0_dp)+t/360.0_dp
    end do
    design(:,1)=1.0_dp
    design(:,2:3)=x
    infl(:,1:2)=design(:,1:2)
    xnew(1,:)=[0.2_dp,-0.4_dp]
    xnew(2,:)=[-0.45_dp,0.6_dp]
    new_design(:,1)=1.0_dp
    new_design(:,2:3)=xnew
    znew(:,1)=1.0_dp
    znew(:,2)=xnew(:,1)

    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,add_intercept=.true.)
    call must_fit('ZIP constant inflation',fit)
    call check_vector('ZIP const params',fit%params, &
        [-0.307846932826333_dp,0.281754725260867_dp,0.506496748533254_dp,-0.400289817845161_dp],3.0e-4_dp)
    call check_vector('ZIP const bse',fit%bse, &
        [0.180672128093058_dp,0.118898145482147_dp,0.127237578046844_dp,0.122565006501957_dp],8.0e-4_dp)
    call check('ZIP const LL',fit%llf,-305.833570013232929_dp,1.0e-5_dp)
    call check('ZIP const AIC',fit%aic,619.667140026465859_dp,1.0e-5_dp)
    call check('ZIP const BIC',fit%bic,633.589695719833799_dp,1.0e-5_dp)
    call check_vector('ZIP const mean',fit%predict(xnew), &
        [0.992177313114333_dp,0.478372218847485_dp],3.0e-4_dp)
    call check_vector('ZIP const pzero',fit%predict_prob_zero(xnew), &
        [0.526696783749392_dp,0.674964310116951_dp],3.0e-4_dp)
    call check_vector('ZIP const main',fit%predict_main(xnew), &
        [1.721455238671124_dp,0.829989107072879_dp],3.0e-4_dp)
    call check_vector('ZIP const pi',fit%predict_inflation(xnew), &
        [0.42364036495062_dp,0.42364036495062_dp],3.0e-4_dp)
    if (.not. fit%inserted_intercept .or. .not. fit%default_inflation) error stop 'ZIP constant design flags'
    if (fit%alpha/=0.0_dp) error stop 'ZIP alpha should be zero'
    call check_vector('ZIP in-sample mean',fit%predict(x),fit%fittedvalues,1.0e-12_dp)
    call check_vector('ZIP in-sample pzero',fit%predict_prob_zero(x),fit%prob_zero,1.0e-12_dp)
    if (any(fit%variance(xnew)<=fit%predict(xnew))) &
        error stop 'ZIP variance must exceed mean when inflated'

    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exog_infl=infl)
    call must_fit('ZIP varying inflation',fit)
    call check_vector('ZIP vary params',fit%params, &
        [-1.447307286459902_dp,1.222710186353342_dp,0.049480020749850_dp, &
        0.742526510689526_dp,-0.405609799816117_dp],4.0e-4_dp)
    call check_vector('ZIP vary bse',fit%bse, &
        [0.568572757423866_dp,0.487843348607569_dp,0.136017809102171_dp, &
         0.133072408450864_dp,0.114905921904300_dp],1.0e-3_dp)
    call check('ZIP vary LL',fit%llf,-301.027374555885217_dp,1.0e-5_dp)
    call check('ZIP vary AIC',fit%aic,612.054749111770434_dp,1.0e-5_dp)
    call check('ZIP vary BIC',fit%bic,629.457943728480359_dp,1.0e-5_dp)
    prediction=fit%predict(new_design,new_exog_infl=znew)
    call check_vector('ZIP vary mean',prediction,[1.102506454037015_dp,0.519314334208678_dp],4.0e-4_dp)
    call check_vector('ZIP vary pzero new data',fit%predict_prob_zero(new_design,new_exog_infl=znew), &
        [0.414344164013354_dp,0.607680925946108_dp],4.0e-4_dp)
    call check_vector('ZIP vary pzero',fit%predict_prob_zero(design(1:2,:),new_exog_infl=infl(1:2,:)), &
        fit%prob_zero(1:2),1.0e-12_dp)
    call check_vector('ZIP vary pi',fit%predict_inflation(design,new_exog_infl=infl), &
        fit%inflation_prob,1.0e-12_dp)
    if (fit%default_inflation .or. fit%inserted_intercept) error stop 'ZIP varying design flags'

    prob_table=fit%predict_prob(new_design,4,new_exog_infl=znew)
    call check_vector('ZIP predicted probabilities row 1',prob_table(1,:), &
        [0.414344164013_dp,0.262876260380_dp,0.188437331150_dp, &
         0.090051564487_dp,0.032275787196_dp],7.0e-4_dp)
    call check_vector('ZIP predicted probabilities row 2',prob_table(2,:), &
        [0.607680925946_dp,0.287936346379_dp,0.084908097585_dp, &
         0.016692080561_dp,0.002461121743_dp],7.0e-4_dp)
    call check_vector('ZIP PMF arbitrary counts',fit%pmf([0,3],new_design,new_exog_infl=znew), &
        [0.414344164013_dp,0.016692080561_dp],7.0e-4_dp)
    call check_vector('ZIP CDF arbitrary counts',fit%cdf([0,3],new_design,new_exog_infl=znew), &
        [0.414344164013_dp,0.997217450471_dp],7.0e-4_dp)
    call check_vector('ZIP PMF negative counts',fit%pmf([-1,-2],new_design,new_exog_infl=znew), &
        [0.0_dp,0.0_dp],1.0e-12_dp)
    call check_vector('ZIP CDF negative counts',fit%cdf([-1,-2],new_design,new_exog_infl=znew), &
        [0.0_dp,0.0_dp],1.0e-12_dp)
    call check_vector('ZIP P at zero',prob_table(:,1),fit%predict_prob_zero(new_design,new_exog_infl=znew), &
        1.0e-12_dp)
    call check_vector('ZIP PMF / logPMF agreement', &
        fit%pmf([0,3],new_design,new_exog_infl=znew), &
        exp(fit%logpmf([0,3],new_design,new_exog_infl=znew)),1.0e-12_dp)
    if (any(sum(prob_table,dim=2)>1.0_dp+1.0e-12_dp)) error stop 'Invalid ZIP probability total'
    diag=fit%diagnose(real(count_zip,dp),uniforms=spread(0.37_dp,1,n))
    call check_diagnostics('ZIP',diag,fit,real(count_zip,dp), &
        0.551058279490_dp,0.098410824260_dp, &
        [0.493978801882_dp,0.473098315845_dp,1.934789416662_dp])
    diag=fit%diagnose([0.0_dp,3.0_dp],new_exog=new_design,new_exog_infl=znew, &
        uniforms=[0.2_dp,0.8_dp])
    if (diag%status/=0) error stop 'ZIP new-data diagnostics failed'
    call check_vector('ZIP new diagnostic P0',diag%prob_zero,prob_table(:,1),1.0e-12_dp)
    diag=fit%diagnose(real(count_zip,dp),uniforms=spread(0.0_dp,1,n))
    if (diag%status==0) error stop 'Zero uniform jitter was accepted'
    zip_saved=fit

    fit=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,add_intercept=.true.)
    call must_fit('ZINB constant inflation',fit)
    call check_vector('ZINB const params',fit%params, &
        [-0.341009798115126_dp,0.363195137404085_dp,0.722639671684808_dp, &
         -0.481831608448126_dp,0.469860245714484_dp],5.0e-4_dp)
    call check_vector('ZINB const bse',fit%bse, &
        [0.242132696463192_dp,0.166002412695666_dp,0.150816873691809_dp, &
         0.130452628427145_dp,0.189307604898505_dp],1.2e-3_dp)
    call check('ZINB const LL',fit%llf,-337.052841079329596_dp,1.0e-5_dp)
    call check('ZINB const AIC',fit%aic,684.105682158659192_dp,1.0e-5_dp)
    call check('ZINB const BIC',fit%bic,701.508876775369117_dp,1.0e-5_dp)
    call check_vector('ZINB const mean',fit%predict(xnew), &
        [1.177445620234562_dp,0.454662437219943_dp],4.0e-4_dp)
    call check_vector('ZINB const pzero',fit%predict_prob_zero(xnew), &
        [0.557164738247779_dp,0.716710388258449_dp],4.0e-4_dp)
    call check('ZINB alpha',fit%alpha,fit%params(size(fit%params)),1.0e-12_dp)

    fit=zero_inflated_negative_binomial_fit(real(count_zinb,dp),design,exog_infl=infl)
    call must_fit('ZINB varying inflation',fit)
    call check_vector('ZINB vary params',fit%params, &
        [-0.836408489275377_dp,0.512376572469286_dp,0.219637578177939_dp, &
         0.851351607131507_dp,-0.476738143777275_dp,0.516699934814108_dp],6.0e-4_dp)
    call check_vector('ZINB vary bse',fit%bse, &
        [0.537067101349898_dp,0.412680831334058_dp,0.205784883185079_dp, &
         0.176971865887568_dp,0.132600569341187_dp,0.214851042899277_dp],1.5e-3_dp)
    call check('ZINB vary LL',fit%llf,-336.050334706302237_dp,1.0e-5_dp)
    call check('ZINB vary AIC',fit%aic,684.100669412604475_dp,1.0e-5_dp)
    call check('ZINB vary BIC',fit%bic,704.984502952656385_dp,1.0e-5_dp)
    call check_vector('ZINB vary mean new data',fit%predict(new_design,new_exog_infl=znew), &
        [1.207496723912028_dp,0.474640073859775_dp],5.0e-4_dp)
    call check_vector('ZINB vary pzero new data',fit%predict_prob_zero(new_design,new_exog_infl=znew), &
        [0.514858660707717_dp,0.684651763896011_dp],5.0e-4_dp)
    call check_vector('ZINB vary main new data',fit%predict_main(new_design,new_exog_infl=znew), &
        [1.787116017481896_dp,0.637938413221464_dp],5.0e-4_dp)
    call check_vector('ZINB vary main',fit%predict_main(design(1:2,:),new_exog_infl=infl(1:2,:)), &
        fit%main_mean(1:2),1.0e-12_dp)
    call check_vector('ZINB vary pzero',fit%predict_prob_zero(design,new_exog_infl=infl), &
        fit%prob_zero,1.0e-12_dp)
    call check_vector('ZINB vary mean',fit%predict(design,new_exog_infl=infl), &
        fit%fittedvalues,1.0e-12_dp)
    call check_vector('ZINB varying pi',fit%predict_inflation(design,new_exog_infl=infl), &
        fit%inflation_prob,1.0e-12_dp)

    prob_table=fit%predict_prob(new_design,4,new_exog_infl=znew)
    call check_vector('ZINB predicted probabilities row 1',prob_table(1,:), &
        [0.514858660708_dp,0.177026298474_dp,0.124735473582_dp, &
         0.078555036755_dp,0.046532216710_dp],7.0e-4_dp)
    call check_vector('ZINB predicted probabilities row 2',prob_table(2,:), &
        [0.684651763896_dp,0.205672867194_dp,0.074833661605_dp, &
         0.024335980755_dp,0.007443828535_dp],7.0e-4_dp)
    call check_vector('ZINB PMF arbitrary counts',fit%pmf([0,3],new_design,new_exog_infl=znew), &
        [0.514858660708_dp,0.024335980755_dp],7.0e-4_dp)
    call check_vector('ZINB CDF arbitrary counts',fit%cdf([0,3],new_design,new_exog_infl=znew), &
        [0.514858660708_dp,0.989494273450_dp],7.0e-4_dp)
    call check_vector('ZINB PMF negative counts',fit%pmf([-1,-2],new_design,new_exog_infl=znew), &
        [0.0_dp,0.0_dp],1.0e-12_dp)
    call check_vector('ZINB CDF negative counts',fit%cdf([-1,-2],new_design,new_exog_infl=znew), &
        [0.0_dp,0.0_dp],1.0e-12_dp)
    call check_vector('ZINB pzero',prob_table(:,1),fit%predict_prob_zero(new_design,new_exog_infl=znew), &
        1.0e-12_dp)
    if (any(sum(prob_table,dim=2)>1.0_dp+1.0e-12_dp)) error stop 'Invalid ZINB probability total'
    diag=fit%diagnose(real(count_zinb,dp),uniforms=spread(0.37_dp,1,n))
    call check_diagnostics('ZINB',diag,fit,real(count_zinb,dp), &
        0.583815895196_dp,-0.148314146064_dp, &
        [-0.694144128072_dp,-0.703338707499_dp,-0.712954044569_dp])
    diag=fit%diagnose(real(count_zinb,dp),uniforms=spread(1.0_dp,1,n))
    if (diag%status==0) error stop 'Unit uniform jitter was accepted'
    zinb_saved=fit
    off=[0.10_dp,-0.20_dp]
    expo=[1.2_dp,0.75_dp]
    mu=fit%predict_main(design(1:2,:),new_exog_infl=infl(1:2,:))
    pi=fit%predict_inflation(design(1:2,:),new_exog_infl=infl(1:2,:))
    prediction=fit%predict(design(1:2,:),new_exog_infl=infl(1:2,:),offset=off,exposure=expo)
    call check_vector('ZINB prediction offset/exposure',prediction, &
        (1.0_dp-pi)*mu*exp(off)*expo,1.0e-12_dp)
    zero_prob=fit%predict_prob_zero(design(1:2,:),new_exog_infl=infl(1:2,:),offset=off,exposure=expo)
    call check_vector('ZINB zero offset/exposure',zero_prob, &
        pi+(1.0_dp-pi)*(1.0_dp+fit%alpha*mu*exp(off)*expo)**(-1.0_dp/fit%alpha),1.0e-12_dp)
    v=fit%variance(design(1:2,:),new_exog_infl=infl(1:2,:),offset=off,exposure=expo)
    call check_vector('ZINB variance offset/exposure',v, &
        (1.0_dp-pi)*(mu*exp(off)*expo+(fit%alpha+pi)*(mu*exp(off)*expo)**2),1.0e-12_dp)
    prob_table=fit%predict_prob(design(1:2,:),3,new_exog_infl=infl(1:2,:),offset=off,exposure=expo)
    call check_vector('ZINB offset/exposure probability table P0',prob_table(:,1), &
        zero_prob,1.0e-12_dp)
    call check_vector('ZINB offset/exposure CDF(0)', &
        fit%cdf([0,0],design(1:2,:),new_exog_infl=infl(1:2,:),offset=off,exposure=expo), &
        zero_prob,1.0e-12_dp)

    do i=1,n
        t=real(i,dp)
        off_sample(i)=0.20_dp*sin(t/12.0_dp)
        expo_sample(i)=exp(0.14_dp*cos(t/19.0_dp))
    end do
    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exog_infl=infl, &
        offset=off_sample,exposure=expo_sample)
    call must_fit('ZIP with offset and exposure',fit)
    call check_vector('ZIP offset params',fit%params, &
        [-1.50590086_dp,1.26043626_dp,0.10265388_dp,0.65258835_dp,-0.51550696_dp],8.0e-4_dp)
    call check('ZIP offset LL',fit%llf,-303.3019921257808_dp,1.0e-5_dp)
    call check_vector('ZIP offset in sample', &
        fit%predict(design,new_exog_infl=infl,offset=off_sample,exposure=expo_sample), &
        fit%fittedvalues,1.0e-12_dp)
    fit=zero_inflated_negative_binomial_fit(real(count_zinb,dp),design,exog_infl=infl, &
        offset=off_sample,exposure=expo_sample)
    call must_fit('ZINB with offset and exposure',fit)
    call check_vector('ZINB offset params',fit%params, &
        [-0.93132801_dp,0.56217273_dp,0.26100765_dp,0.76706168_dp, &
        -0.58829675_dp,0.55113117_dp],1.0e-3_dp)
    call check('ZINB offset LL',fit%llf,-335.7156605319589_dp,1.0e-5_dp)
    call check_vector('ZINB offset in sample', &
        fit%predict(design,new_exog_infl=infl,offset=off_sample,exposure=expo_sample), &
        fit%fittedvalues,1.0e-12_dp)
    diag=fit%diagnose(real(count_zinb,dp),uniforms=spread(0.37_dp,1,n))
    if (diag%status/=0) error stop 'Offset/exposure cached diagnostic fit failed'
    call check('Offset/exposure diagnostic log score',diag%mean_log_score,fit%llf/real(n,dp),1.0e-10_dp)
    diag=fit%diagnose(real(count_zinb(1:2),dp),new_exog=design(1:2,:), &
        new_exog_infl=infl(1:2,:),offset=off_sample(1:2),exposure=expo_sample(1:2))
    if (diag%status/=0) error stop 'New-data offset/exposure diagnostics failed'
    call check_vector('Offset/exposure diagnostic P0',diag%prob_zero,fit%prob_zero(1:2),1.0e-12_dp)
    if (allocated(diag%quantile_resid)) error stop 'Random quantile residuals allocated without uniforms'
    diag=fit%diagnose(real(count_zinb,dp),offset=off_sample)
    if (diag%status==0) error stop 'Missing prediction design for supplied offset was accepted'

    ! Cross-family AIC/BIC comparison on an identical count sample/design.
    poisson_fit=glm_poisson(real(count_zinb,dp),design)
    nb2_fit=negative_binomial_fit(real(count_zinb,dp),design)
    fit=zero_inflated_poisson_fit(real(count_zinb,dp),design,exog_infl=infl)
    call must_fit('ZIP fitted to ZINB data for IC comparison',fit)
    if (poisson_fit%status/=0 .or. nb2_fit%status/=0) &
        error stop 'Baseline Poisson or NB2 model failed'
    comparison=compare_count_models(poisson=poisson_fit,nb2=nb2_fit,zip=fit,zinb=zinb_saved)
    if (comparison%status/=0 .or. comparison%nmodels/=4 .or. comparison%nobs/=n) then
        print *, trim(comparison%message)
        error stop 'Model comparison failed'
    end if
    if (any(comparison%delta_aic<0.0_dp) .or. any(comparison%delta_bic<0.0_dp)) &
        error stop 'Negative IC differences'
    call check('Akaike weights sum',sum(comparison%akaike_weight),1.0_dp,1.0e-12_dp)
    call check('BIC weights sum',sum(comparison%bic_weight),1.0_dp,1.0e-12_dp)
    call check('Poisson AIC',comparison%aic(1),poisson_fit%aic,1.0e-12_dp)
    call check('NB2 AIC',comparison%aic(2),nb2_fit%aic,1.0e-12_dp)
    call check('ZIP AIC',comparison%aic(3),fit%aic,1.0e-12_dp)
    call check('ZINB2 AIC',comparison%aic(4),zinb_saved%aic,1.0e-12_dp)
    ! Same-nobs fits can still be for different y; callers must verify identity.
    poisson_fit%nobs=n-1
    comparison=compare_count_models(poisson=poisson_fit,zinb=zinb_saved)
    if (comparison%status==0) error stop 'Mismatched sample length accepted'
    poisson_fit%nobs=n
    comparison=compare_count_models(poisson=poisson_fit)
    if (comparison%status==0) error stop 'Single model accepted for comparison'
    mu=zip_saved%predict_main(new_design(1:1,:),new_exog_infl=znew(1:1,:))
    ! exp(-1000) underflows: naive PMF recurrences starting at k=0 fail here.
    prob_table=zip_saved%predict_prob(new_design(1:1,:),1000, &
        new_exog_infl=znew(1:1,:),offset=[log(1000.0_dp/mu(1))])
    if (.not. ieee_is_finite(prob_table(1,1001)) .or. prob_table(1,1001)<=0.0_dp) &
        error stop 'Large-mean Poisson PMF underflowed incorrectly'
    ! Normalization through k=1000 does not include the right tail.
    if (any(prob_table<0.0_dp) .or. sum(prob_table(1,:))>1.0_dp+1.0e-12_dp) &
        error stop 'Invalid large-mean ZIP probability table'
    fit=zero_inflated_poisson_fit(-real(count_zip,dp),design)
    if (fit%status==0) error stop 'Negative counts accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp)+0.5_dp,design)
    if (fit%status==0) error stop 'Fractional counts accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exog_infl=spread(infl(:,1),2,2))
    if (fit%status==0) error stop 'Rank deficient inflation design accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp),spread(x(:,1),2,2))
    if (fit%status==0) error stop 'Rank deficient count design accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exposure=[-1.0_dp])
    if (fit%status==0) error stop 'Bad exposure length accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exposure=spread(-1.0_dp,1,n))
    if (fit%status==0) error stop 'Negative exposure accepted'
    fit=zero_inflated_poisson_fit(real(count_zip,dp),design,exog_infl=infl,max_iter=1)
    if (fit%status==0) error stop 'ZIP iteration limit not respected'
    fit=zero_inflated_negative_binomial_fit(real(count_zinb,dp),design,exog_infl=infl,max_iter=1)
    if (fit%status==0) error stop 'ZINB iteration limit not respected'
    fit=zero_inflated_poisson_fit(spread(0.0_dp,1,n),design)
    if (fit%status==0) error stop 'All-zero responses accepted'
    fit=zero_inflated_poisson_fit(spread(1.0_dp,1,n),design)
    if (fit%status==0) error stop 'No-zero responses accepted'
    print *, 'test_zero_inflated: PASS'
    ! v0.41.0: analytical marginal effects for both zero-inflated count families.
    ! X and Z partial derivatives must not silently be combined by position.
    step_margin=1.0e-6_dp
    ! v0.43: same X2 predictor enters both log-count and logit-inflation designs.
    joint_effect=zip_saved%joint_marginal_effects(new_design,new_exog_infl=znew, &
        count_columns=[2],gate_columns=[2])
    if (.not. allocated(joint_effect%ame_joint)) error stop 'ZIP joint effects missing'
    call check('ZIP mapped joint AME',joint_effect%ame_joint(1), &
        joint_effect%ame_count(2)+joint_effect%ame_gate(2),1.0e-12_dp)
    xpert=new_design
    zpert=znew
    xpert(:,2)=xpert(:,2)+1.0e-6_dp
    zpert(:,2)=zpert(:,2)+1.0e-6_dp
    call check_vector('ZIP joint derivative from simultaneous change', &
        (zip_saved%predict(xpert,new_exog_infl=zpert)- &
         zip_saved%predict(new_design,new_exog_infl=znew))/1.0e-6_dp, &
        joint_effect%dmean_dx_joint(:,1),4.0e-6_dp)
    if (joint_effect%ame_se_joint(1)<=0.0_dp) error stop 'ZIP mapped joint AME SE'

    margins=zip_saved%marginal_effects(new_design,new_exog_infl=znew)
    call check_vector('ZIP 95% gate AME SE',margins%ame_se_gate, &
        [0.0258783022692_dp,0.0357844998020_dp],2.5e-4_dp)
    call check_vector('ZIP 95% count AME SE',margins%ame_se_count, &
        [0.1134807768630_dp,0.0898670109880_dp,0.1124211197909_dp],2.5e-4_dp)
    if (any(margins%ame_ci_lower_count>=margins%ame_ci_upper_count)) &
        error stop 'ZIP degenerate delta-method intervals'
    call check_vector('ZIP marginal mean',margins%mean, &
        zip_saved%predict(new_design,new_exog_infl=znew),1.0e-12_dp)
    call check_vector('ZIP marginal average count effect',margins%ame_count, &
        sum(margins%dmean_dx_count,dim=1)/2.0_dp,1.0e-12_dp)
    do i=1,size(new_design,2)
        xpert=new_design
        xpert(:,i)=xpert(:,i)+step_margin
        prediction=(zip_saved%predict(xpert,new_exog_infl=znew) &
            -zip_saved%predict(new_design,new_exog_infl=znew))/step_margin
        call check_vector('ZIP finite difference count margin',prediction, &
            margins%dmean_dx_count(:,i),3.0e-6_dp)
    end do
    do i=1,size(znew,2)
        zpert=znew
        zpert(:,i)=zpert(:,i)+step_margin
        prediction=(zip_saved%predict(new_design,new_exog_infl=zpert) &
            -zip_saved%predict(new_design,new_exog_infl=znew))/step_margin
        call check_vector('ZIP finite difference zero margin',prediction, &
            margins%dmean_dx_gate(:,i),3.0e-6_dp)
    end do
    joint_effect=zinb_saved%joint_marginal_effects(new_design,new_exog_infl=znew, &
        count_columns=[2],gate_columns=[2])
    call check('ZINB mapped joint AME',joint_effect%ame_joint(1), &
        joint_effect%ame_count(2)+joint_effect%ame_gate(2),1.0e-12_dp)
    if (joint_effect%ame_se_joint(1)<=0.0_dp) error stop 'ZINB mapped joint AME SE'
    margins=zinb_saved%marginal_effects(new_design,new_exog_infl=znew)
    call check_vector('ZINB 95% gate AME SE',margins%ame_se_gate, &
        [0.0702840072007_dp,0.0730203940647_dp],4.0e-4_dp)
    call check_vector('ZINB 95% count AME SE',margins%ame_se_count, &
        [0.1917740827881_dp,0.1280540624092_dp,0.1460137551784_dp],4.0e-4_dp)
    if (any(margins%ame_ci_lower_gate>=margins%ame_ci_upper_gate)) &
        error stop 'ZINB degenerate delta-method intervals'
    call check_vector('ZINB marginal mean',margins%mean, &
        zinb_saved%predict(new_design,new_exog_infl=znew),1.0e-12_dp)
    do i=1,size(new_design,2)
        xpert=new_design
        xpert(:,i)=xpert(:,i)+step_margin
        prediction=(zinb_saved%predict(xpert,new_exog_infl=znew) &
            -zinb_saved%predict(new_design,new_exog_infl=znew))/step_margin
        call check_vector('ZINB finite difference count margin',prediction, &
            margins%dmean_dx_count(:,i),3.0e-6_dp)
    end do
    do i=1,size(znew,2)
        zpert=znew
        zpert(:,i)=zpert(:,i)+step_margin
        prediction=(zinb_saved%predict(new_design,new_exog_infl=zpert) &
            -zinb_saved%predict(new_design,new_exog_infl=znew))/step_margin
        call check_vector('ZINB finite difference zero margin',prediction, &
            margins%dmean_dx_gate(:,i),3.0e-6_dp)
    end do
    margins=zinb_saved%marginal_effects(new_design,new_exog_infl=znew,offset=off,exposure=expo)
    call check_vector('ZINB marginal offset/exposure mean',margins%mean, &
        zinb_saved%predict(new_design,new_exog_infl=znew,offset=off,exposure=expo),1.0e-12_dp)

contains
    subroutine check_diagnostics(name,d,fit,y,ref_zero,ref_zerostat,ref_quant)
        character(len=*), intent(in) :: name           !! model label
        type(zero_inflated_diagnostics), intent(in) :: d !! diagnostic result
        type(zero_inflated_results), intent(in) :: fit  !! fit with log likelihood
        real(dp), intent(in) :: y(:)                   !! fitted responses
        real(dp), intent(in) :: ref_zero               !! scipy expected zero rate
        real(dp), intent(in) :: ref_zerostat           !! scipy zero-count z statistic
        real(dp), intent(in) :: ref_quant(:)           !! scipy randomized quantile residuals
        if (d%status/=0) then
            print *, name,trim(d%message)
            error stop 'Count diagnostics failed'
        end if
        call check('In-sample logscore equals fitted log likelihood',d%mean_log_score, &
            fit%llf/real(size(y),dp),1.0e-10_dp)
        call check('Observed zero fraction',d%observed_zero_rate, &
            real(count(y==0.0_dp),dp)/real(size(y),dp),1.0e-12_dp)
        call check('Expected zero fraction',d%expected_zero_rate,ref_zero,5.0e-4_dp)
        call check('Zero-count calibration z',d%zero_count_z,ref_zerostat,7.0e-4_dp)
        call check_vector('Randomized quantile residual',d%quantile_resid(1:3),ref_quant,7.0e-4_dp)
        call check_vector('PIT width=PMF',d%pit_upper-d%pit_lower,exp(d%logpmf),5.0e-10_dp)
        if (any(.not. ieee_is_finite(d%pearson_resid))) error stop 'Nonfinite Pearson residuals'
        call check('Pearson chi-square',d%pearson_chi2,sum(d%pearson_resid**2),1.0e-12_dp)
    end subroutine check_diagnostics
    subroutine must_fit(name,fit)
        character(len=*), intent(in) :: name !! fit name
        type(zero_inflated_results), intent(in) :: fit !! fit object
        if (fit%status/=0 .or. .not. fit%converged) then
            print *, name,trim(fit%message),fit%gradient_inf_norm,fit%iterations
            error stop 'Zero-inflated fit failed'
        end if
        print *, trim(name),' params=',fit%params
        print *, trim(name),' LL=',fit%llf, ' BSE=',fit%bse
        if (.not. all(ieee_is_finite(fit%bse))) error stop 'Nonfinite standard errors'
        if (any(fit%bse<=0.0_dp)) error stop 'Nonpositive standard errors'
    end subroutine must_fit
    subroutine check(label,actual,expected,tol)
        character(len=*), intent(in) :: label !! test name
        real(dp), intent(in) :: actual         !! actual value
        real(dp), intent(in) :: expected       !! reference
        real(dp), intent(in) :: tol            !! relative or absolute tolerance
        if (.not. ieee_is_finite(actual) .or. abs(actual-expected)>tol*max(1.0_dp,abs(expected))) then
            print *, trim(label),' actual=',actual,' expected=',expected,' difference=',abs(actual-expected)
            error stop 'Zero-inflated reference mismatch'
        end if
    end subroutine check
    subroutine check_vector(label,actual,expected,tol)
        character(len=*), intent(in) :: label !! vector test name
        real(dp), intent(in) :: actual(:)      !! actual vector
        real(dp), intent(in) :: expected(:)    !! reference vector
        real(dp), intent(in) :: tol            !! tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Incorrect reference vector length'
        do j=1,size(actual)
            call check(label,actual(j),expected(j),tol)
        end do
    end subroutine check_vector
end program test_zero_inflated
