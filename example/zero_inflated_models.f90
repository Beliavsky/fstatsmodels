! SPDX-License-Identifier: MIT
! Compare ZIP and ZINB2 for a reproducible overdispersed zero-inflated sample.
! Counts are an independently generated NumPy reference dataset (seed 20261114).
program zero_inflated_models
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results, zero_inflated_diagnostics, &
        glm_poisson, negative_binomial_fit, glm_results, discrete_results, &
        compare_count_models, count_model_comparison_results, count_marginal_effects
    implicit none
    integer, parameter :: dp=real64, n=240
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
    real(dp) :: x(n,3),z(n,2),y(n),t
    type(zero_inflated_results) :: zip,zinb
    type(glm_results) :: pois
    type(discrete_results) :: nb
    type(count_model_comparison_results) :: ranking
    type(zero_inflated_diagnostics) :: diag
    type(count_marginal_effects) :: joint
    real(dp), allocatable :: probs(:,:)
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)  ! Inflation intercept and first covariate; second count covariate only in x.
    y=real(count_zinb,dp)
    zip=zero_inflated_poisson_fit(y,x,exog_infl=z)
    zinb=zero_inflated_negative_binomial_fit(y,x,exog_infl=z)
    print *, 'ZIP status:',zip%status,trim(zip%message)
    if (zip%status==0) then
        print *, 'ZIP [inflation gamma, count beta]:',zip%params
        print *, 'ZIP log likelihood:',zip%llf
        print *, 'ZIP predictions:',zip%predict(x(1:3,:),new_exog_infl=z(1:3,:))
        print *, 'ZIP zero probabilities:',zip%predict_prob_zero(x(1:3,:),new_exog_infl=z(1:3,:))
    end if
    print *, 'ZINB2 status:',zinb%status,trim(zinb%message)
    if (zinb%status==0) then
        print *, 'ZINB2 [gamma, beta, alpha]:',zinb%params
        print *, 'ZINB2 log likelihood:',zinb%llf
        print *, 'ZINB2 predictions:',zinb%predict(x(1:3,:),new_exog_infl=z(1:3,:))
        print *, 'ZINB2 variances:',zinb%variance(x(1:3,:),new_exog_infl=z(1:3,:))
        ! x(:,2) appears as the second column in both count and inflation designs.
        joint=zinb%joint_marginal_effects(x(1:3,:),new_exog_infl=z(1:3,:), &
            count_columns=[2],gate_columns=[2])
        print *, 'Joint AME for shared X2:',joint%ame_joint(1)
        print *, 'Joint AME delta-method SE:',joint%ame_se_joint(1)
        print *, 'Joint AME 95% CI:',joint%ame_ci_lower_joint(1),joint%ame_ci_upper_joint(1)
    end if
    if (zip%status==0 .and. zinb%status==0) then
        probs=zinb%predict_prob(x(1:3,:),5,new_exog_infl=z(1:3,:))
        print *, 'ZINB P(Y=k) for row 1, k=0:5:',probs(1,:)
        print *, 'ZINB CDF at row counts:', &
            zinb%cdf(count_zinb(1:3),x(1:3,:),new_exog_infl=z(1:3,:))
        diag=zinb%diagnose(y,uniforms=spread(0.5_dp,1,n))
        if (diag%status==0) then
            print *, 'Observed zero fraction:',diag%observed_zero_rate
            print *, 'Expected zero fraction:',diag%expected_zero_rate
            print *, 'Pearson chi-square:',diag%pearson_chi2
            print *, 'First 3 randomized quantile residuals:',diag%quantile_resid(1:3)
        end if
        pois=glm_poisson(y,x)
        nb=negative_binomial_fit(y,x)
        ranking=compare_count_models(poisson=pois,nb2=nb,zip=zip,zinb=zinb)
        if (ranking%status==0) then
            print *, 'Count model comparison: model, AIC, BIC, Akaike weight'
            do i=1,ranking%nmodels
                print *, ranking%names(i),ranking%aic(i),ranking%bic(i),ranking%akaike_weight(i)
            end do
        else
            print *, 'Comparison unavailable: ',trim(ranking%message)
        end if
    end if
end program zero_inflated_models
