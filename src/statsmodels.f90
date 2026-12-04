! SPDX-License-Identifier: MIT
! Convenience umbrella module for the initial statsmodels Fortran port.
module statsmodels
    use statsmodels_resistant_linear_model, only: rlm_det_s, rlm_det_s_results, rlm_det_smm, rlm_det_smm_results
    use statsmodels_robust_covariance, only: cov_det_s, cov_det_s_results, dets_tuning
    use statsmodels_robust_covariance, only: cov_det_mm, cov_det_mm_results, detmm_tuning, detmm_location_efficiency
    use statsmodels_robust_covariance, only: cov_det_mcd, cov_det_mcd_results, coef_normalize_cov_truncated, &
        detcov_success, detcov_invalid, detcov_singular, detcov_numerical
    use statsmodels_local_projections, only : local_projections_fit, local_projections_results, &
        lp_success, lp_invalid, lp_rank_deficient, lp_numerical
    use statsmodels_multiple_breaks, only : bai_perron_fit, multiple_break_results, &
        bp_success, bp_invalid, bp_infeasible, bp_numerical, bp_budget
    use statsmodels_long_memory_diagnostics, only : lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf, &
        variance_ratio_test, detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, &
        dfa_results, lmd_success, lmd_invalid, lmd_degenerate, lmd_numerical, lmd_budget, &
        chow_denning_test, chow_denning_results, maximum_modulus_sf, &
        wright_variance_ratio_test, wright_vr_results, automatic_variance_ratio_test, &
        automatic_vr_results, quadratic_spectral_kernel, &
        automatic_portmanteau_test, automatic_portmanteau_results, &
        generalized_spectral_test, generalized_spectral_results, &
        multivariate_spectral_test, multivariate_spectral_results, &
        spectral_independence_test, spectral_independence_results, &
        dominguez_lobato_test, dominguez_lobato_results
    use statsmodels_arfima, only : fractional_filter, fractional_difference, fractional_integrate, &
        arfima_filter, arfima_simulate, arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, &
        arfima_spectrum, fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, fractional_periodogram_results, long_memory_results, &
        arfima_success, arfima_invalid, arfima_numerical, arfima_budget
    use statsmodels_blocked_rank, only : friedman_test, iman_davenport, kendall_w, quade_test, skillings_mack, &
        blocked_rank_results, blocked_rank_posthoc, blocked_posthoc_results, blocked_rank_success, &
        blocked_rank_invalid, blocked_rank_degenerate, blocked_rank_budget, blocked_rank_numerical
    use statsmodels_rank_multicomp, only : kruskal_wallis, kruskal_wallis_results, &
        rank_multiple_comparisons, rank_multicomp_results, dunn_test, conover_test, nemenyi_test, &
        rank_multi_success, rank_multi_invalid, rank_multi_degenerate, rank_multi_budget
    use statsmodels_additive_backfit, only : additive_model_fit, gam_backfit_fit, &
        additive_backfit_results, additive_backfit_prediction, backfit_success, backfit_invalid, &
        backfit_numerical, backfit_budget
    use statsmodels_smoothing_spline, only : smoothing_spline_fit, smoothing_spline_results, &
        smoothing_spline_prediction, spline_success, spline_invalid, spline_numerical, spline_budget
    use statsmodels_polynomial_smoothers, only : poly_smoother_fit, kernel_smoother_fit, &
        local_polynomial_predict, local_polynomial_cv, poly_smoother_results, kernel_smoother_results, &
        smoother_prediction, smoother_kernel_callback, smoother_success, smoother_invalid, &
        smoother_rank_deficient, smoother_no_support, smoother_numerical
    use statsmodels_mixed_logit, only : mixed_logit_draws, mixed_logit_evaluate, mixed_logit_predict, &
        mixed_logit_fit, mixed_logit_nparams, mixed_logit_evaluation, mixed_logit_prediction, mixed_logit_results, &
        mixed_logit_success, mixed_logit_budget, mixed_logit_invalid, mixed_logit_numerical
    use statsmodels_latent_class_logit, only : latent_class_logit_fit, latent_class_logit_evaluate, &
        latent_class_logit_predict, latent_class_logit_select, latent_logit_results, latent_logit_prediction, &
        latent_logit_evaluation, latent_logit_selection, latent_logit_success, latent_logit_budget, &
        latent_logit_invalid, latent_logit_numerical
    use statsmodels_nested_logit, only : nested_logit_fit, nested_logit_evaluate, nested_logit_predict, &
        nested_logit_results, nested_logit_prediction, nested_logit_success, nested_logit_budget, &
        nested_logit_invalid, nested_logit_numerical
    use statsmodels_subset_multicomp, only : homogeneous_subsets, stepdown, range_stepdown, &
        subset_comparison_results, set_partition, set_remove_subs, subset_partition_results, &
        compact_group_labels, compact_group_results, subset_success, subset_invalid, subset_budget
    use statsmodels_runs_exact, only : runs_distribution, total_runs_prob, runs_prob, success_runs_prob, &
        longest_run_results, longest_run_probability, longest_run_cdf, longest_run_sf, &
        exact_runs_test_results, runstest_exact, exact_runs_success, exact_runs_invalid, exact_runs_budget
    use statsmodels_multicontrast, only : multicontrast_pvalues, simultaneous_contrasts, multicontrast_results, &
        max_t_success, max_t_budget, max_t_invalid
    use statsmodels_contrast_tools, only : contrast_allpairs, contrast_all_one, contrast_diff_mean, &
        contrast_labels, dummy_1d, dummy_product, dummy_nested, dummy_limits, groupmean_d, &
        contrast_product, factorial_contrasts, dummy_transform, dummy_transform_fit, two_way_fit, two_way_results
    use statsmodels_empirical_histogram, only : empiricalcdf, plotting_positions, plotting_positions_w1d, meppf, &
        quantiles, scoreatpercentile, percentileofscore, edf_normal_inverse_transformed, &
        histdist, histdist_from_counts, histogram_distribution, optimize_binning
    use statsmodels_arma_fft, only : arma_fft_spectrum, arma_frequency_response, arma_fft_acovf, &
        arma_fft_filter, arma_fft_simulate, arma_spectrum_results, arma_fft_covariance_results, &
        arma_fft_filter_results, arma_fft_success, arma_fft_invalid, arma_fft_nonstationary, &
        arma_fft_numerical, arma_fft_budget
    use statsmodels_varma_filter, only : varma_recursion_results, varma_filter, var_filter, &
        varma_legacy_filter, var_legacy_filter, varma_simulate, varma_forecast, varma_irf, &
        varma_forecast_cov, matrix_lag_product, matrix_lag_left_divide, varma_success, varma_invalid, varma_overflow
    use statsmodels_movstat, only : movmean, movmoment, movvar, movorder
    use statsmodels_gaussian_mixture, only : gaussian_mixture_fit, gaussian_mixture_select, &
        gaussian_mixture_results, gaussian_mixture_selection, gmmix_success, gmmix_budget, gmmix_invalid, gmmix_singular
    use statsmodels_mv_elliptical_fit, only : mvnormal_fit, mvt_fit, mv_elliptical_fit, mv_elliptical_fit_results, &
        mv_fit_success, mv_fit_budget, mv_fit_invalid, mv_fit_singular
    use statsmodels_mv_elliptical, only : mv_elliptical_distribution, mvnormal, mvt
    use statsmodels_kernel_regression_significance, only : test_regcoef, test_regcoef_c, test_regcoef_d, &
        regcoef_results, regcoef_success, regcoef_invalid, regcoef_degenerate, regcoef_budget
    use statsmodels_functional_form, only : test_fform, fform_statistic, fform_results, &
        fform_estimator_callback, fform_predict_callback, fform_success, fform_invalid, &
        fform_degenerate, fform_fit_failed, fform_budget
    use statsmodels_semiparametric, only : semilinear_fit, partially_linear_fit, single_index_fit, single_index_cv, &
        semilinear_results, single_index_results, semiparametric_prediction
    use statsmodels_gof_continuous, only : continuous_gof, continuous_gof_uniform, continuous_gof_results, gof_bootstrap, &
        gof_cdf_callback, gof_logtails_callback, gof_bootstrap_callback, gof_ks_one_sf, gof_asymptotic_sf, &
        gof_dplus, gof_dminus, gof_d, gof_kuiper, gof_cvm, gof_watson, gof_circular, gof_ad, gof_nstats, &
        gof_stat_names, gof_cont_success, gof_cont_invalid, gof_cont_bootstrap_failed, asquare
    use statsmodels_otherdist, only : parametric_mixture_distribution, clipped_continuous_distribution, &
        mixture_pmf_callback, mixture_component_builder, mixture_success, mixture_invalid, mixture_cutoff, mixture_budget
    use statsmodels_quantize, only : probability_grid_axis, probability_grid_results, prob_mv_grid, &
        prob_quantize_cdf, prob_bv_rectangle, quantize_cdf_callback, quantize_bivariate_cdf_callback, &
        quantize_rectangle_callback, quantize_success, quantize_invalid, quantize_invalid_probability, quantize_budget
    use statsmodels_mv_measures, only : gaussian_kde_fit, gaussian_kde_results, &
        kde_information_results, binned_information_results, mutualinfo_kde, mutualinfo_kde_fit, &
        mutualinfo_kde_2sample, mutualinfo_kde_2sample_fit, mutualinfo_binned, mutualinfo_binned_fit
    use statsmodels_order_statistics, only : order_statistic_distribution, order_statistic_scalar_callback, &
        order_statistic_logtails_callback, order_statistic_logtails, order_statistic_logdensity
    use statsmodels_genpareto, only : genpareto_pdf, genpareto_logpdf, genpareto_cdf, genpareto_sf, &
        genpareto_logcdf, genpareto_logsf, genpareto_ppf, genpareto_isf, genpareto_moment, genpareto_entropy, &
        genpareto_rvs, genpareto2_pdf, genpareto2_logpdf, genpareto2_cdf, genpareto2_sf, genpareto2_ppf, &
        genpareto2_isf, paramstopot, paramsfrompot, meanexcess, meanexcess_emp, genpareto_fit, &
        genpareto_fit_results, pot_fit, pot_results, pot_threshold_diagnostics, pot_threshold_result
    use statsmodels_kou_jump_diffusion, only : kou_jump_model, kou_jump_fit, kou_jump_results
    use statsmodels_stochastic_volatility, only : cir_model, cir_fit, cir_fit_results, heston_model, cir_subordinated_brownian, &
        nc_chisquare_pdf, nc_chisquare_logpdf, nc_chisquare_cdf, nc_chisquare_sf, &
        nc_chisquare_logcdf, nc_chisquare_logsf, nc_chisquare_random
    use statsmodels_levy_processes, only : levy_model, levy_fit, levy_fit_results, levy_vg, levy_ig, levy_nig, &
        inverse_gaussian_random, inverse_gaussian_logpdf, inverse_gaussian_cdf, schout2contank
    use statsmodels_jump_diffusion, only : compound_poisson_simulate, compound_poisson_cumulants, compound_poisson_cf, &
        compound_jump_callback, compound_jump_cf_callback, poisson_random, merton_jump_model, merton_jump_fit, merton_jump_results
    use statsmodels_diffusion, only : diffusion_model, diffusion_fit_results, diffusion_fit, &
        diffusion_arithmetic, diffusion_geometric, diffusion_ou, diffusion_schwartz, &
        brownian_bridge_moments, brownian_bridge_simulate, euler_maruyama, diffusion_coefficient
    use statsmodels_infotheo, only : shannonentropy, shannoninfo, renyientropy, tsallisentropy, &
        condentropy, mutualinfo, corrent, covent, crossentropy, kl_divergence, information_divergence, &
        gencrossentropy, logbasechange, natstobits, bitstonats, discretize, empirical_joint, empirical_joint_results
    use statsmodels_short_panel_gls, only : short_panel_gls_fit, short_panel_gls2_fit, short_panel_gls_results
    use statsmodels_panel_ar1, only : panel_ar1_fit, panel_ar1_results
    use statsmodels_panel_regression, only : panel_fit, panel_regression_fit, panel_regression_results, repanel_cov
    use statsmodels_multivariate_probability, only : mv_rectangle_probability, mv_probability_result, &
        mvstdnormcdf, mvstdtprob, mvnormcdf, multivariate_t_rvs, mv_prob_success, mv_prob_budget, mv_prob_invalid
    use statsmodels_skew_distributions, only : skewnorm_pdf, skewnorm_logpdf, skewnorm_cdf, skewnorm_sf, &
        skewnorm_logcdf, skewnorm_logsf, skewnorm_ppf, skewnorm_isf, skewnorm_stats, skewnorm_rvs, &
        acskewt_pdf, acskewt_logpdf, acskewt_cdf, acskewt_sf, acskewt_logcdf, acskewt_logsf, &
        acskewt_ppf, acskewt_isf, acskewt_stats, acskewt_rvs, skew_distribution_stats
    use statsmodels_transformed_distribution, only : transformed_distribution, transformed_scalar_callback, &
        transformed_logtails_callback
    use statsmodels_binned_distribution, only : binned_distribution_fit, fitbinned, fitbinnedgmm, &
        binned_distribution_results, binned_probabilities
    use statsmodels_maximum_spacing, only : mps_fit, fit_mps, logmps, mps_criterion, mps_results, &
        mps_logtails_callback, mps_logtails_jacobian_callback
    use statsmodels_density_orthopoly, only : density_orthopoly_fit, density_orthopoly_select, &
        density_orthopoly_results, density_orthopoly_selection, orthopoly_vander
    use statsmodels_kernel_ridge, only : kernel_ridge_fit, kernel_ridge_select, kernel_ridge_results, &
        kernel_ridge_selection, kernel_ridge_callback
    use statsmodels_oneway_ls, only : oneway_ls_fit, oneway_ls, oneway_ls_results, oneway_ls_pair_result
    use statsmodels_theil_gls, only : theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results
    use statsmodels_poisson_diagnostics, only: test_poisson_dispersion, test_poisson_zeros, &
        test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh, &
        poisson_dispersion_results, poisson_zero_test_result, poisson_inflation_test_result
    use statsmodels_poisson_diagnostics, only: test_chisquare_prob, test_poisson_dispersion_generic, &
        count_probability_test_result, poisson_variance_test_result
    use statsmodels_armax_gls, only : armax_gls_fit, armax_gls_results
    use statsmodels_feasible_gls, only : feasible_gls_fit, gls_het_fit, feasible_gls_results
    use statsmodels_gee_ar1, only : gee_ar1_fit, gee_ar1_pearson_correlation
    use statsmodels_extreme_value_copula, only : extreme_value_copula, &
        extreme_value_fit_results, ev_asym_logistic, ev_husler_reiss, &
        ev_asym_mixed, ev_fit_mle
    use statsmodels_glm_influence, only : glm_influence, glm_influence_results
    use statsmodels_kernel_survival, only : kernel_survfunc_right, kernel_survival_from_scores, &
        kernel_survival_results, kernel_cumincidence_right, kernel_cumincidence_from_scores, &
        kernel_cumincidence_results
    use statsmodels_mle_influence, only : mle_influence, mle_influence_results
    use statsmodels_burg_ar, only : burg_ar_fit, burg_ar, burg_ar_results
    use statsmodels_ar_moment_estimators, only : durbin_levinson_ar_fit, yule_walker_ar_fit, &
        ar_moment_results
    use statsmodels_glm_negative_binomial, only : glm_negative_binomial_log, glm_negative_binomial, &
        glm_negative_binomial_results, glm_nb_loglike, glm_negative_binomial_fit_regularized, glm_nb_regularized_results
    use statsmodels_glm_power, only : glm_gamma_log, glm_inverse_gaussian_log, &
        glm_tweedie_log, glm_power_results, glm_gamma, glm_inverse_gaussian, glm_gaussian, glm_tweedie, &
        tweedie_loglike_obs, tweedie_loglike
    use statsmodels_zero_inflated_generalized_poisson, only : &
        zero_inflated_generalized_poisson_fit, zigp_results, zigp_loglike_score, &
        zigp_information, zigp_probabilities
    use statsmodels_tweedie_power, only: estimate_tweedie_power, tweedie_power_result, &
        glm_tweedie_fit_power, tweedie_power_fit_result
    use statsmodels_glm_power_enet, only: glm_power_fit_regularized, glm_power_regularized_results, &
        glm_gaussian_fit_regularized, glm_tweedie_fit_regularized
    use statsmodels_sqrt_lasso, only: sqrt_lasso_fit, sqrt_lasso_results
    use statsmodels_elastic_net, only : elastic_net_fit, elastic_net_results
    use statsmodels_nonlinear_ls, only : nonlinear_ls_fit, nonlinear_ls_results, &
        nonlinear_ls_predictor, nonlinear_ls_jacobian
    use statsmodels_truncated_generalized_poisson, only : truncated_generalized_poisson_fit, &
        truncated_generalized_poisson_results, truncated_generalized_poisson_loglike_score, &
        truncated_generalized_poisson_information, truncated_generalized_poisson_probabilities
    use statsmodels_generalized_poisson, only : generalized_poisson_fit, generalized_poisson_results, &
        generalized_poisson_loglike_score, generalized_poisson_information, generalized_poisson_probabilities
    use statsmodels_treatment_effects, only : teffects_fit, treatment_effects_fit, treatment_effects_results, &
        overlap_summary, balance_table, te_overlap_results, te_balance_results
    use statsmodels_truncated_negbin, only : negative_binomial_p_fit, negative_binomial_p_results, &
        negative_binomial_p_loglike_score, negative_binomial_p_information, &
        negative_binomial_p_probabilities, negative_binomial_p_score_obs
    use statsmodels_truncated_negbin, only : truncated_negbin_fit, truncated_negbin_results, &
        truncated_negbin_loglike_score, truncated_negbin_information, truncated_negbin_probabilities
    use statsmodels_truncated_poisson, only : truncated_poisson_fit, truncated_poisson_results, &
        truncated_poisson_loglike_score, truncated_poisson_information, truncated_poisson_probabilities
    use statsmodels_mnlogit, only : mnlogit_fit, multinomial_logit_fit, mnlogit_results, &
        mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities, mnlogit_fit_regularized, &
        mnlogit_marginal_effects, mnlogit_marginal_effects_results
    use statsmodels_tmodel, only : student_t_regression_fit, student_t_regression_results, &
        student_t_regression_loglike_score, student_t_regression_information
    use statsmodels_betareg, only : beta_regression_fit, beta_regression_results, &
        beta_regression_loglike_score, beta_regression_information
    use statsmodels_sur, only : sur_fit, seemingly_unrelated_fit, sur_results
    use statsmodels_sem2sls, only : sem2sls_fit, sem2sls_results
    use statsmodels_gls, only : gls_fit, gls, gls_results
    use statsmodels_gp_projected, only : gp_projected_fit, gp_projected_results
    use statsmodels_gp_exact, only : gp_exact_fit, gp_exact_results, gp_rbf_covariance
    use statsmodels_process_regression, only : process_mle_fit, process_mle_evaluate, &
        process_mle_loglike, process_mle_score, process_gaussian_covariance, process_mle_results
    use statsmodels_ros, only : impute_ros, impute_ros_values, cohn_numbers, &
        ros_imputation_results, ros_cohn_results
    use statsmodels_hannan_rissanen, only : hannan_rissanen, hannan_rissanen_results
    use statsmodels_simulation_smoother, only : simulation_smoother, simulation_smoother_results
    use statsmodels_news, only : statespace_news, statespace_news_from_system, dynamic_factor_mq_news, &
        statespace_news_results
    use statsmodels_news_timevarying, only : statespace_news_from_time_varying_system, &
        statespace_news_kalman
    use statsmodels_deterministic, only : deterministic_terms_result, &
        deterministic_process_model, deterministic_process, &
        time_trend, seasonality, fourier_terms
    use statsmodels_descriptivestats, only : describe, describe_numeric, descriptive_stats_results
    use statsmodels_edgeworth, only : edgeworth_normal_distribution, &
        edgeworth_evaluation_result, expanded_normal, cumulant_from_moments
    use statsmodels_bernstein, only : bernstein_evaluation_result, &
        bernstein_uv_distribution, bernstein_bv_distribution, &
        bernstein_uv_from_cdf, bernstein_uv_from_data, &
        bernstein_bv_from_cdf, bernstein_bv_from_data, bernstein_bv_marginal
    use statsmodels_asymmetric_kernels, only : asymmetric_kernel_result, &
        pdf_kernel_asym, cdf_kernel_asym, &
        kernel_pdf_beta, kernel_cdf_beta, &
        kernel_pdf_beta2, kernel_cdf_beta2, &
        kernel_pdf_gamma, kernel_cdf_gamma, &
        kernel_pdf_gamma2, kernel_cdf_gamma2, &
        kernel_pdf_invgamma, kernel_cdf_invgamma, &
        kernel_pdf_invgauss, kernel_cdf_invgauss, &
        kernel_pdf_recipinvgauss, kernel_cdf_recipinvgauss, &
        kernel_pdf_bs, kernel_cdf_bs, &
        kernel_pdf_lognorm, kernel_cdf_lognorm, &
        kernel_pdf_weibull, kernel_cdf_weibull
    use statsmodels_empirical_distribution, only : step_function_results, &
        monotone_inverse_results, step_function, stepfunction, ecdf, &
        ecdf_discrete, ecdfdiscrete, monotone_fn_inverter, monotone_inverse_grid
    use statsmodels_discretized_mle, only : discretized_model_fit, &
        discretized_model_fit_results, discretized_model_loglike
    use statsmodels_discretized_count, only : discretized_count, &
        discretized_count_model, discretized_count_quantile_results, &
        discretized_count_family, discretized_count_callbacks, &
        continuous_probability_function
    use statsmodels_discrete_distributions, only : count_distribution_results, &
        genpoisson_p, truncatedpoisson, truncatednegbin, &
        zipoisson, zigenpoisson, zinegbin
    use statsmodels_rank_compare, only : rank_compare_2indep, rank_compare_2ordinal, &
        brunner_munzel, rank_compare_results, rank_prob_test_results, rank_tost_results, &
        samplesize_rank_compare_onetail, power_rank_compare_onetail, &
        rank_samplesize_results, rank_power_results
    use statsmodels_multivariate_mean, only : hotelling_t2_results, &
        mvmean_confint_results, test_mvmean, test_mvmean_2indep, &
        test_mvmean_fromstats, test_mvmean_2indep_fromstats, &
        confint_mvmean, confint_mvmean_fromstats, hotelling_region_contains
    use statsmodels_multivariate_cov, only : covariance_test_results, &
        test_cov_oneway, test_cov_spherical, test_cov_diagonal, &
        test_cov_blockdiagonal, test_cov
    use statsmodels_bds, only : bds_results, bds, bds_test, bds_values
    use statsmodels_ardl, only : ardl_fit, uecm_fit, ardl_select_order, &
        ardl_results, uecm_results, ardl_order_selection_results, bounds_test_results
    use statsmodels_regression, only : ols, wls, add_constant, regression_results, hypothesis_results
    use statsmodels_power_planning, only : two_sample_power_results, two_sample_size_results, &
        power_proportions_2indep, samplesize_proportions_2indep_onetail, &
        power_poisson_ratio_2indep, power_poisson_diff_2indep, power_negbin_ratio_2indep, &
        rate_equivalence_power_results, power_equivalence_poisson_2indep, &
        power_equivalence_neginb_2indep
    use statsmodels_oaxaca, only : oaxaca_two_fold, oaxaca_three_fold, oaxaca_results
    use statsmodels_kernel_censored_regression, only : censored_kernel_fit, &
        censored_kernel_cv, censored_kernel_bandwidth, censored_kernel_fit_auto, &
        censored_kernel_results, censored_kernel_cv_results, &
        censored_kernel_bandwidth_results, censored_kernel_weights
    use statsmodels_kernel_regression, only : kernel_regression, kernel_regression_fit, &
        kernel_regression_cv, kernel_regression_results, kernel_cv_results, &
        kernel_regression_fit_auto, kernel_regression_bandwidth, kernel_regression_aic, &
        kernel_bandwidth_results, kernel_aic_results
    use statsmodels_delta_method, only : nonlinear_delta_method, delta_method, nonlinear_delta_results
    use statsmodels_sandwich_covariance, only : sandwich_covariance_result, &
        two_way_cluster_covariance_result, cov_white_simple, cov_hac, &
        cov_cluster, cov_cluster_2groups, cov_nw_panel, cov_nw_groupsum
    use statsmodels_moment_helpers, only : mc2mnc, mnc2mc, mnc2cum, cum2mc, &
        mc2cum, mvsk2mc, mvsk2mnc, mc2mvsk, mnc2mvsk, &
        cov2corr, corr2cov, se_cov
    use statsmodels_qif, only : qif_fit, qif_objective, qif_results, qif_objective_results
    use statsmodels_categorical_gee, only : ordinal_gee_fit, ordinal_gee, &
        nominal_gee_fit, nominal_gee, categorical_gee_results, &
        ordinal_gee_global_odds_fit, nominal_gee_global_odds_fit
    use statsmodels_glsar, only : glsar_fit, glsar, glsar_fit_given_rho, glsar_results, &
        glsar_yule_walker, glsar_whiten_vector, glsar_whiten_matrix
    use statsmodels_rolling, only : rolling_results, rolling_ols_fit, rolling_wls_fit, &
        rolling_ols, rolling_wls
    use statsmodels_recursive_ls, only : recursive_ls_fit, recursive_ls, &
        recursive_ls_results, recursive_ls_bounds_results
    use statsmodels_iv_gmm, only : dist_quantiles_gmm_fit, dist_quantiles_gmm_results, &
        dist_cdf_callback, dist_cdf_jacobian_callback
    use statsmodels_iv_gmm, only : gmm_fit, gmm_cue_fit, gmm_cue_criterion, gmm_results, &
        gmm_moment_callback, gmm_jacobian_callback
    use statsmodels_iv_gmm, only : iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, &
        iv_gmm_results, iv_prediction_callback, linear_ivgmm_cue_fit, ivgmm_cue_fit, ivgmm_cue_criterion
    use statsmodels_denton, only : dentonm, denton_results, denton_results_matrix
    use statsmodels_anovarm, only : anova_rm, anova_rm_results
    use statsmodels_anova_lm, only : anova_lm, anova_lm_results, &
        anova_lm_compare, anova_lm_compare_results
    use statsmodels_inter_rater, only : rater_counts_results, kappa_results, &
        aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa, krippendorff_alpha
    use statsmodels_knockoff, only : knockoff_design_results, regression_fdr_results, &
        knockoff_effect_results, knockoff_equi_design, regression_fdr_fit, &
        regression_fdr_from_stats, knockoff_forward_effects, knockoff_elasticnet_effects
    use statsmodels_cancorr, only : cancorr_fit, canonical_correlation_fit, &
        canonical_correlation_results, canonical_correlation_test_results, &
        canonical_correlation_tests
    use statsmodels_gof, only : gof_test_results, lilliefors, kstest_fit, &
        kstest_normal, kstest_exponential, normal_ad, anderson_statistic_normal, chisquare_effectsize
    use statsmodels_gof_discrete, only : powerdiscrepancy, power_discrepancy_result, &
        power_discrepancy_array_result, discrete_gof_binning_result, &
        discrete_gof_test_result, gof_binning_discrete, gof_chisquare_discrete
    use statsmodels_dist_dependence, only : distance_statistics, distance_covariance, &
        distance_correlation, distance_variance, distance_covariance_test, &
        distance_dependence_results, distance_independence_test_results, &
        mdd_statistics, mdd_test, mdd_results, mdd_test_results, mdd_success, mdd_invalid, mdd_degenerate, mdd_budget, &
        mdd_statistics_fast, mddm_fit, mddm_results, mdd_screen, mdd_screen_results, mdd_eigen_failure, &
        lagged_mddm_fit, lagged_mddm_results, &
        mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results, &
        partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results, &
        vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    use statsmodels_dimred, only : dimred_results, sir_fit, phd_fit, save_fit, &
        sliced_inverse_regression_fit, principal_hessian_directions_fit, &
        sliced_average_variance_fit
    use statsmodels_dimred_regularized, only : regularized_sir_model, &
        regularized_sir_results, regularized_sir_prepare, sir_fit_regularized, &
        sliced_inverse_regression_fit_regularized
    use statsmodels_core, only : covariance_reduction_model, covariance_reduction_results, &
        covariance_reduction_prepare, covariance_reduction_fit, core_fit
    use statsmodels_regularized_covariance, only : regularized_inv_covariance_fit, &
        regularized_inv_covariance, regularized_inverse_covariance_results
    use statsmodels_kernel_covariance, only : kernel_covariance, &
        kernel_covariance_model, kernel_covariance_result
    use statsmodels_correlation_tools, only : corr_clipped, corr_nearest, &
        cov_nearest, corr_thresholded, cov_ridge_regularize, correlation_dense, &
        correlation_repair_results, thresholded_correlation_results, &
        corr_nearest_factor, cov_nearest_factor_homog, &
        factored_psd_matrix, factor_correlation_results
    use statsmodels_filters, only : hpfilter, bkfilter, cffilter, hamilton_filter, &
        filter_results, filter_results_2d, recursive_filter, convolution_filter, &
        miso_lfilter, miso_lfilter_result, miso_filter_results, fftconvolve3, fftconvolveinv
    use statsmodels_seasonal, only : seasonal_decompose, stl_fit, stl_decompose, &
        seasonal_decomposition_results, seasonal_decomposition_results_2d
    use statsmodels_mstl, only : mstl_fit, mstl_decompose, mstl_results
    use statsmodels_stl_forecast, only : stl_forecast_fit, stl_forecast_results, stl_forecast_components
    use statsmodels_mice, only : mice_data, mice_ols_results, mice_pooled_results, &
        mice_initialize, mice_ols, mice_pool, mice_fit
    use statsmodels_bayes_mi, only : bayes_gauss_mi, bayes_gauss_conditional_results, &
        bayes_gauss_initialize, bayes_gauss_fit
    use statsmodels_unitroot, only : zivot_andrews, range_unit_root_test, &
        za_results, range_unitroot_results
    use statsmodels_block_jackknife, only : block_jackknife, block_jackknife_scalar, &
        block_jackknife_vector, block_jackknife_results, block_jackknife_vector_results
    use statsmodels_leybourne, only : leybourne, leybourne_results
    use statsmodels_tsa, only : breakvar_heteroskedasticity_test, &
        breakvar_results, breakvar_matrix_results
    use statsmodels_leybourne, only : leybourne, leybourne_results
    use statsmodels_tsatools, only : lagmat, lagmat_result, lagmat_results, lagmat2ds, &
        add_lag, add_trend, detrend
    use statsmodels_tsa, only : acf, acovf, pacf_yw, pacf_burg, pacf_burg_result, pacf_burg_results, &
        pacf_ols, pacf_ols_result, pacf_ols_results, &
        levinson_durbin, levinson_durbin_result, levinson_durbin_results, &
        innovations_algo, innovations_algo_values, innovations_filter, innovations_results, &
        pccf, pccf_result, pccf_results, &
        ccovf, ccf, ccf_result, ccf_results, &
        acorr_ljungbox, durbin_watson, &
        grangercausalitytests, granger_tests_results, granger_lag_results, &
        autoreg_results, autoreg_fit, adfuller, kpss, coint, coint_results, &
        stationarity_results, autoreg_select_order, lag_order_results
    use statsmodels_arima, only : arima_css, arima_results
    use statsmodels_arima_mle, only : arima_mle
    use statsmodels_innovations_estimator, only : innovations, innovations_ma_fit, &
        innovations_estimation_results
    use statsmodels_innovations_mle, only : innovations_mle, innovations_mle_results, &
        arma_innovations_exact, innovations_likelihood_results
    use statsmodels_arma_order, only : arma_order_select_ic, arma_order_selection_results
    use statsmodels_arma_process, only : arma_acovf, arma_acf, arma_acovf_result, &
        arma_acf_result, arma_theoretical_results, arma_pacf, arma_pacf_result, &
        arma_impulse_response, arma_impulse_response_result, arma2ma, arma2ar, &
        arma2ma_result, arma2ar_result, arma_generate_sample, arma_generate_sample_result, &
        arma_simulation_results, arma_periodogram, arma_periodogram_result, arma_periodogram_results, &
        lpol_fima, lpol_fiar, lpol_sdiff, lpol_fima_result, lpol_fiar_result, lpol_sdiff_result, &
        lpol2index, lpol2index_values, index2lpol, index2lpol_result, &
        lag_polynomial_results, lag_polynomial_sparse, &
        deconvolve, deconvolve_result, deconvolve_values, deconvolution_results, &
        ar2arma, ar2arma_values, ar2arma_results
    use statsmodels_sarimax, only : sarimax_mle, sarimax_results, &
        sarimax_select_order, sarimax_order_selection_results
    use statsmodels_sarimax_state, only : sarimax_smooth, sarimax_smoothing_results, &
        sarimax_diagnostics, sarimax_diagnostic_results
    use statsmodels_duration, only : survfunc_right, survfunc_results, survdiff, survdiff_results, &
        surv_quantile_ci_results, surv_band_results, &
        phreg_fit, phreg_results, cumincidence_right, cumincidence_results, &
        phreg_fit_regularized, phreg_regularized_results, phreg_diagnostics, phreg_diagnostic_results
    use statsmodels_gee_score, only : gee_compare_score_test, gee_score_test, gee_score_test_result
    use statsmodels_gee_constrained, only: gee_fit_constrained, gee_constrained_results
    use statsmodels_gee, only : gee_fit, gee_weighted_fit, gee_results, gee_fit_regularized, &
        gee_scad_fit, gee_regularized_results, gee_nested_fit, gee_nested_results, &
        gee_unstructured_fit, gee_unstructured_results, gee_stationary_fit, gee_stationary_results, &
        gee_qic, gee_qic_results
    use statsmodels_conditional, only : conditional_logit_fit, conditional_poisson_fit, conditional_results, &
        conditional_logit_fit_regularized, conditional_poisson_fit_regularized
    use statsmodels_conditional_enet, only : conditional_enet_result
    use statsmodels_conditional_mnlogit, only : conditional_mnlogit_fit, conditional_mnlogit_results, &
        conditional_mnlogit_fit_regularized
    use statsmodels_mixedlm, only : mixedlm_fit, mixedlm_results, mixedlm_random_slope_fit
    use statsmodels_manova, only : manova_fit, manova_mv_test, manova_results, manova_from_fit
    use statsmodels_multivariate_ls, only : multivariate_ls_fit, multivariate_ls_results
    use statsmodels_factor, only : factor_fit, factor_fit_corr, factor_results
    use statsmodels_factor_rotation, only : rotate_factors, factor_rotation_results, &
        target_rotation, procrustes
    use statsmodels_pca, only : pca_fit, pca_results
    use statsmodels_exponential_smoothing, only : holt_winters_fit, holt_winters_results, &
        ets_fit, ets_results, smoothing_results
    use statsmodels_theta, only : theta_fit, theta_results, theta_components
    use statsmodels_ss_exponential_smoothing, only : ss_exponential_smoothing_fit, &
        ss_exponential_smoothing_results, ss_es_forecast_results
    use statsmodels_structural, only : unobserved_components_fit, &
        unobserved_components_results, uc_forecast_results
    use statsmodels_markov_switching, only : markov_regression_fit, &
        markov_autoregression_fit, markov_switching_results, markov_forecast_results
    use statsmodels_dynamic_factor, only : dynamic_factor_fit, &
        dynamic_factor_results, dynamic_factor_forecast_results
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_fit, &
        dynamic_factor_mq_results, dynamic_factor_mq_forecast_results
    use statsmodels_varmax, only : varmax_fit, varmax_results, varmax_forecast_results
    use statsmodels_bayes_mixed_glm_vb, only : bayes_mixed_glm_vb_fit, &
        binomial_bayes_mixed_glm_vb_fit, poisson_bayes_mixed_glm_vb_fit, &
        bayes_mixed_glm_vb_results, bayes_mixed_glm_vb_elbo
    use statsmodels_bayes_mixed_glm, only : bayes_mixed_glm_map, binomial_bayes_mixed_glm_fit, &
        poisson_bayes_mixed_glm_fit, bayes_mixed_glm_results
    use statsmodels_multicollinearity, only : vif, vif_ridge, collinear_index, &
        multicol_success, multicol_invalid, multicol_numerical
    use statsmodels_outliers_influence, only : ols_influence, outlier_test, &
        variance_inflation_factor, ols_influence_results, outlier_test_results, vif_results
    use statsmodels_stability, only : cusum_results, hansen_results, &
        breaks_cusumolsresid, breaks_hansen, linear_reset, &
        recursive_ols_results, recursive_olsresiduals, recursive_olsresiduals_from_data
    use statsmodels_diagnostic, only : het_arch, diagnostic_results, normality_results, &
        goldfeldquandt_results, het_goldfeldquandt, linear_lm, acorr_lm, &
        compare_j, compare_cox, nonnested_results, &
        compare_encompassing, encompassing_results, encompassing_direction, &
        compare_vuong, vuong, vuong_results, &
        het_breuschpagan, het_white, acorr_breusch_godfrey, jarque_bera
    use statsmodels_specification, only : specification_test_results, linear_harvey_collier, &
        linear_rainbow, spec_white, spec_white_fit
    use statsmodels_binary_margins, only: binary_marginal_effects, binary_marginal_effects_results, &
        count_mean_marginal_effects, count_mean_marginal_effects_results => binary_marginal_effects_results, &
        glm_mean_marginal_effects, glm_mean_marginal_effects_results => binary_marginal_effects_results
    use statsmodels_glm, only : glm_binomial, glm_poisson, glm_results, &
        glm_regularized_results, glm_binomial_fit_regularized, glm_poisson_fit_regularized
    use statsmodels_glm_wald, only: glm_contrast_results, glm_wald_results, glm_t_test, glm_wald_test, &
        glm_wald_term_results, glm_wald_term_row, glm_wald_constraint, glm_wald_test_terms
    use statsmodels_glm_prediction, only: glm_prediction_results, glm_prediction_from_params
    use statsmodels_glm_score, only: glm_score_test, glm_score_test_constrained, &
        glm_score_test_from_null, glm_score_test_result, glm_score_test_general, glm_score_test_from_eta
    use statsmodels_glm_constrained, only: glm_fit_constrained, glm_constrained_results, &
        glm_fit_constrained_general, glm_general_constrained_results, glm_constrained_prediction_results, &
        glm_constrained_influence_results
    use statsmodels_robust, only : rlm_fit, rlm_results
    use statsmodels_robust_scale, only : robust_mad, robust_iqr, qn_scale, &
        huber_proposal2, huber_scale_fit, robust_scale_results
    use statsmodels_discrete, only : probit_fit, negative_binomial_fit, discrete_results, &
        probit_fit_regularized, probit_loglike_score_info
    use statsmodels_count_margins, only: count_marginal_effects, count_wild_bootstrap_results, &
        count_wild_cluster_bootstrap
    use statsmodels_count_restricted, only: count_joint_wald_results, count_joint_wild_results, &
        count_joint_region_results, count_restricted_wild_results, count_bootstrap_confidence_set, &
        count_parametric_lr_results, count_mc_sequential_bounds, count_mc_alpha_spend
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results, &
        hurdle_negative_binomial_p_fit, hurdle_fit_regularized, hurdle_regularized_results, hurdle_l1_diagnostics
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, &
        zero_inflated_negative_binomial_fit, zero_inflated_results, zero_inflated_diagnostics, &
        zero_inflated_negative_binomial_p_fit, zero_inflated_negative_binomial_p_loglike_score, &
        zero_inflated_poisson_loglike_score
    use statsmodels_count_compare, only: compare_count_models, count_model_comparison_results
    use statsmodels_ordered, only : ordered_logit_fit, ordered_probit_fit, ordered_fit, ordered_results, &
        ordered_marginal_effects, ordered_marginal_effects_results
    use statsmodels_quantile, only : quantreg_fit, quantreg_results
    use statsmodels_quantile_regularized, only: quantreg_fit_regularized, quantreg_regularized_results
    use statsmodels_var, only : var_fit, var_select_order, var_results, &
        var_order_results, granger_causality_results
    use statsmodels_svar, only : svar_fit, svar_fit_from_var, svar_results
    use statsmodels_gam, only : gam_bspline_smoother, gam_results, bsplines, glm_gam_fit
    use statsmodels_mediation, only : mediation_fit, mediation_results, mediation_effect_names
    use statsmodels_meta_analysis, only : combine_effects, effectsize_smd, &
        effectsize_2proportions, meta_effects, meta_analysis_results
    use statsmodels_multitest, only : multipletests, fdrcorrection, &
        fdrcorrection_twostage, multitest_results
    use statsmodels_local_fdr_grenander, only : local_fdr_correction, &
        local_fdr_correction_results
    use statsmodels_pesaran_timmermann, only : pesaran_timmermann, &
        pesaran_timmermann_test, pesaran_timmermann_results
    use statsmodels_diebold_mariano, only : diebold_mariano_test, diebold_mariano_from_losses, &
        diebold_mariano_from_diff, diebold_mariano_results
    use statsmodels_local_fdr, only : local_fdr, local_fdr_fit, local_fdr_results, &
        empirical_null_fit, empirical_null_pdf, empirical_null_results
    use statsmodels_multicomp, only : tukey_hsd_results, pairwise_tukeyhsd, &
        tukeyhsd, games_howell, studentized_range_cdf, studentized_range_sf, &
        studentized_range_ppf, dunnett_t3, pairwise_dunnett_t3, &
        studentized_maximum_modulus_cdf, studentized_maximum_modulus_sf, &
        studentized_maximum_modulus_ppf, studentized_maximum_modulus_isf
    use statsmodels_robust_compare, only : trimmed_mean_results, trimmed_matrix_results, &
        robust_test_results, robust_interval_results, robust_transform_results, &
        trimboth, trim_mean, trimmed_mean_stats, trimmed_mean_matrix, &
        trimmed_mean_test, trimmed_mean_interval, yuen_welch_test, &
        yuen_welch_interval, trimmed_paired_test, scale_transform
    use statsmodels_weightstats, only : weighted_stats_result, weighted_test_result, &
        weighted_interval_result, weighted_tost_result, weighted_cov_result, &
        weighted_quantile_result, descrstatsw, descrstatsw_matrix, weighted_quantile, &
        weighted_mean_test, weighted_mean_interval, weighted_mean_tost, &
        weighted_compare, weighted_compare_interval, weighted_compare_tost, weighted_paired_tost
    use statsmodels_weightstats, only : ztest, zconfint, ztost
    use statsmodels_oneway, only : oneway_anova_results, oneway_equivalence_results, &
        anova_generic, anova_oneway, anova_oneway_matrix, effectsize_oneway, &
        equivalence_oneway, equivalence_oneway_generic, power_equivalence_oneway, &
        test_scale_oneway, equivalence_scale_oneway, &
        confint_noncentrality, confint_effectsize_oneway, convert_effectsize_fsqu, &
        f2_to_wellek, fstat_to_wellek, wellek_to_f2, simulate_power_equivalence_oneway, &
        oneway_effectsize_ci_results, oneway_effectsize_results, oneway_power_simulation_results
    use statsmodels_rates, only : poisson_rate_interval_result, poisson_rate_test_result, &
        confint_poisson, test_poisson, confint_poisson_2indep, &
        confint_quantile_poisson, tolerance_int_poisson, &
        test_poisson_2indep, etest_poisson_2indep, tost_poisson_2indep, nonequivalence_poisson_2indep
    use statsmodels_diagnostic_gen, only : binned_chisquare_results, ordinal_choice_results, &
        ordinal_choice_matrix_results, ordinal_comparison_results, ordinal_comparison_matrix_results, &
        test_chisquare_binning, prob_larger_ordinal_choice, prob_larger_2ordinal, &
        cov_multinomial, var_multinomial
    use statsmodels_proportion, only : proportion_interval_result, proportion_test_result, &
        multinomial_interval_result, multinomial_proportions_confint, &
        proportion_chisquare_result, proportion_pairwise_result, proportions_chisquare, &
        proportions_chisquare_allpairs, proportions_chisquare_pairscontrol, &
        proportion_confint, proportion_ztest, proportions_ztest, &
        proportions_ztost, proportion_ztost, binom_test, binom_tost, &
        binomial_rejection_result, binomial_power_result, &
        binom_test_reject_interval, binom_tost_reject_interval, power_binom_tost, power_ztost_prop, &
        proportion_effectsize, samplesize_confint_proportion, test_proportions_2indep, &
        confint_proportions_2indep, tost_proportions_2indep, confint_proportions_paired
    use statsmodels_emplike, only : empirical_likelihood_result, el_moment_test, &
        el_mean_test, el_variance_test, el_correlation_test, el_regression_test, &
        el_skew_test, el_kurt_test, el_joint_skew_kurt_test, &
        empirical_likelihood_ci_result, el_mean_ci, el_variance_ci, el_skew_ci, el_kurt_ci, el_correlation_ci, &
        empirical_likelihood_anova_result, el_anova, &
        empirical_likelihood_aft_result, empirical_likelihood_aft_test_result, el_aft_fit, el_aft_test, el_aft_ci, &
        empirical_likelihood_origin_result, el_origin_fit, el_origin_test, el_origin_ci
    use statsmodels_power, only : ttest_power, ttest_ind_power, normal_power, normal_ind_power, &
        ftest_power, ftest_anova_power, gof_chisquare_power, tt_solve_power, &
        tt_ind_solve_power, zt_ind_solve_power, ftest_anova_solve_power, &
        ftest_solve_df2, gof_chisquare_solve_power, power_result
    use statsmodels_contingency_tables, only : table2x2, stratified_table, &
        mcnemar, cochrans_q, squaretable_symmetry, squaretable_homogeneity, &
        contingency_test_results, table2x2_results, stratified_table_results
    use statsmodels_copula, only : copula_model, copula_fit_results, gaussian_copula, &
        student_t_copula, clayton_copula, frank_copula, gumbel_copula, &
        copula_fit_tau, copula_fit_mle, copula_sample_tau
    use statsmodels_vecm, only : coint_johansen, select_coint_rank, vecm_fit, &
        johansen_results, coint_rank_results, vecm_results, vecm_wald_results, &
        vecm_select_order, vecm_order_results, vecm_residual_test_results, &
        vecm_lr_results, vecm_irf_bootstrap_results, vecm_lr_bootstrap_results, &
        vecm_covariance_diagnostics, vecm_condition_results, &
        vecm_restriction_diagnostics, vecm_restriction_condition_results, &
        vecm_status_ok, vecm_status_invalid, vecm_status_not_spd, &
        vecm_status_ill_conditioned, vecm_status_optimizer_failed
    use statsmodels_stattools, only : medcouple, robust_skewness, &
        robust_kurtosis, expected_robust_kurtosis, &
        omni_normtest, omni_normtest_results
    use statsmodels_runs, only : runstest_1samp, runstest_2samp, &
        median_test_ksample, sign_test, runs_test_results, median_test_results, sign_test_results
    use statsmodels_nonparametric, only: lowess, lowess_fit, lowess_results, &
        kde_univariate_fit, kde_results, jonckheere_terpstra, &
        jonckheere_terpstra_samples, jonckheere_terpstra_results, ordered_sample
    use statsmodels_kernel, only: kernel_reg_fit, kernel_reg_results, kde_multivariate_fit, kde_multivariate_results
    use statsmodels_conditional_kde, only: kde_conditional_fit, kde_conditional_results
    implicit none
    private
    public :: rlm_det_s, rlm_det_s_results, rlm_det_smm, rlm_det_smm_results
    public :: local_projections_fit, local_projections_results, &
        lp_success, lp_invalid, lp_rank_deficient, lp_numerical
    public :: bai_perron_fit, multiple_break_results, bp_success, bp_invalid, bp_infeasible, bp_numerical, bp_budget
    public :: chow_denning_test, chow_denning_results, maximum_modulus_sf
    public :: wright_variance_ratio_test, wright_vr_results, automatic_variance_ratio_test, &
        automatic_vr_results, quadratic_spectral_kernel, &
        automatic_portmanteau_test, automatic_portmanteau_results, &
        generalized_spectral_test, generalized_spectral_results, &
        multivariate_spectral_test, multivariate_spectral_results, &
        spectral_independence_test, spectral_independence_results, &
        dominguez_lobato_test, dominguez_lobato_results
    public :: lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf, variance_ratio_test, &
        detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, dfa_results, &
        lmd_success, lmd_invalid, lmd_degenerate, lmd_numerical, lmd_budget
    public :: fractional_filter, fractional_difference, fractional_integrate, &
        arfima_filter, arfima_simulate, arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, &
        arfima_spectrum, fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, fractional_periodogram_results, long_memory_results, &
        arfima_success, arfima_invalid, arfima_numerical, arfima_budget
    public :: friedman_test, iman_davenport, kendall_w, quade_test, skillings_mack
    public :: blocked_rank_results, blocked_rank_posthoc, blocked_posthoc_results
    public :: blocked_rank_success, blocked_rank_invalid, blocked_rank_degenerate, blocked_rank_budget, blocked_rank_numerical
    public :: kruskal_wallis, kruskal_wallis_results, rank_multiple_comparisons, rank_multicomp_results
    public :: dunn_test, conover_test, nemenyi_test
    public :: rank_multi_success, rank_multi_invalid, rank_multi_degenerate, rank_multi_budget
    public :: additive_model_fit, gam_backfit_fit, additive_backfit_results, additive_backfit_prediction
    public :: backfit_success, backfit_invalid, backfit_numerical, backfit_budget
    public :: smoothing_spline_fit, smoothing_spline_results, smoothing_spline_prediction
    public :: spline_success, spline_invalid, spline_numerical, spline_budget
    public :: poly_smoother_fit, kernel_smoother_fit, local_polynomial_predict, local_polynomial_cv
    public :: poly_smoother_results, kernel_smoother_results, smoother_prediction, smoother_kernel_callback
    public :: smoother_success, smoother_invalid, smoother_rank_deficient, smoother_no_support, smoother_numerical
    public :: mixed_logit_draws, mixed_logit_evaluate, mixed_logit_predict, mixed_logit_fit, mixed_logit_nparams
    public :: mixed_logit_evaluation, mixed_logit_prediction, mixed_logit_results
    public :: mixed_logit_success, mixed_logit_budget, mixed_logit_invalid, mixed_logit_numerical
    public :: latent_class_logit_fit, latent_class_logit_evaluate, latent_class_logit_predict, latent_class_logit_select
    public :: latent_logit_results, latent_logit_prediction, latent_logit_evaluation, latent_logit_selection
    public :: latent_logit_success, latent_logit_budget, latent_logit_invalid, latent_logit_numerical
    public :: nested_logit_fit, nested_logit_evaluate, nested_logit_predict
    public :: nested_logit_results, nested_logit_prediction
    public :: nested_logit_success, nested_logit_budget, nested_logit_invalid, nested_logit_numerical
    public :: homogeneous_subsets, stepdown, range_stepdown, subset_comparison_results
    public :: set_partition, set_remove_subs, subset_partition_results, compact_group_labels, compact_group_results
    public :: subset_success, subset_invalid, subset_budget
    public :: runs_distribution, total_runs_prob, runs_prob, success_runs_prob
    public :: longest_run_results, longest_run_probability, longest_run_cdf, longest_run_sf
    public :: exact_runs_test_results, runstest_exact, exact_runs_success, exact_runs_invalid, exact_runs_budget
    public :: multicontrast_pvalues, simultaneous_contrasts, multicontrast_results
    public :: max_t_success, max_t_budget, max_t_invalid
    public :: contrast_allpairs, contrast_all_one, contrast_diff_mean, contrast_labels
    public :: dummy_1d, dummy_product, dummy_nested, dummy_limits, groupmean_d
    public :: contrast_product, factorial_contrasts, dummy_transform, dummy_transform_fit, two_way_fit, two_way_results
    public :: empiricalcdf, plotting_positions, plotting_positions_w1d, meppf
    public :: quantiles, scoreatpercentile, percentileofscore, edf_normal_inverse_transformed
    public :: histdist, histdist_from_counts, histogram_distribution, optimize_binning
    public :: arma_fft_spectrum, arma_frequency_response, arma_fft_acovf, arma_fft_filter, arma_fft_simulate
    public :: arma_spectrum_results, arma_fft_covariance_results, arma_fft_filter_results
    public :: arma_fft_success, arma_fft_invalid, arma_fft_nonstationary, arma_fft_numerical, arma_fft_budget
    public :: varma_recursion_results, varma_filter, var_filter, varma_legacy_filter, var_legacy_filter
    public :: varma_simulate, varma_forecast, varma_irf, varma_forecast_cov, matrix_lag_product, matrix_lag_left_divide
    public :: varma_success, varma_invalid, varma_overflow
    public :: movmean, movmoment, movvar, movorder
    public :: gaussian_mixture_fit, gaussian_mixture_select, gaussian_mixture_results, gaussian_mixture_selection, &
        gmmix_success, gmmix_budget, gmmix_invalid, gmmix_singular
    public :: mvnormal_fit, mvt_fit, mv_elliptical_fit, mv_elliptical_fit_results, &
        mv_fit_success, mv_fit_budget, mv_fit_invalid, mv_fit_singular
    public :: mv_elliptical_distribution, mvnormal, mvt
    public :: test_regcoef, test_regcoef_c, test_regcoef_d, regcoef_results
    public :: regcoef_success, regcoef_invalid, regcoef_degenerate, regcoef_budget
    public :: test_fform, fform_statistic, fform_results, fform_estimator_callback, fform_predict_callback, &
        fform_success, fform_invalid, fform_degenerate, fform_fit_failed, fform_budget
    public :: semilinear_fit, partially_linear_fit, single_index_fit, single_index_cv, &
        semilinear_results, single_index_results, semiparametric_prediction
    public :: continuous_gof, continuous_gof_uniform, continuous_gof_results, gof_bootstrap, &
        gof_cdf_callback, gof_logtails_callback, gof_bootstrap_callback, gof_ks_one_sf, gof_asymptotic_sf, &
        gof_dplus, gof_dminus, gof_d, gof_kuiper, gof_cvm, gof_watson, gof_circular, gof_ad, gof_nstats, &
        gof_stat_names, gof_cont_success, gof_cont_invalid, gof_cont_bootstrap_failed, asquare
    public :: parametric_mixture_distribution, clipped_continuous_distribution
    public :: mixture_pmf_callback, mixture_component_builder, mixture_success, mixture_invalid, mixture_cutoff, mixture_budget
    public :: probability_grid_axis, probability_grid_results, prob_mv_grid, prob_quantize_cdf, prob_bv_rectangle
    public :: quantize_cdf_callback, quantize_bivariate_cdf_callback, quantize_rectangle_callback
    public :: quantize_success, quantize_invalid, quantize_invalid_probability, quantize_budget
    public :: test_chisquare_prob, test_poisson_dispersion_generic
    public :: count_probability_test_result, poisson_variance_test_result
    public :: test_poisson_dispersion, test_poisson_zeros
    public :: test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh
    public :: poisson_dispersion_results, poisson_zero_test_result, poisson_inflation_test_result
    public :: armax_gls_fit, armax_gls_results
    public :: feasible_gls_fit, gls_het_fit, feasible_gls_results
    public :: gee_ar1_fit, gee_ar1_pearson_correlation
    public :: extreme_value_copula, extreme_value_fit_results, ev_asym_logistic
    public :: ev_husler_reiss, ev_asym_mixed, ev_fit_mle
    public :: glm_influence, glm_influence_results
    public :: mle_influence, mle_influence_results
    public :: glm_negative_binomial_log, glm_negative_binomial, glm_negative_binomial_results, glm_nb_loglike
    public :: glm_negative_binomial_fit_regularized, glm_nb_regularized_results
    public :: glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results
    public :: glm_gamma, glm_inverse_gaussian, glm_gaussian, glm_tweedie
    public :: tweedie_loglike_obs, tweedie_loglike
    public :: estimate_tweedie_power, tweedie_power_result, glm_tweedie_fit_power, tweedie_power_fit_result
    public :: glm_power_fit_regularized, glm_power_regularized_results, glm_gaussian_fit_regularized
    public :: glm_tweedie_fit_regularized
    public :: sqrt_lasso_fit, sqrt_lasso_results
    public :: elastic_net_fit, elastic_net_results
    public :: nonlinear_ls_fit, nonlinear_ls_results, nonlinear_ls_predictor, nonlinear_ls_jacobian
    public :: truncated_generalized_poisson_fit, truncated_generalized_poisson_results, &
        truncated_generalized_poisson_loglike_score, truncated_generalized_poisson_information, &
        truncated_generalized_poisson_probabilities
    public :: teffects_fit, treatment_effects_fit, treatment_effects_results
    public :: overlap_summary, balance_table, te_overlap_results, te_balance_results
    public :: negative_binomial_p_fit, negative_binomial_p_results, negative_binomial_p_loglike_score, &
        negative_binomial_p_information, negative_binomial_p_probabilities, negative_binomial_p_score_obs
    public :: truncated_negbin_fit, truncated_negbin_results, truncated_negbin_loglike_score, &
        truncated_negbin_information, truncated_negbin_probabilities
    public :: truncated_poisson_fit, truncated_poisson_results, &
        truncated_poisson_loglike_score, truncated_poisson_information, truncated_poisson_probabilities
    public :: mnlogit_fit, multinomial_logit_fit, mnlogit_results, &
        mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities, mnlogit_fit_regularized, &
        mnlogit_marginal_effects, mnlogit_marginal_effects_results
    public :: student_t_regression_fit, student_t_regression_results, &
        student_t_regression_loglike_score, student_t_regression_information
    public :: beta_regression_fit, beta_regression_results, &
        beta_regression_loglike_score, beta_regression_information
    public :: process_mle_fit, process_mle_evaluate, process_mle_loglike, process_mle_score
    public :: process_gaussian_covariance, process_mle_results
    public :: gp_exact_fit, gp_exact_results, gp_rbf_covariance
    public :: gp_projected_fit, gp_projected_results
    public :: impute_ros, impute_ros_values, cohn_numbers
    public :: ros_imputation_results, ros_cohn_results
    public :: hannan_rissanen, hannan_rissanen_results
    public :: simulation_smoother, simulation_smoother_results
    public :: statespace_news, statespace_news_from_system, dynamic_factor_mq_news, statespace_news_results
    public :: statespace_news_from_time_varying_system, statespace_news_kalman
    public :: deterministic_terms_result, deterministic_process_model
    public :: deterministic_process, time_trend, seasonality, fourier_terms
    public :: edgeworth_normal_distribution, edgeworth_evaluation_result
    public :: expanded_normal, cumulant_from_moments
    public :: bernstein_evaluation_result, bernstein_uv_distribution, bernstein_bv_distribution
    public :: bernstein_uv_from_cdf, bernstein_uv_from_data
    public :: bernstein_bv_from_cdf, bernstein_bv_from_data, bernstein_bv_marginal
    public :: rank_compare_2indep, rank_compare_2ordinal, brunner_munzel
    public :: rank_compare_results, rank_prob_test_results, rank_tost_results
    public :: medcouple, robust_skewness, robust_kurtosis, expected_robust_kurtosis, &
        omni_normtest, omni_normtest_results
    public :: runstest_1samp, runstest_2samp, median_test_ksample, sign_test
    public :: runs_test_results, median_test_results, sign_test_results
    public :: samplesize_rank_compare_onetail, power_rank_compare_onetail
    public :: rank_samplesize_results, rank_power_results
    public :: hotelling_t2_results, mvmean_confint_results
    public :: test_mvmean, test_mvmean_2indep, test_mvmean_fromstats
    public :: test_mvmean_2indep_fromstats, confint_mvmean, confint_mvmean_fromstats
    public :: hotelling_region_contains
    public :: ols, wls, add_constant, regression_results, hypothesis_results
    public :: oaxaca_two_fold, oaxaca_three_fold, oaxaca_results
    public :: censored_kernel_fit, censored_kernel_cv, censored_kernel_bandwidth
    public :: censored_kernel_fit_auto, censored_kernel_results, censored_kernel_cv_results
    public :: censored_kernel_bandwidth_results, censored_kernel_weights
    public :: kernel_regression, kernel_regression_fit, kernel_regression_cv
    public :: kernel_regression_results, kernel_cv_results
    public :: kernel_regression_fit_auto, kernel_regression_bandwidth, kernel_regression_aic
    public :: kernel_bandwidth_results, kernel_aic_results
    public :: nonlinear_delta_method, delta_method, nonlinear_delta_results
    public :: binned_chisquare_results, ordinal_choice_results, ordinal_choice_matrix_results
    public :: ordinal_comparison_results, ordinal_comparison_matrix_results
    public :: test_chisquare_binning, prob_larger_ordinal_choice, prob_larger_2ordinal
    public :: cov_multinomial, var_multinomial
    public :: sandwich_covariance_result, two_way_cluster_covariance_result
    public :: cov_white_simple, cov_hac, cov_cluster, cov_cluster_2groups, cov_nw_panel, cov_nw_groupsum
    public :: mc2mnc, mnc2mc, mnc2cum, cum2mc, mc2cum
    public :: mvsk2mc, mvsk2mnc, mc2mvsk, mnc2mvsk
    public :: cov2corr, corr2cov, se_cov
    public :: gee_nested_fit, gee_nested_results
    public :: gee_unstructured_fit, gee_unstructured_results
    public :: gee_stationary_fit, gee_stationary_results
    public :: gee_qic, gee_qic_results
    public :: gee_compare_score_test, gee_score_test, gee_score_test_result
    public :: gee_fit_constrained, gee_constrained_results
    public :: gee_fit_regularized, gee_scad_fit, gee_regularized_results
    public :: qif_fit, qif_objective, qif_results, qif_objective_results
    public :: ordinal_gee_fit, ordinal_gee, nominal_gee_fit, nominal_gee, categorical_gee_results
    public :: ordinal_gee_global_odds_fit, nominal_gee_global_odds_fit
    public :: glsar_fit, glsar, glsar_fit_given_rho, glsar_results
    public :: glsar_yule_walker, glsar_whiten_vector, glsar_whiten_matrix
    public :: rolling_results, rolling_ols_fit, rolling_wls_fit, rolling_ols, rolling_wls
    public :: recursive_ls_results, recursive_ls_bounds_results, recursive_ls_fit, recursive_ls
    public :: tukey_hsd_results, pairwise_tukeyhsd, tukeyhsd, games_howell
    public :: studentized_range_cdf, studentized_range_sf, studentized_range_ppf
    public :: dunnett_t3, pairwise_dunnett_t3
    public :: studentized_maximum_modulus_cdf, studentized_maximum_modulus_sf, &
        studentized_maximum_modulus_ppf, studentized_maximum_modulus_isf
    public :: gaussian_kde_fit, gaussian_kde_results, kde_information_results, binned_information_results
    public :: mutualinfo_kde, mutualinfo_kde_fit, mutualinfo_kde_2sample, mutualinfo_kde_2sample_fit
    public :: mutualinfo_binned, mutualinfo_binned_fit
    public :: order_statistic_distribution, order_statistic_scalar_callback, order_statistic_logtails_callback, &
        order_statistic_logtails, order_statistic_logdensity
    public :: genpareto_pdf, genpareto_logpdf, genpareto_cdf, genpareto_sf, &
        genpareto_logcdf, genpareto_logsf, genpareto_ppf, genpareto_isf, genpareto_moment, genpareto_entropy, &
        genpareto_rvs, genpareto2_pdf, genpareto2_logpdf, genpareto2_cdf, genpareto2_sf, genpareto2_ppf, &
        genpareto2_isf, paramstopot, paramsfrompot, meanexcess, meanexcess_emp, genpareto_fit, &
        genpareto_fit_results, pot_fit, pot_results, pot_threshold_diagnostics, pot_threshold_result
    public :: kou_jump_model, kou_jump_fit, kou_jump_results
    public :: cir_model, cir_fit, cir_fit_results, heston_model, cir_subordinated_brownian, &
        nc_chisquare_pdf, nc_chisquare_logpdf, nc_chisquare_cdf, nc_chisquare_sf, &
        nc_chisquare_logcdf, nc_chisquare_logsf, nc_chisquare_random
    public :: levy_model, levy_fit, levy_fit_results, levy_vg, levy_ig, levy_nig, &
        inverse_gaussian_random, inverse_gaussian_logpdf, inverse_gaussian_cdf, schout2contank
    public :: compound_poisson_simulate, compound_poisson_cumulants, compound_poisson_cf, &
        compound_jump_callback, compound_jump_cf_callback, poisson_random, merton_jump_model, merton_jump_fit, merton_jump_results
    public :: diffusion_model, diffusion_fit_results, diffusion_fit, diffusion_arithmetic, diffusion_geometric, &
        diffusion_ou, diffusion_schwartz, brownian_bridge_moments, brownian_bridge_simulate, &
        euler_maruyama, diffusion_coefficient
    public :: shannonentropy, shannoninfo, renyientropy, tsallisentropy, condentropy, mutualinfo, corrent, covent
    public :: crossentropy, kl_divergence, information_divergence, gencrossentropy
    public :: logbasechange, natstobits, bitstonats, discretize, empirical_joint, empirical_joint_results
    public :: short_panel_gls_fit, short_panel_gls2_fit, short_panel_gls_results
    public :: panel_ar1_fit, panel_ar1_results
    public :: panel_fit, panel_regression_fit, panel_regression_results, repanel_cov
    public :: mv_rectangle_probability, mv_probability_result, mvstdnormcdf, mvstdtprob, mvnormcdf, &
        multivariate_t_rvs, mv_prob_success, mv_prob_budget, mv_prob_invalid
    public :: skewnorm_pdf, skewnorm_logpdf, skewnorm_cdf, skewnorm_sf, &
        skewnorm_logcdf, skewnorm_logsf, skewnorm_ppf, skewnorm_isf, skewnorm_stats, skewnorm_rvs, &
        acskewt_pdf, acskewt_logpdf, acskewt_cdf, acskewt_sf, acskewt_logcdf, acskewt_logsf, &
        acskewt_ppf, acskewt_isf, acskewt_stats, acskewt_rvs, skew_distribution_stats
    public :: transformed_distribution, transformed_scalar_callback, transformed_logtails_callback
    public :: binned_distribution_fit, fitbinned, fitbinnedgmm, binned_distribution_results, binned_probabilities
    public :: mps_fit, fit_mps, logmps, mps_criterion, mps_results
    public :: mps_logtails_callback, mps_logtails_jacobian_callback
    public :: density_orthopoly_fit, density_orthopoly_select, density_orthopoly_results, &
        density_orthopoly_selection, orthopoly_vander
    public :: kernel_ridge_fit, kernel_ridge_select, kernel_ridge_results, kernel_ridge_selection, kernel_ridge_callback
    public :: oneway_ls_fit, oneway_ls, oneway_ls_results, oneway_ls_pair_result
    public :: theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results
    public :: dist_quantiles_gmm_fit, dist_quantiles_gmm_results, dist_cdf_callback, dist_cdf_jacobian_callback
    public :: gmm_fit, gmm_cue_fit, gmm_cue_criterion, gmm_results, gmm_moment_callback, gmm_jacobian_callback
    public :: iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, iv_gmm_results, iv_prediction_callback
    public :: linear_ivgmm_cue_fit, ivgmm_cue_fit, ivgmm_cue_criterion
    public :: burg_ar_fit, burg_ar, burg_ar_results
    public :: durbin_levinson_ar_fit, yule_walker_ar_fit, ar_moment_results
    public :: acf, acovf, pacf_yw, pacf_burg, pacf_burg_result, pacf_burg_results, &
        pacf_ols, pacf_ols_result, pacf_ols_results, &
        levinson_durbin, levinson_durbin_result, levinson_durbin_results, &
        innovations_algo, innovations_algo_values, innovations_filter, innovations_results, &
        pccf, pccf_result, pccf_results, &
        ccovf, ccf, ccf_result, ccf_results, acorr_ljungbox, durbin_watson
    public :: breakvar_heteroskedasticity_test, breakvar_results, breakvar_matrix_results
    public :: block_jackknife, block_jackknife_scalar, block_jackknife_vector
    public :: block_jackknife_results, block_jackknife_vector_results
    public :: gls_fit, gls, gls_results
    public :: sur_fit, seemingly_unrelated_fit, sur_results
    public :: sem2sls_fit, sem2sls_results
    public :: autoreg_results, autoreg_fit, adfuller, kpss, coint, coint_results, &
        stationarity_results, autoreg_select_order, lag_order_results
    public :: zivot_andrews, range_unit_root_test, za_results, range_unitroot_results
    public :: dentonm, denton_results, denton_results_matrix
    public :: rater_counts_results, kappa_results, aggregate_raters, to_table
    public :: fleiss_kappa, randolph_kappa, cohens_kappa, krippendorff_alpha
    public :: knockoff_design_results, regression_fdr_results, knockoff_effect_results
    public :: knockoff_equi_design, regression_fdr_fit, regression_fdr_from_stats
    public :: knockoff_forward_effects, knockoff_elasticnet_effects
    public :: cancorr_fit, canonical_correlation_fit
    public :: canonical_correlation_results, canonical_correlation_test_results
    public :: canonical_correlation_tests
    public :: chisquare_effectsize
    public :: gof_test_results, lilliefors, kstest_fit
    public :: kstest_normal, kstest_exponential, normal_ad, anderson_statistic_normal
    public :: powerdiscrepancy, power_discrepancy_result, power_discrepancy_array_result
    public :: discrete_gof_binning_result, discrete_gof_test_result
    public :: gof_binning_discrete, gof_chisquare_discrete
    public :: distance_statistics, distance_covariance, distance_correlation
    public :: distance_variance, distance_covariance_test
    public :: mdd_statistics, mdd_test, mdd_results, mdd_test_results
    public :: mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    public :: mdd_statistics_fast, mddm_fit, mddm_results, mdd_screen, mdd_screen_results, mdd_eigen_failure
    public :: lagged_mddm_fit, lagged_mddm_results
    public :: mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results
    public :: partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results
    public :: vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    public :: distance_dependence_results, distance_independence_test_results
    public :: dimred_results, sir_fit, phd_fit, save_fit
    public :: regularized_sir_model, regularized_sir_results
    public :: regularized_sir_prepare, sir_fit_regularized
    public :: sliced_inverse_regression_fit_regularized
    public :: covariance_reduction_model, covariance_reduction_results
    public :: covariance_reduction_prepare, covariance_reduction_fit, core_fit
    public :: sliced_inverse_regression_fit, principal_hessian_directions_fit
    public :: sliced_average_variance_fit
    public :: regularized_inv_covariance_fit, regularized_inv_covariance
    public :: regularized_inverse_covariance_results
    public :: kernel_covariance, kernel_covariance_model, kernel_covariance_result
    public :: corr_nearest_factor, cov_nearest_factor_homog
    public :: factored_psd_matrix, factor_correlation_results
    public :: corr_clipped, corr_nearest, cov_nearest, corr_thresholded, &
        cov_ridge_regularize, correlation_dense, correlation_repair_results, &
        thresholded_correlation_results
    public :: hpfilter, bkfilter, cffilter, hamilton_filter, filter_results, filter_results_2d
    public :: recursive_filter, convolution_filter, miso_lfilter, miso_lfilter_result, miso_filter_results
    public :: fftconvolve3, fftconvolveinv
    public :: lagmat, lagmat_result, lagmat_results, lagmat2ds, add_lag, add_trend, detrend
    public :: seasonal_decompose, stl_fit, stl_decompose
    public :: seasonal_decomposition_results, seasonal_decomposition_results_2d
    public :: mstl_fit, mstl_decompose, mstl_results
    public :: stl_forecast_fit, stl_forecast_results, stl_forecast_components
    public :: mice_initialize, mice_ols, mice_pool, mice_fit
    public :: mice_data, mice_ols_results, mice_pooled_results
    public :: bayes_gauss_mi, bayes_gauss_conditional_results
    public :: bayes_gauss_initialize, bayes_gauss_fit
    public :: leybourne, leybourne_results
    public :: arima_css, arima_mle, arima_results, sarimax_mle, sarimax_results
    public :: innovations, innovations_ma_fit, innovations_estimation_results
    public :: innovations_mle, innovations_mle_results
    public :: arma_innovations_exact, innovations_likelihood_results
    public :: arma_order_select_ic, arma_order_selection_results
    public :: arma_acovf, arma_acf, arma_acovf_result, arma_acf_result, arma_theoretical_results
    public :: arma_pacf, arma_pacf_result, arma_impulse_response, arma_impulse_response_result
    public :: arma2ma, arma2ar, arma2ma_result, arma2ar_result
    public :: arma_generate_sample, arma_generate_sample_result, arma_simulation_results
    public :: arma_periodogram, arma_periodogram_result, arma_periodogram_results
    public :: lpol_fima, lpol_fiar, lpol_sdiff, lpol_fima_result, lpol_fiar_result, lpol_sdiff_result
    public :: lpol2index, lpol2index_values, index2lpol, index2lpol_result
    public :: lag_polynomial_results, lag_polynomial_sparse
    public :: deconvolve, deconvolve_result, deconvolve_values, deconvolution_results
    public :: ar2arma, ar2arma_values, ar2arma_results
    public :: grangercausalitytests, granger_tests_results, granger_lag_results
    public :: sarimax_select_order, sarimax_order_selection_results
    public :: sarimax_smooth, sarimax_smoothing_results, sarimax_diagnostics, sarimax_diagnostic_results
    public :: var_fit, var_select_order, var_results, var_order_results, granger_causality_results
    public :: svar_fit, svar_fit_from_var, svar_results
    public :: gam_bspline_smoother, gam_results, bsplines, glm_gam_fit
    public :: mediation_fit, mediation_results, mediation_effect_names
    public :: combine_effects, effectsize_smd, effectsize_2proportions
    public :: meta_effects, meta_analysis_results
    public :: multipletests, fdrcorrection, fdrcorrection_twostage, multitest_results
    public :: local_fdr_correction, local_fdr_correction_results
    public :: diebold_mariano_test, diebold_mariano_from_losses, &
        diebold_mariano_from_diff, diebold_mariano_results
    public :: local_fdr, local_fdr_fit, local_fdr_results
    public :: empirical_null_fit, empirical_null_pdf, empirical_null_results
    public :: weighted_stats_result, weighted_test_result, weighted_interval_result
    public :: weighted_tost_result, weighted_cov_result, weighted_quantile_result
    public :: trimmed_mean_results, trimmed_matrix_results
    public :: robust_test_results, robust_interval_results, robust_transform_results
    public :: trimboth, trim_mean, trimmed_mean_stats, trimmed_mean_matrix
    public :: trimmed_mean_test, trimmed_mean_interval, yuen_welch_test
    public :: yuen_welch_interval, trimmed_paired_test, scale_transform
    public :: descrstatsw, descrstatsw_matrix, weighted_quantile
    public :: ztest, zconfint, ztost
    public :: weighted_mean_test, weighted_mean_interval, weighted_mean_tost
    public :: weighted_compare, weighted_compare_interval, weighted_compare_tost, weighted_paired_tost
    public :: oneway_anova_results, oneway_equivalence_results
    public :: anova_rm, anova_rm_results
    public :: anova_lm, anova_lm_results, anova_lm_compare, anova_lm_compare_results
    public :: anova_generic, anova_oneway, anova_oneway_matrix, effectsize_oneway
    public :: equivalence_oneway, equivalence_oneway_generic, power_equivalence_oneway
    public :: test_scale_oneway, equivalence_scale_oneway
    public :: confint_noncentrality, confint_effectsize_oneway, convert_effectsize_fsqu
    public :: f2_to_wellek, fstat_to_wellek, wellek_to_f2, simulate_power_equivalence_oneway
    public :: oneway_effectsize_ci_results, oneway_effectsize_results, oneway_power_simulation_results
    public :: poisson_rate_interval_result, poisson_rate_test_result
    public :: confint_poisson, test_poisson, confint_poisson_2indep
    public :: confint_quantile_poisson, tolerance_int_poisson
    public :: test_poisson_2indep, etest_poisson_2indep, tost_poisson_2indep, nonequivalence_poisson_2indep
    public :: proportion_chisquare_result, proportion_pairwise_result, proportions_chisquare
    public :: proportions_chisquare_allpairs, proportions_chisquare_pairscontrol
    public :: proportion_interval_result, proportion_test_result
    public :: multinomial_interval_result, multinomial_proportions_confint
    public :: proportion_confint, proportion_ztest, proportions_ztest
    public :: proportions_ztost, proportion_ztost, binom_test, binom_tost
    public :: binomial_rejection_result, binomial_power_result
    public :: binom_test_reject_interval, binom_tost_reject_interval, power_binom_tost, power_ztost_prop
    public :: samplesize_confint_proportion
    public :: proportion_effectsize, test_proportions_2indep
    public :: confint_proportions_2indep, tost_proportions_2indep, confint_proportions_paired
    public :: empirical_likelihood_ci_result, el_mean_ci, el_variance_ci, el_skew_ci, el_kurt_ci, el_correlation_ci
    public :: empirical_likelihood_anova_result, el_anova
    public :: empirical_likelihood_aft_result, empirical_likelihood_aft_test_result, el_aft_fit, el_aft_test, el_aft_ci
    public :: empirical_likelihood_origin_result, el_origin_fit, el_origin_test, el_origin_ci
    public :: el_skew_test, el_kurt_test, el_joint_skew_kurt_test
    public :: empirical_likelihood_result, el_moment_test, el_mean_test, &
        el_variance_test, el_correlation_test, el_regression_test
    public :: ttest_power, ttest_ind_power, normal_power, normal_ind_power
    public :: ftest_power, ftest_anova_power, gof_chisquare_power
    public :: tt_solve_power, tt_ind_solve_power, zt_ind_solve_power
    public :: ftest_anova_solve_power, ftest_solve_df2, gof_chisquare_solve_power
    public :: power_result
    public :: two_sample_power_results, two_sample_size_results
    public :: power_proportions_2indep, samplesize_proportions_2indep_onetail
    public :: power_poisson_ratio_2indep, power_poisson_diff_2indep, power_negbin_ratio_2indep
    public :: rate_equivalence_power_results, power_equivalence_poisson_2indep, &
        power_equivalence_neginb_2indep
    public :: table2x2, stratified_table, mcnemar, cochrans_q
    public :: squaretable_symmetry, squaretable_homogeneity
    public :: contingency_test_results, table2x2_results, stratified_table_results
    public :: copula_model, copula_fit_results, gaussian_copula, student_t_copula
    public :: clayton_copula, frank_copula, gumbel_copula, copula_fit_tau, copula_fit_mle
    public :: copula_sample_tau
    public :: coint_johansen, select_coint_rank, vecm_fit
    public :: johansen_results, coint_rank_results, vecm_results, vecm_wald_results
    public :: vecm_select_order, vecm_order_results, vecm_residual_test_results
    public :: vecm_lr_results, vecm_irf_bootstrap_results, vecm_lr_bootstrap_results
    public :: vecm_covariance_diagnostics, vecm_condition_results
    public :: vecm_restriction_diagnostics, vecm_restriction_condition_results
    public :: vecm_status_ok, vecm_status_invalid, vecm_status_not_spd
    public :: vecm_status_ill_conditioned, vecm_status_optimizer_failed
    public :: binary_marginal_effects, binary_marginal_effects_results
    public :: count_mean_marginal_effects, count_mean_marginal_effects_results
    public :: glm_mean_marginal_effects, glm_mean_marginal_effects_results
    public :: glm_binomial, glm_poisson, glm_results
    public :: glm_regularized_results, glm_binomial_fit_regularized, glm_poisson_fit_regularized
    public :: glm_fit_constrained, glm_constrained_results, glm_fit_constrained_general, glm_general_constrained_results
    public :: glm_constrained_prediction_results, glm_constrained_influence_results
    public :: glm_contrast_results, glm_wald_results, glm_t_test, glm_wald_test
    public :: glm_wald_term_results, glm_wald_term_row, glm_wald_constraint, glm_wald_test_terms
    public :: glm_prediction_results, glm_prediction_from_params
    public :: glm_score_test, glm_score_test_constrained, glm_score_test_from_null, glm_score_test_result, &
        glm_score_test_general, glm_score_test_from_eta
    public :: cov_det_s, cov_det_s_results, dets_tuning
    public :: cov_det_mm, cov_det_mm_results, detmm_tuning, detmm_location_efficiency
    public :: cov_det_mcd, cov_det_mcd_results, coef_normalize_cov_truncated
    public :: detcov_success, detcov_invalid, detcov_singular, detcov_numerical
    public :: rlm_fit, rlm_results
    public :: robust_mad, robust_iqr, qn_scale, huber_proposal2, &
        huber_scale_fit, robust_scale_results
    public :: zero_inflated_generalized_poisson_fit, zigp_results, &
        zigp_loglike_score, zigp_information, zigp_probabilities
    public :: generalized_poisson_fit, generalized_poisson_results, &
        generalized_poisson_loglike_score, generalized_poisson_information, generalized_poisson_probabilities
    public :: probit_fit, negative_binomial_fit, discrete_results, &
        probit_fit_regularized, probit_loglike_score_info
    public :: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results, count_marginal_effects
    public :: hurdle_negative_binomial_p_fit
    public :: hurdle_fit_regularized, hurdle_regularized_results, hurdle_l1_diagnostics
    public :: count_joint_wald_results, count_joint_wild_results, count_joint_region_results
    public :: count_wild_bootstrap_results, count_wild_cluster_bootstrap, count_restricted_wild_results, &
        count_bootstrap_confidence_set, count_parametric_lr_results, count_mc_sequential_bounds, count_mc_alpha_spend
    public :: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results, zero_inflated_diagnostics
    public :: zero_inflated_negative_binomial_p_fit, zero_inflated_negative_binomial_p_loglike_score, &
        zero_inflated_poisson_loglike_score
    public :: compare_count_models, count_model_comparison_results
    public :: ordered_logit_fit, ordered_probit_fit, ordered_fit, ordered_results, &
        ordered_marginal_effects, ordered_marginal_effects_results
    public :: quantreg_fit, quantreg_results
    public :: quantreg_fit_regularized, quantreg_regularized_results
    public :: lowess, lowess_fit, lowess_results, kde_univariate_fit, kde_results
    public :: jonckheere_terpstra, jonckheere_terpstra_samples, &
        jonckheere_terpstra_results, ordered_sample
    public :: kernel_reg_fit, kernel_reg_results, kde_multivariate_fit, kde_multivariate_results
    public :: kde_conditional_fit, kde_conditional_results
    public :: kernel_survfunc_right, kernel_survival_from_scores, kernel_survival_results
    public :: kernel_cumincidence_right, kernel_cumincidence_from_scores, kernel_cumincidence_results
    public :: survfunc_right, survfunc_results, survdiff, survdiff_results, phreg_fit, phreg_results
    public :: surv_quantile_ci_results, surv_band_results
    public :: phreg_fit_regularized, phreg_regularized_results
    public :: phreg_diagnostics, phreg_diagnostic_results
    public :: cumincidence_right, cumincidence_results, gee_fit, gee_weighted_fit, gee_results
    public :: conditional_logit_fit, conditional_poisson_fit, conditional_results
    public :: conditional_mnlogit_fit, conditional_mnlogit_results
    public :: conditional_logit_fit_regularized, conditional_poisson_fit_regularized, &
        conditional_mnlogit_fit_regularized, conditional_enet_result
    public :: mixedlm_fit, mixedlm_results, mixedlm_random_slope_fit
    public :: manova_fit, manova_mv_test, manova_results, manova_from_fit
    public :: multivariate_ls_fit, multivariate_ls_results
    public :: factor_fit, factor_fit_corr, factor_results
    public :: rotate_factors, factor_rotation_results, target_rotation, procrustes
    public :: pca_fit, pca_results
    public :: holt_winters_fit, holt_winters_results, ets_fit, ets_results, smoothing_results
    public :: theta_fit, theta_results, theta_components
    public :: ss_exponential_smoothing_fit, ss_exponential_smoothing_results, ss_es_forecast_results
    public :: unobserved_components_fit, unobserved_components_results, uc_forecast_results
    public :: markov_regression_fit, markov_autoregression_fit, &
        markov_switching_results, markov_forecast_results
    public :: dynamic_factor_fit, dynamic_factor_results, dynamic_factor_forecast_results
    public :: varmax_fit, varmax_results, varmax_forecast_results
    public :: dynamic_factor_mq_fit, dynamic_factor_mq_results, dynamic_factor_mq_forecast_results
    public :: bayes_mixed_glm_vb_fit, binomial_bayes_mixed_glm_vb_fit, &
        poisson_bayes_mixed_glm_vb_fit, bayes_mixed_glm_vb_results, &
        bayes_mixed_glm_vb_elbo
    public :: bayes_mixed_glm_map, binomial_bayes_mixed_glm_fit, poisson_bayes_mixed_glm_fit, bayes_mixed_glm_results
    public :: vif, vif_ridge, collinear_index, multicol_success, multicol_invalid, multicol_numerical
    public :: ols_influence, outlier_test, variance_inflation_factor
    public :: ols_influence_results, outlier_test_results, vif_results
    public :: cusum_results, hansen_results
    public :: breaks_cusumolsresid, breaks_hansen, linear_reset
    public :: recursive_ols_results, recursive_olsresiduals, recursive_olsresiduals_from_data
    public :: diagnostic_results, normality_results
    public :: het_goldfeldquandt, goldfeldquandt_results, linear_lm, acorr_lm
    public :: compare_j, compare_cox, nonnested_results
    public :: compare_encompassing, encompassing_results, encompassing_direction
    public :: compare_vuong, vuong, vuong_results
    public :: het_breuschpagan, het_white, acorr_breusch_godfrey, jarque_bera, het_arch
    public :: covariance_test_results, test_cov_oneway, test_cov_spherical, &
        test_cov_diagonal, test_cov_blockdiagonal, test_cov
    public :: bds_results, bds, bds_test, bds_values
    public :: ardl_fit, uecm_fit, ardl_select_order, ardl_results, uecm_results, &
        ardl_order_selection_results, bounds_test_results
    public :: specification_test_results, linear_harvey_collier, linear_rainbow, spec_white, spec_white_fit
    public :: pesaran_timmermann, pesaran_timmermann_test, pesaran_timmermann_results
    public :: asymmetric_kernel_result, pdf_kernel_asym, cdf_kernel_asym
    public :: kernel_pdf_beta, kernel_cdf_beta
    public :: kernel_pdf_beta2, kernel_cdf_beta2
    public :: kernel_pdf_gamma, kernel_cdf_gamma
    public :: kernel_pdf_gamma2, kernel_cdf_gamma2
    public :: kernel_pdf_invgamma, kernel_cdf_invgamma
    public :: kernel_pdf_invgauss, kernel_cdf_invgauss
    public :: kernel_pdf_recipinvgauss, kernel_cdf_recipinvgauss
    public :: kernel_pdf_bs, kernel_cdf_bs
    public :: kernel_pdf_lognorm, kernel_cdf_lognorm
    public :: kernel_pdf_weibull, kernel_cdf_weibull
    public :: step_function_results, monotone_inverse_results, step_function, stepfunction
    public :: ecdf, ecdf_discrete, ecdfdiscrete, monotone_fn_inverter, monotone_inverse_grid
    public :: describe, describe_numeric, descriptive_stats_results
    public :: discretized_model_fit, discretized_model_fit_results, discretized_model_loglike
    public :: discretized_count, discretized_count_model
    public :: discretized_count_quantile_results, discretized_count_family
    public :: discretized_count_callbacks, continuous_probability_function
    public :: count_distribution_results, genpoisson_p, truncatedpoisson, &
        truncatednegbin, zipoisson, zigenpoisson, zinegbin
end module statsmodels
