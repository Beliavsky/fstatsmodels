! SPDX-License-Identifier: MIT
! v0.45 cluster-robust covariance and t-inference test for six count model specifications.
program test_count_cluster
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        hurdle_poisson_fit, hurdle_negative_binomial_fit, zero_inflated_results, hurdle_results, &
        count_marginal_effects
    use statsmodels_count_margins, only: count_cluster_covariance, count_unique_groups, count_sandwich_covariance, &
        count_cluster2_covariance, count_unique_pairs, count_wild_bootstrap_results, count_wild_cluster_bootstrap
    use scifort_student_t, only: t_ppf, t_sf
    implicit none
    integer, parameter :: dp=real64, nzi=240, nh=360, nnb=960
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
        0, 0 ]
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
    integer, parameter :: count_nbp(nnb)=[ &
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
    integer, parameter :: count_nb2(nnb)=[ &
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
    real(dp) :: xzi(nzi,3), zzi(nzi,2), xh(nh,3),zh(nh,2),xnb(nnb,3),t
    integer :: i
    do i=1,nzi
        t=real(i,dp)
        xzi(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    zzi=xzi(:,1:2)
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    zh(:,1)=1.0_dp
    zh(:,2)=xh(:,3)
    do i=1,nnb
        t=real(i,dp)
        xnb(i,:)=[1.0_dp,sin(t/49.0_dp)+t/2200.0_dp,cos(t/39.0_dp)-t/2350.0_dp]
    end do
    call small_matrix_reference()
    call verify_zi('ZIP',real(count_zip,dp),xzi,zzi,.false.)
    call verify_zi('ZINB-2',real(count_zinb,dp),xzi,zzi,.true.)
    call verify_hurdle('H-Poisson',real(count_hp,dp),xh,zh,.false.,'poisson',2,2)
    call verify_hurdle('H-NB2',real(count_hnb,dp),xh,zh,.true.,'poisson',2,2)
    call verify_hurdle('H-Poisson/NB gate',real(count_nbp,dp),xnb,xnb,.false.,'negbin',2,2)
    call verify_hurdle('H-NB2/NB gate',real(count_nb2,dp),xnb,xnb,.true.,'negbin',2,2)
    print *, 'PASS: CR0/CR1, two-way CR0/CR1 and wild-score bootstrap for six count models'
contains
    function cluster_ids2(n) result(g)
        !! A second crossing cluster dimension, not nested in the first.
        integer, intent(in) :: n    !! number of observations
        integer :: g(n)             !! nonconsecutive, signed second-dimension IDs
        integer :: i
        do i=1,n
            g(i)=-503+97*mod(11*i+1,19)
        end do
    end function cluster_ids2

    function cluster_ids(n) result(g)
        integer, intent(in) :: n  !! number of observations
        integer :: g(n)           !! deliberately nonconsecutive, unordered, signed cluster IDs
        integer :: i
        do i=1,n
            g(i)=-101+137*mod(7*i+3,23)
        end do
    end function cluster_ids

    subroutine assert_close(label,actual,expected,relative_tolerance)
        character(len=*), intent(in) :: label       !! identifies failed comparison
        real(dp), intent(in) :: actual(:,:),expected(:,:) !! arrays compared
        real(dp), intent(in) :: relative_tolerance     !! relative tolerance
        if (any(shape(actual)/=shape(expected))) error stop 'Matrix shape mismatch'
        if (.not. all(ieee_is_finite(actual))) error stop 'Nonfinite matrix'
        if (maxval(abs(actual-expected)) > relative_tolerance*max(1.0_dp,maxval(abs(expected)))) then
            print *, trim(label),' max absolute error:', maxval(abs(actual-expected))
            error stop 'Matrix check failed'
        end if
    end subroutine assert_close

    subroutine assert_vector(label,actual,expected,relative_tolerance)
        character(len=*), intent(in) :: label        !! identifies failed comparison
        real(dp), intent(in) :: actual(:),expected(:)  !! arrays compared
        real(dp), intent(in) :: relative_tolerance     !! relative tolerance
        if (size(actual)/=size(expected)) error stop 'Vector shape mismatch'
        if (.not. all(ieee_is_finite(actual))) error stop 'Nonfinite vector'
        if (maxval(abs(actual-expected)) > relative_tolerance*max(1.0_dp,maxval(abs(expected)))) then
            print *, trim(label),' max absolute error:', maxval(abs(actual-expected))
            error stop 'Vector check failed'
        end if
    end subroutine assert_vector

    subroutine small_matrix_reference()
        !! Independent NumPy reference generated by tools/reference_count_cluster.py.
        real(dp), parameter :: bread(3,3)=reshape([ &
            0.40000000000000_dp, 0.02500000000000_dp, -0.02000000000000_dp, 0.02500000000000_dp, 0.30000000000000_dp, &
            0.01000000000000_dp, -0.02000000000000_dp, 0.01000000000000_dp, 0.21000000000000_dp ],[3,3])
        real(dp), parameter :: scores(12,3)=reshape([ &
            1.00000000000000_dp, -0.70000000000000_dp, 0.30000000000000_dp, 0.80000000000000_dp, -1.20000000000000_dp, &
            0.40000000000000_dp, 0.90000000000000_dp, 0.20000000000000_dp, -0.30000000000000_dp, -0.40000000000000_dp, &
            0.50000000000000_dp, -0.50000000000000_dp, 0.20000000000000_dp, 0.60000000000000_dp, -0.10000000000000_dp, &
            0.30000000000000_dp, 0.90000000000000_dp, -0.70000000000000_dp, 0.50000000000000_dp, -0.20000000000000_dp, &
            0.70000000000000_dp, -0.20000000000000_dp, -0.10000000000000_dp, 0.20000000000000_dp, 0.40000000000000_dp, &
            1.20000000000000_dp, -0.60000000000000_dp, 0.20000000000000_dp, 0.50000000000000_dp, 0.50000000000000_dp, &
            -0.90000000000000_dp, 0.40000000000000_dp, 0.50000000000000_dp, -0.10000000000000_dp, 0.90000000000000_dp, &
            -0.30000000000000_dp ],[12,3])
        real(dp), parameter :: gold(3,3)=reshape([ &
            0.14200625000000_dp, 0.05549250000000_dp, -0.04100950000000_dp, 0.05549250000000_dp, 0.33157000000000_dp, &
            -0.01199400000000_dp, -0.04100950000000_dp, -0.01199400000000_dp, 0.47476600000000_dp ],[3,3])
        integer, parameter :: ids(12)=[19,-5,19,44,19,-5,44,-5,19,44,-5,44]
        real(dp), parameter :: two_way_cr0(3,3)=reshape([ &
            0.94368925_dp,-0.303819_dp,-0.2983035_dp, &
            -0.303819_dp,0.441217_dp,0.303938_dp, &
            -0.2983035_dp,0.303938_dp,0.509574_dp],[3,3])
        real(dp), parameter :: two_way_cr1(3,3)=reshape([ &
            2.74430783611111_dp,-0.86401877222222_dp,-0.86465897222222_dp, &
            -0.86401877222222_dp,1.26163717777778_dp,0.87361144444444_dp, &
            -0.86465897222222_dp,0.87361144444444_dp,1.30127384444444_dp],[3,3])
        integer, parameter :: ids2(12)=[-2,-2,6,6,-2,6,6,-2,-2,6,6,-2]
        real(dp), allocatable :: corrected(:,:),uncorrected(:,:),repeat(:,:)
        type(count_wild_bootstrap_results) :: w1,w2
        real(dp) :: identity(3,3)
        integer :: n_clusters, i,seed_len
        integer, allocatable :: global_before(:),global_after(:)
        if (count_unique_groups(ids)/=3) error stop 'Wrong number of unique labels'
        corrected=count_cluster_covariance(bread,scores,ids,n_groups=n_clusters)
        if (n_clusters/=3) error stop 'Wrong number of returned clusters'
        uncorrected=count_cluster_covariance(bread,scores,ids,cluster_correction=.false.)
        call assert_close('NumPy CR0 reference',uncorrected,gold,1.0e-12_dp)
        call assert_close('CR1 small-cluster factor',corrected,gold*(3.0_dp/2.0_dp)*(11.0_dp/9.0_dp),1.0e-12_dp)
        ! Uniform relabeling must leave the covariance unchanged, even with negative labels.
        repeat=count_cluster_covariance(bread,scores,[-1,100,-1,987,-1,100,987,100,-1,987,100,987])
        call assert_close('Group relabeling invariance',repeat,corrected,1.0e-12_dp)
        repeat=count_cluster2_covariance(bread,scores,ids,ids,cluster_correction=.true.)
        call assert_close('Two identical cluster dimensions equal one-way CR1',repeat,corrected,1.0e-12_dp)
        repeat=count_cluster2_covariance(bread,scores,ids,ids,cluster_correction=.false.)
        call assert_close('Two identical cluster dimensions equal one-way CR0',repeat,uncorrected,1.0e-12_dp)
        if (count_unique_pairs(ids,ids2)/=6) error stop 'Wrong number of pair intersections'
        repeat=count_cluster2_covariance(bread,scores,ids,ids2,cluster_correction=.false.)
        call assert_close('NumPy two-way CR0 reference',repeat,two_way_cr0,1.0e-12_dp)
        repeat=count_cluster2_covariance(bread,scores,ids,ids2,cluster_correction=.true.)
        call assert_close('statsmodels two-way CR1 reference',repeat,two_way_cr1,1.0e-12_dp)
        ! Arbitrary re-labeling, including negative and near-range-end integers, is invariant.
        repeat=count_cluster2_covariance(bread,scores,ids, &
            [huge(0)-1,huge(0)-1,-huge(0)+2,-huge(0)+2,huge(0)-1,-huge(0)+2, &
             -huge(0)+2,huge(0)-1,huge(0)-1,-huge(0)+2,-huge(0)+2,huge(0)-1])
        call assert_close('Pair re-labeling invariance',repeat,two_way_cr1,1.0e-12_dp)
        ! Reproducible wild-score bootstrap with independent NumPy/RNG reference.
        identity=0.0_dp
        do i=1,3
            identity(i,i)=1.0_dp
        end do
        call random_seed(size=seed_len)
        allocate(global_before(seed_len),global_after(seed_len))
        call random_seed(get=global_before)
        w1=count_wild_cluster_bootstrap([0.5_dp,-0.2_dp,0.7_dp],identity,bread,scores,ids, &
            n_reps=199,seed=20261114)
        w2=count_wild_cluster_bootstrap([0.5_dp,-0.2_dp,0.7_dp],identity,bread,scores,ids, &
            n_reps=199,seed=20261114,simultaneous=.true.)
        call random_seed(get=global_after)
        if (any(global_before/=global_after)) error stop 'Wild bootstrap changed global random_seed state' 
        if (w1%status/=0 .or. w2%status/=0) error stop 'Small wild-score reference failed'
        call assert_vector('NumPy wild-score standard errors',w1%se, &
            [0.510239943_dp,0.779665529_dp,0.93295463_dp],1.0e-6_dp)
        call assert_vector('NumPy Rademacher critical quantiles',w1%critical_value, &
            [1.3414282_dp,1.46225959_dp,1.51807029_dp],1.0e-6_dp)
        call assert_vector('NumPy Rademacher bootstrap p-values',w1%pvalues, &
            [0.435_dp,1.0_dp,0.765_dp],1.0e-12_dp)
        if (any(w2%critical_value<w1%critical_value)) error stop 'Max-T intervals shrank'
        if (any(w2%pvalues<w1%pvalues)) error stop 'Max-T p-values are too small' 
        ! Singleton clusters and CR1 reproduce HC1 exactly.
        repeat=count_cluster_covariance(bread,scores,[(i,i=1,12)])
        call assert_close('Singleton clusters = HC1',repeat,count_sandwich_covariance(bread,scores,'HC1'),1.0e-12_dp)
    end subroutine small_matrix_reference

    subroutine check_covariance(label,cr1,cr0,bread,scores,groups)
        character(len=*), intent(in) :: label     !! model name
        real(dp), intent(in) :: cr1(:,:),cr0(:,:),bread(:,:),scores(:,:) !! fitted covariance, bread, scores
        integer, intent(in) :: groups(:)          !! cluster identity for every row
        real(dp), allocatable :: score_g(:,:), ref(:,:)
        integer :: g,n,m,i,group_index
        n=size(scores,1)
        m=size(scores,2)
        g=count_unique_groups(groups)
        if (g/=23) error stop 'Incorrect number of distinct clusters'
        allocate(score_g(g,m))
        score_g=0.0_dp
        do i=1,n
            group_index=mod(7*i+3,23)+1
            score_g(group_index,:)=score_g(group_index,:)+scores(i,:)
        end do
        ! Matrix products are explicit and independent of the library grouping routine.
        ref=matmul(bread,matmul(transpose(score_g),matmul(score_g,bread)))
        call assert_close(label//' clustered CR0 reconstruction',cr0,ref,2.0e-9_dp)
        ref=ref*(real(g,dp)/real(g-1,dp))*real(n-1,dp)/real(n-m,dp)
        call assert_close(label//' clustered CR1 reconstruction',cr1,ref,2.0e-9_dp)
        call assert_close(label//' symmetric CR1 matrix',cr1,transpose(cr1),1.0e-12_dp)
        if (maxval(abs(cr1))<=0.0_dp) error stop 'Zero clustered covariance'
    end subroutine check_covariance

    subroutine check_twoway(label,cov,bread,scores,ids1,ids2,corrected)
        !! Independent reconstruction: group 1, group 2 and pair-score cross-products.
        !! This does not use the library pair-ID encoder or clustered covariance routine.
        character(len=*), intent(in) :: label       !! identifies model
        real(dp), intent(in) :: cov(:,:),bread(:,:),scores(:,:) !! fitted matrices and scores
        integer, intent(in) :: ids1(:),ids2(:)       !! crossed labels
        logical, intent(in) :: corrected             !! CR1 if true
        real(dp), allocatable :: sg1(:,:),sg2(:,:),sg12(:,:,:),meat(:,:),ref(:,:)
        real(dp) :: factor1,factor2,factor12
        integer :: n,p,g1,g2,g12,i,a,b
        n=size(scores,1)
        p=size(scores,2)
        g1=23
        g2=19
        g12=count_unique_pairs(ids1,ids2)
        allocate(sg1(g1,p),sg2(g2,p),sg12(g1,g2,p),meat(p,p))
        sg1=0.0_dp
        sg2=0.0_dp
        sg12=0.0_dp
        do i=1,n
            a=mod(7*i+3,23)+1
            b=mod(11*i+1,19)+1
            sg1(a,:)=sg1(a,:)+scores(i,:)
            sg2(b,:)=sg2(b,:)+scores(i,:)
            sg12(a,b,:)=sg12(a,b,:)+scores(i,:)
        end do
        factor1=1.0_dp
        factor2=1.0_dp
        factor12=1.0_dp
        if (corrected) then
            factor1=real(g1,dp)/real(g1-1,dp)*real(n-1,dp)/real(n-p,dp)
            factor2=real(g2,dp)/real(g2-1,dp)*real(n-1,dp)/real(n-p,dp)
            factor12=real(g12,dp)/real(g12-1,dp)*real(n-1,dp)/real(n-p,dp)
        end if
        meat=factor1*matmul(transpose(sg1),sg1)+factor2*matmul(transpose(sg2),sg2)
        do a=1,g1
            do b=1,g2
                do i=1,p
                    meat(i,:)=meat(i,:)-factor12*sg12(a,b,i)*sg12(a,b,:)
                end do
            end do
        end do
        ref=matmul(bread,matmul(meat,bread))
        call assert_close(label//' two-way independent meat',cov,ref,2.0e-8_dp)
    end subroutine check_twoway

    subroutine check_margins(label,fit_effects,uncorrected_effects,g,n,m)
        character(len=*), intent(in) :: label             !! regression family
        type(count_marginal_effects), intent(in) :: fit_effects,uncorrected_effects !! CR1 and CR0 inferred effects
        integer, intent(in) :: g,n,m                     !! clusters, observations and parameter count
        real(dp) :: tcrit,scale
        tcrit=t_ppf(0.975_dp,real(g-1,dp))
        scale=sqrt((real(g,dp)/real(g-1,dp))*real(n-1,dp)/real(n-m,dp))
        if (fit_effects%df_inference/=g-1) error stop 'AME did not use finite cluster df'
        call assert_vector(label//' joint AME invariant',fit_effects%ame_joint,uncorrected_effects%ame_joint,1.0e-11_dp)
        call assert_vector(label//' corrected joint AME standard errors',fit_effects%ame_se_joint, &
            uncorrected_effects%ame_se_joint*scale,1.0e-7_dp)
        call assert_vector(label//' count partial AME standard errors',fit_effects%ame_se_count, &
            uncorrected_effects%ame_se_count*scale,1.0e-7_dp)
        call assert_vector(label//' zero partial AME standard errors',fit_effects%ame_se_gate, &
            uncorrected_effects%ame_se_gate*scale,1.0e-7_dp)
        call assert_vector(label//' t-critical joint AME interval',fit_effects%ame_ci_upper_joint, &
            fit_effects%ame_joint+tcrit*fit_effects%ame_se_joint,1.0e-8_dp)
        call assert_vector(label//' t-critical partial AME interval',fit_effects%ame_ci_upper_count, &
            fit_effects%ame_count+tcrit*fit_effects%ame_se_count,1.0e-8_dp)
        call assert_close(label//' t-critical joint pointwise interval',fit_effects%ci_upper_joint, &
            fit_effects%dmean_dx_joint+tcrit*fit_effects%se_dmean_dx_joint,1.0e-8_dp)
        call assert_close(label//' t-critical gate pointwise interval',fit_effects%ci_lower_gate, &
            fit_effects%dmean_dx_gate-tcrit*fit_effects%se_dmean_dx_gate,1.0e-8_dp)
    end subroutine check_margins

    subroutine verify_zi(label,y,x,z,nb)
        character(len=*), intent(in) :: label            !! model family
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)  !! counts and designs
        logical, intent(in) :: nb                        !! true for ZINB2
        type(zero_inflated_results) :: corrected,uncorrected,bad,two_way,two_way0
        type(count_marginal_effects) :: e1,e0,e2
        integer, allocatable :: groups(:),groups2(:)
        type(count_wild_bootstrap_results) :: boot,boot_repeat,boot_joint
        integer :: n,g,m
        n=size(y)
        groups=cluster_ids(n)
        groups2=cluster_ids2(n)
        if (nb) then
            corrected=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='cluster',groups=groups)
            uncorrected=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='cluster', &
                groups=groups,cluster_correction=.false.)
        else
            corrected=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster',groups=groups)
            uncorrected=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster', &
                groups=groups,cluster_correction=.false.)
        end if
        if (corrected%status/=0 .or. uncorrected%status/=0) then
            print *,trim(label),trim(corrected%message),trim(uncorrected%message)
            error stop 'Clustered zero-inflated fit failed'
        end if
        g=corrected%n_groups
        m=size(corrected%params)
        if (g/=23 .or. corrected%df_inference/=22) error stop 'Incorrect cluster count/df'
        if (corrected%cov_type/='cluster' .or. .not. corrected%cluster_correction) &
            error stop 'Incorrect cluster covariance metadata'
        if (uncorrected%cluster_correction) error stop 'CR0 flag lost'
        call assert_vector(label//' unchanged coefficient estimates',corrected%params,uncorrected%params,1.0e-9_dp)
        call check_covariance(label,corrected%cov_params,uncorrected%cov_params, &
            corrected%cov_params_nonrobust,corrected%score_obs,groups)
        ! Independent Python statsmodels 0.14.6 individual scores, complete numerical Hessian,
        ! and NumPy/SciPy cluster aggregation (see tools/reference_count_cluster.py).
        if (nb) then
            call assert_vector(label//' Python CR1 bse',corrected%bse, &
                [0.610349230821_dp,0.480638104559_dp,0.204219455871_dp, &
                 0.198924762524_dp,0.134287634752_dp,0.224535713544_dp],1.5e-3_dp)
        else
            call assert_vector(label//' Python CR1 bse',corrected%bse, &
                [0.455796088313_dp,0.435923061678_dp,0.127632231791_dp, &
                 0.119269745532_dp,0.113424976025_dp],1.5e-3_dp)
        end if
        call assert_vector(label//' cluster coefficient p values',corrected%pvalues, &
            2.0_dp*t_sf(abs(corrected%zvalues),real(g-1,dp)),1.0e-10_dp)
        e1=corrected%joint_marginal_effects(x(1:8,:),new_exog_infl=z(1:8,:), &
            count_columns=[2],gate_columns=[2])
        e0=uncorrected%joint_marginal_effects(x(1:8,:),new_exog_infl=z(1:8,:), &
            count_columns=[2],gate_columns=[2])
        call check_margins(label,e1,e0,g,n,m)
        ! One-way Rademacher score multiplier: reproducible local seed, no refitting.
        boot=corrected%wild_bootstrap(n_reps=199,seed=20261114)
        boot_repeat=corrected%wild_bootstrap(n_reps=199,seed=20261114)
        if (boot%status/=0 .or. boot_repeat%status/=0) then
            print *,trim(label),trim(boot%message)
            error stop 'Wild-score bootstrap failed'
        end if
        call assert_vector(label//' multiplier SE',boot%se,corrected%bse,1.0e-8_dp)
        call assert_vector(label//' repeatable criticals',boot%critical_value,boot_repeat%critical_value,0.0_dp)
        boot_joint=e1%wild_bootstrap_joint(corrected%cov_params_nonrobust,corrected%score_obs,groups, &
            n_reps=199,seed=777)
        if (boot_joint%status/=0) error stop 'Joint AME wild-score bootstrap failed'
        call assert_vector(label//' multiplier AME SE',boot_joint%se,e1%ame_se_joint,1.0e-8_dp)
        if (any(boot_joint%ci_lower>e1%ame_joint) .or. any(boot_joint%ci_upper<e1%ame_joint)) &
            error stop 'Joint wild-score interval misses its point estimate'

        if (nb) then
            two_way=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=groups2)
            two_way0=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=groups2,cluster_correction=.false.)
        else
            two_way=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=groups2)
            two_way0=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=groups2,cluster_correction=.false.)
        end if
        if (two_way%status/=0 .or. two_way0%status/=0) then
            print *,trim(label),trim(two_way%message),trim(two_way0%message)
            error stop 'Two-way zero-inflated fit failed'
        end if
        if (two_way%n_groups/=23 .or. two_way%n_groups2/=19 .or. two_way%df_inference/=18 .or. &
            two_way%n_intersections/=count_unique_pairs(groups,groups2)) &
            error stop 'Two-way metadata mismatch'
        call assert_vector(label//' two-way unchanged MLE',two_way%params,corrected%params,1.0e-10_dp)
        call check_twoway(label,two_way%cov_params,two_way%cov_params_nonrobust, &
            two_way%score_obs,groups,groups2,.true.)
        call check_twoway(label,two_way0%cov_params,two_way0%cov_params_nonrobust, &
            two_way0%score_obs,groups,groups2,.false.)
        call assert_vector(label//' two-way t inference',two_way%pvalues, &
            2.0_dp*t_sf(abs(two_way%zvalues),18.0_dp),1.0e-10_dp)
        e2=two_way%joint_marginal_effects(x(1:8,:),new_exog_infl=z(1:8,:), &
            count_columns=[2],gate_columns=[2])
        if (e2%df_inference/=18) error stop 'Two-way marginal df mismatch'
        call assert_vector(label//' two-way AME unchanged',e2%ame_joint,e1%ame_joint,1.0e-8_dp)
        call assert_vector(label//' two-way AME interval',e2%ame_ci_upper_joint, &
            e2%ame_joint+t_ppf(0.975_dp,18.0_dp)*e2%ame_se_joint,1.0e-8_dp)
        if (.not. nb) then
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster2',groups=groups)
            if (bad%status==0 .or. index(bad%message,'groups2')==0) &
                error stop 'Two-way accepted missing second labels'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=[1,2])
            if (bad%status==0 .or. index(bad%message,'length')==0) &
                error stop 'Two-way accepted short second labels'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster2', &
                groups=groups,groups2=spread(1,1,n))
            if (bad%status==0 .or. index(bad%message,'at least two')==0) &
                error stop 'Two-way accepted a single second cluster'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster', &
                groups=groups,groups2=groups2)
            if (bad%status==0) error stop 'One-way fit accepted a second clustering dimension'
            boot=two_way%wild_bootstrap(n_reps=199)
            if (boot%status==0) error stop 'Two-way wild-score bootstrap incorrectly allowed'
        end if
        if (.not. nb) then
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster')
            if (bad%status==0 .or. index(bad%message,'groups')==0) error stop 'missing groups not rejected'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster',groups=[0,0])
            if (bad%status==0 .or. index(bad%message,'length')==0) error stop 'wrong length groups not rejected'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='cluster',groups=spread(1,1,n))
            if (bad%status==0 .or. index(bad%message,'at least two')==0) &
                error stop 'single cluster not rejected'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='HC1',groups=groups)
            if (bad%status==0 .or. index(bad%message,'require')==0) error stop 'extraneous group labels not rejected'
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cluster_correction=.false.)
            if (bad%status==0 .or. index(bad%message,'require')==0) error stop 'extraneous correction not rejected'
        end if
        print *, 'PASS ',trim(label),' clustered inference'
    end subroutine verify_zi

    subroutine verify_hurdle(label,y,x,z,nb,gate_dist,count_col,gate_col)
        character(len=*), intent(in) :: label,gate_dist    !! model family, gate distribution
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)     !! count and hurdle regressors
        logical, intent(in) :: nb                        !! NB2 positive count process
        integer, intent(in) :: count_col,gate_col      !! shared predictor maps
        type(hurdle_results) :: corrected,uncorrected,bad,two_way,two_way0
        type(count_marginal_effects) :: e1,e0,e2
        integer, allocatable :: groups(:),groups2(:)
        type(count_wild_bootstrap_results) :: boot,boot_repeat,boot_joint
        integer :: n,g,m
        n=size(y)
        groups=cluster_ids(n)
        groups2=cluster_ids2(n)
        if (nb) then
            corrected=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster',groups=groups)
            uncorrected=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster',groups=groups,cluster_correction=.false.)
        else
            corrected=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster',groups=groups)
            uncorrected=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster',groups=groups,cluster_correction=.false.)
        end if
        if (corrected%status/=0 .or. uncorrected%status/=0) then
            print *,trim(label),trim(corrected%message),trim(uncorrected%message)
            error stop 'Clustered hurdle fit failed'
        end if
        g=corrected%n_groups
        m=size(corrected%params)
        call assert_vector(label//' unchanged coefficient estimates',corrected%params,uncorrected%params,1.0e-9_dp)
        call check_covariance(label,corrected%cov_params,uncorrected%cov_params, &
            corrected%cov_params_nonrobust,corrected%score_obs,groups)
        call assert_vector(label//' hurdle coefficient p values',corrected%pvalues, &
            2.0_dp*t_sf(abs(corrected%zvalues),real(g-1,dp)),1.0e-10_dp)
        e1=corrected%joint_marginal_effects(x(1:8,:),new_exog_zero=z(1:8,:), &
            count_columns=[count_col],gate_columns=[gate_col])
        e0=uncorrected%joint_marginal_effects(x(1:8,:),new_exog_zero=z(1:8,:), &
            count_columns=[count_col],gate_columns=[gate_col])
        call check_margins(label,e1,e0,g,n,m)
        ! One-way Rademacher score multiplier: reproducible local seed, no refitting.
        boot=corrected%wild_bootstrap(n_reps=199,seed=20261114)
        boot_repeat=corrected%wild_bootstrap(n_reps=199,seed=20261114)
        if (boot%status/=0 .or. boot_repeat%status/=0) then
            print *,trim(label),trim(boot%message)
            error stop 'Wild-score bootstrap failed'
        end if
        call assert_vector(label//' multiplier SE',boot%se,corrected%bse,1.0e-8_dp)
        call assert_vector(label//' repeatable criticals',boot%critical_value,boot_repeat%critical_value,0.0_dp)
        boot_joint=e1%wild_bootstrap_joint(corrected%cov_params_nonrobust,corrected%score_obs,groups, &
            n_reps=199,seed=777)
        if (boot_joint%status/=0) error stop 'Joint AME wild-score bootstrap failed'
        call assert_vector(label//' multiplier AME SE',boot_joint%se,e1%ame_se_joint,1.0e-8_dp)
        if (any(boot_joint%ci_lower>e1%ame_joint) .or. any(boot_joint%ci_upper<e1%ame_joint)) &
            error stop 'Joint wild-score interval misses its point estimate'

        if (.not. nb .and. gate_dist=='poisson') then
            bad=hurdle_poisson_fit(y,x,exog_zero=z,cov_type='cluster')
            if (bad%status==0 .or. index(bad%message,'groups')==0) error stop 'Hurdle accepted missing group IDs'
        end if
        if (nb) then
            two_way=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster2',groups=groups,groups2=groups2)
            two_way0=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster2',groups=groups,groups2=groups2,cluster_correction=.false.)
        else
            two_way=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster2',groups=groups,groups2=groups2)
            two_way0=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=gate_dist, &
                cov_type='cluster2',groups=groups,groups2=groups2,cluster_correction=.false.)
        end if
        if (two_way%status/=0 .or. two_way0%status/=0) then
            print *,trim(label),trim(two_way%message),trim(two_way0%message)
            error stop 'Two-way hurdle fit failed'
        end if
        if (two_way%n_groups/=23 .or. two_way%n_groups2/=19 .or. two_way%df_inference/=18) &
            error stop 'Hurdle two-way metadata mismatch'
        call assert_vector(label//' hurdle unchanged MLE',two_way%params,corrected%params,1.0e-10_dp)
        call check_twoway(label,two_way%cov_params,two_way%cov_params_nonrobust, &
            two_way%score_obs,groups,groups2,.true.)
        call check_twoway(label,two_way0%cov_params,two_way0%cov_params_nonrobust, &
            two_way0%score_obs,groups,groups2,.false.)
        e2=two_way%joint_marginal_effects(x(1:8,:),new_exog_zero=z(1:8,:), &
            count_columns=[count_col],gate_columns=[gate_col])
        if (e2%df_inference/=18) error stop 'Two-way hurdle marginal df mismatch'
        call assert_vector(label//' hurdle two-way AME unchanged',e2%ame_joint,e1%ame_joint,1.0e-8_dp)
        call assert_vector(label//' hurdle two-way AME interval',e2%ame_ci_upper_joint, &
            e2%ame_joint+t_ppf(0.975_dp,18.0_dp)*e2%ame_se_joint,1.0e-8_dp)
        print *, 'PASS ',trim(label),' clustered inference'
    end subroutine verify_hurdle
end program test_count_cluster
