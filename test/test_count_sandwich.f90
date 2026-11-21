! SPDX-License-Identifier: MIT
! Independent covariance, per-row score, and marginal-effect tests for v0.44.0.
program test_count_sandwich
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        hurdle_poisson_fit, hurdle_negative_binomial_fit, zero_inflated_results, hurdle_results, &
        count_marginal_effects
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
        xzi(i,1)=1.0_dp
        xzi(i,2)=sin(t/17.0_dp)+t/270.0_dp
        xzi(i,3)=cos(t/13.0_dp)+t/360.0_dp
    end do
    zzi=xzi(:,1:2)
    do i=1,nh
        t=real(i,dp)
        xh(i,1)=1.0_dp
        xh(i,2)=sin(t/23.0_dp)+t/750.0_dp
        xh(i,3)=cos(t/19.0_dp)-t/800.0_dp
    end do
    zh(:,1)=1.0_dp
    zh(:,2)=xh(:,3)
    do i=1,nnb
        t=real(i,dp)
        xnb(i,1)=1.0_dp
        xnb(i,2)=sin(t/49.0_dp)+t/2200.0_dp
        xnb(i,3)=cos(t/39.0_dp)-t/2350.0_dp
    end do
    call check_zi('ZIP',real(count_zip,dp),xzi,zzi,.false.)
    call check_zi('ZINB-2',real(count_zinb,dp),xzi,zzi,.true.)
    call check_hurdle('H-Poisson',real(count_hp,dp),xh,zh,.false.,'poisson',.true.,3,2)
    call check_hurdle('H-NB2',real(count_hnb,dp),xh,zh,.true.,'poisson',.true.,3,2)
    call check_hurdle('H-Poisson/NB gate',real(count_nbp,dp),xnb,xnb,.false.,'negbin',.false.,2,2)
    call check_hurdle('H-NB2/NB gate',real(count_nb2,dp),xnb,xnb,.true.,'negbin',.false.,2,2)
    print *, 'PASS: robust sandwich and marginal inference for six count-model configurations'
contains
    subroutine matrix_close(label,a,b,tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:,:),b(:,:),tol
        if (any(shape(a)/=shape(b))) error stop 'Test matrix shape mismatch'
        if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) error stop 'Nonfinite test result'
        if (maxval(abs(a-b))>tol*max(1.0_dp,maxval(abs(b)))) then
            print *, trim(label), ' maximum difference ',maxval(abs(a-b))
            error stop 'Matrix verification failure'
        end if
    end subroutine matrix_close

    subroutine vector_close(label,a,b,tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:),b(:),tol
        if (size(a)/=size(b)) error stop 'Test vector shape mismatch'
        if (.not. all(ieee_is_finite(a)) .or. .not. all(ieee_is_finite(b))) error stop 'Nonfinite test result'
        if (maxval(abs(a-b))>tol*max(1.0_dp,maxval(abs(b)))) then
            print *, trim(label), ' maximum difference ',maxval(abs(a-b))
            error stop 'Vector verification failure'
        end if
    end subroutine vector_close

    subroutine check_sandwich(label,nonrobust,robust,scores,variant)
        character(len=*), intent(in) :: label,variant
        real(dp), intent(in) :: nonrobust(:,:),robust(:,:),scores(:,:)
        real(dp), allocatable :: ref(:,:),v(:)
        integer :: n,m,i
        n=size(scores,1)
        m=size(scores,2)
        if (size(nonrobust,1)/=m .or. size(nonrobust,2)/=m) error stop 'Test score shape mismatch'
        allocate(ref(m,m))
        ref=0.0_dp
        do i=1,n
            v=matmul(nonrobust,scores(i,:))
            ref=ref+spread(v,2,m)*spread(v,1,m)
        end do
        if (variant=='HC1') ref=ref*real(n,dp)/real(n-m,dp)
        call matrix_close(label//' independently reconstructed sandwich',robust,ref,1.0e-8_dp)
        call matrix_close(label//' symmetric covariance',robust,transpose(robust),1.0e-11_dp)
        if (maxval(abs(sum(scores,dim=1)))>0.002_dp) error stop 'Fitted score does not sum to approximately zero'
    end subroutine check_sandwich

    subroutine finite_diff_zi(label,fit,y,x,z)
        character(len=*), intent(in) :: label
        type(zero_inflated_results), intent(in) :: fit
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)
        type(zero_inflated_results) :: plus,minus
        real(dp), allocatable :: pp(:),pm(:)
        real(dp) :: step
        integer :: j,m,n
        m=size(fit%params)
        n=min(24,size(y))
        do j=1,m
            step=1.0e-6_dp*max(1.0_dp,abs(fit%params(j)))
            if (fit%model=='zinb2' .and. j==m) step=min(step,fit%alpha*1.0e-4_dp)
            plus=fit
            minus=fit
            plus%params(j)=fit%params(j)+step
            minus%params(j)=fit%params(j)-step
            if (fit%model=='zinb2' .and. j==m) then
                plus%alpha=plus%params(j)
                minus%alpha=minus%params(j)
            end if
            pp=plus%logpmf(int(y(1:n)),x(1:n,:),new_exog_infl=z(1:n,:))
            pm=minus%logpmf(int(y(1:n)),x(1:n,:),new_exog_infl=z(1:n,:))
            call vector_close(label//' numerical observation scores',(pp-pm)/(2.0_dp*step), &
                fit%score_obs(1:n,j),2.5e-5_dp)
        end do
    end subroutine finite_diff_zi

    subroutine finite_diff_hurdle(label,fit,y,x,z)
        character(len=*), intent(in) :: label
        type(hurdle_results), intent(in) :: fit
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)
        type(hurdle_results) :: plus,minus
        real(dp), allocatable :: pp(:),pm(:)
        real(dp) :: step
        integer :: j,m,n
        m=size(fit%params)
        n=min(28,size(y))
        do j=1,m
            step=1.0e-6_dp*max(1.0_dp,abs(fit%params(j)))
            if (fit%zero_dist=='negbin' .and. j==fit%n_zero+1) step=min(step,fit%alpha_zero*1.0e-4_dp)
            if (fit%model=='hnb2' .and. j==m) step=min(step,fit%alpha*1.0e-4_dp)
            plus=fit
            minus=fit
            plus%params(j)=fit%params(j)+step
            minus%params(j)=fit%params(j)-step
            if (fit%zero_dist=='negbin' .and. j==fit%n_zero+1) then
                plus%alpha_zero=plus%params(j)
                minus%alpha_zero=minus%params(j)
            end if
            if (fit%model=='hnb2' .and. j==m) then
                plus%alpha=plus%params(j)
                minus%alpha=minus%params(j)
            end if
            pp=plus%logpmf(int(y(1:n)),x(1:n,:),new_exog_zero=z(1:n,:))
            pm=minus%logpmf(int(y(1:n)),x(1:n,:),new_exog_zero=z(1:n,:))
            call vector_close(label//' numerical observation scores',(pp-pm)/(2.0_dp*step), &
                fit%score_obs(1:n,j),3.0e-5_dp)
        end do
    end subroutine finite_diff_hurdle

    subroutine check_zi(label,y,x,z,is_nb)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)
        logical, intent(in) :: is_nb
        type(zero_inflated_results) :: fit,hc1,old,bad
        type(count_marginal_effects) :: partial,partial1,joint,joint1,base
        real(dp) :: scale
        integer :: n,m
        if (is_nb) then
            fit=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='HC0')
            hc1=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='HC1')
            old=zero_inflated_negative_binomial_fit(y,x,exog_infl=z)
            bad=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,cov_type='unsupported')
        else
            fit=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='HC0')
            hc1=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='HC1')
            old=zero_inflated_poisson_fit(y,x,exog_infl=z)
            bad=zero_inflated_poisson_fit(y,x,exog_infl=z,cov_type='unsupported')
        end if
        if (fit%status/=0 .or. hc1%status/=0 .or. old%status/=0) then
            print *, label,' statuses ',fit%status,hc1%status,old%status
            error stop 'zero-inflated robust fitting failure'
        end if
        if (bad%status==0 .or. index(bad%message,'cov_type')==0) error stop 'invalid cov_type not rejected'
        if (fit%cov_type/='HC0' .or. hc1%cov_type/='HC1' .or. old%cov_type/='nonrobust') &
            error stop 'incorrect covariance choice'
        if (allocated(old%score_obs)) error stop 'nonrobust fit allocated scores unnecessarily'
        call vector_close(label//' params unchanged',fit%params,old%params,1.0e-9_dp)
        call matrix_close(label//' preserved bread',fit%cov_params_nonrobust,old%cov_params,1.0e-9_dp)
        call check_sandwich(label,fit%cov_params_nonrobust,fit%cov_params,fit%score_obs,'HC0')
        n=fit%nobs
        m=size(fit%params)
        scale=sqrt(real(n,dp)/real(n-m,dp))
        call matrix_close(label//' HC1 scale',hc1%cov_params,fit%cov_params*scale**2,2.0e-9_dp)
        call vector_close(label//' HC1 bse',hc1%bse,fit%bse*scale,2.0e-9_dp)
        call finite_diff_zi(label,fit,y,x,z)
        ! Independent Python statsmodels score_obs with numerical observed Hessian.
        ! ZIP uses a corrected full Hessian (statsmodels 0.14.6 omits cross-block terms).
        if (is_nb) then
            call vector_close(label//' Python HC0 bse',fit%bse, &
                [0.4977324611_dp,0.4012364049_dp,0.1866762360_dp, &
                 0.1770898018_dp,0.1319691034_dp,0.1814140623_dp],5.0e-4_dp)
        else
            call vector_close(label//' Python HC0 bse',fit%bse, &
                [0.5887584923_dp,0.5017199936_dp,0.1396136779_dp, &
                 0.1265141823_dp,0.1149406209_dp],5.0e-4_dp)
        end if
        partial=fit%marginal_effects(x(1:5,:),new_exog_infl=z(1:5,:))
        partial1=hc1%marginal_effects(x(1:5,:),new_exog_infl=z(1:5,:))
        joint=fit%joint_marginal_effects(x(1:5,:),new_exog_infl=z(1:5,:), &
            count_columns=[2],gate_columns=[2])
        joint1=hc1%joint_marginal_effects(x(1:5,:),new_exog_infl=z(1:5,:), &
            count_columns=[2],gate_columns=[2])
        base=old%joint_marginal_effects(x(1:5,:),new_exog_infl=z(1:5,:), &
            count_columns=[2],gate_columns=[2])
        call vector_close(label//' AME point stable',joint%ame_joint,base%ame_joint,1.0e-9_dp)
        ! Independent Python numerical delta-method AME reference for the first five rows.
        if (is_nb) then
            call vector_close(label//' Python shared AME',joint%ame_joint,[0.42643027569_dp],5.0e-4_dp)
            call vector_close(label//' Python robust joint AME SE',joint%ame_se_joint,[0.09517107643_dp],5.0e-4_dp)
        else
            call vector_close(label//' Python shared AME',joint%ame_joint,[0.28967943746_dp],5.0e-4_dp)
            call vector_close(label//' Python robust joint AME SE',joint%ame_se_joint,[0.08279711342_dp],5.0e-4_dp)
        end if
        call vector_close(label//' robust joint HC1',joint1%ame_se_joint,joint%ame_se_joint*scale,3.0e-8_dp)
        call vector_close(label//' robust partial HC1',partial1%ame_se_count,partial%ame_se_count*scale,3.0e-8_dp)
        call vector_close(label//' robust gate HC1',partial1%ame_se_gate,partial%ame_se_gate*scale,3.0e-8_dp)
        call matrix_close(label//' robust joint pointwise HC1',joint1%se_dmean_dx_joint, &
            joint%se_dmean_dx_joint*scale,3.0e-8_dp)
        if (maxval(abs(joint%ame_se_joint-base%ame_se_joint))<1.0e-6_dp) &
            error stop 'Robust joint marginal SE must differ from default in test data'
        print *, 'PASS ',label, ' HC0/HC1 and robust marginal effects'
    end subroutine check_zi

    subroutine check_hurdle(label,y,x,z,is_nb,zero_dist,do_hc1,count_col,gate_col)
        character(len=*), intent(in) :: label,zero_dist
        real(dp), intent(in) :: y(:),x(:,:),z(:,:)
        logical, intent(in) :: is_nb,do_hc1
        integer, intent(in) :: count_col,gate_col
        type(hurdle_results) :: fit,hc1,old,bad
        type(count_marginal_effects) :: partial,partial1,joint,joint1,base
        real(dp) :: scale
        integer :: n,m
        if (is_nb) then
            fit=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='HC0')
            if (do_hc1) hc1=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='HC1')
            old=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=zero_dist)
            bad=hurdle_negative_binomial_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='unsupported')
        else
            fit=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='HC0')
            if (do_hc1) hc1=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='HC1')
            old=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=zero_dist)
            bad=hurdle_poisson_fit(y,x,exog_zero=z,zero_dist=zero_dist,cov_type='unsupported')
        end if
        if (fit%status/=0 .or. old%status/=0) then
            print *, label,' statuses ',fit%status,old%status,trim(fit%message)
            error stop 'hurdle robust fitting failure'
        end if
        if (bad%status==0 .or. index(bad%message,'cov_type')==0) error stop 'invalid cov_type not rejected'
        if (allocated(old%score_obs)) error stop 'nonrobust fit allocated scores unnecessarily'
        call vector_close(label//' params unchanged',fit%params,old%params,1.0e-9_dp)
        call matrix_close(label//' preserved bread',fit%cov_params_nonrobust,old%cov_params,1.0e-9_dp)
        call check_sandwich(label,fit%cov_params_nonrobust,fit%cov_params,fit%score_obs,'HC0')
        call finite_diff_hurdle(label,fit,y,x,z)
        partial=fit%marginal_effects(x(1:5,:),new_exog_zero=z(1:5,:))
        joint=fit%joint_marginal_effects(x(1:5,:),new_exog_zero=z(1:5,:), &
            count_columns=[count_col],gate_columns=[gate_col])
        base=old%joint_marginal_effects(x(1:5,:),new_exog_zero=z(1:5,:), &
            count_columns=[count_col],gate_columns=[gate_col])
        call vector_close(label//' AME point stable',joint%ame_joint,base%ame_joint,1.0e-9_dp)
        if (maxval(abs(joint%ame_se_joint-base%ame_se_joint))<1.0e-6_dp) &
            error stop 'Robust joint marginal SE must differ from default in test data'
        if (do_hc1) then
            if (hc1%status/=0) error stop 'HC1 hurdle did not converge'
            n=fit%nobs
            m=size(fit%params)
            scale=sqrt(real(n,dp)/real(n-m,dp))
            call matrix_close(label//' HC1 scale',hc1%cov_params,fit%cov_params*scale**2,2.0e-9_dp)
            call vector_close(label//' HC1 bse',hc1%bse,fit%bse*scale,2.0e-9_dp)
            partial1=hc1%marginal_effects(x(1:5,:),new_exog_zero=z(1:5,:))
            joint1=hc1%joint_marginal_effects(x(1:5,:),new_exog_zero=z(1:5,:), &
                count_columns=[count_col],gate_columns=[gate_col])
            call vector_close(label//' robust partial HC1',partial1%ame_se_count,partial%ame_se_count*scale,3.0e-8_dp)
            call vector_close(label//' robust gate HC1',partial1%ame_se_gate,partial%ame_se_gate*scale,3.0e-8_dp)
            call vector_close(label//' robust joint HC1',joint1%ame_se_joint,joint%ame_se_joint*scale,3.0e-8_dp)
            call matrix_close(label//' robust joint pointwise HC1',joint1%se_dmean_dx_joint, &
                joint%se_dmean_dx_joint*scale,3.0e-8_dp)
        end if
        print *, 'PASS ',label, ' HC0 and robust marginal effects'
    end subroutine check_hurdle
end program test_count_sandwich
