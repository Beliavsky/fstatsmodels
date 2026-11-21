! SPDX-License-Identifier: MIT
! v0.49: independent count simulation and restricted-null parametric LR tests.
program test_count_parametric
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_count_restricted, only: count_parametric_lr_results, count_simulate_model, &
        count_bootstrap_confidence_set
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, &
        zero_inflated_negative_binomial_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, &
        hurdle_negative_binomial_fit, hurdle_results
    implicit none
    integer, parameter :: dp=real64,nzi=240,nh=360,nnb=960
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

    integer, parameter :: count_p(nnb)=[ &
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
    integer, parameter :: count_nb(nnb)=[ &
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
    real(dp) :: x(nzi,3),z(nzi,2),xh(nh,3),zh(nh,2),xnb(nnb,3),t
    integer :: i
    type(zero_inflated_results) :: zip,zinb
    type(hurdle_results) :: hurdle,hurdle_nb,hurdle_nb_gate,hurdle_nb_both
    type(count_parametric_lr_results) :: boot,again,invalid
    type(count_bootstrap_confidence_set) :: ci
    call check_simulations()
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    ! Intentionally use nonrobust covariance: synthetic count bootstrap
    ! must work independently of one-way cluster inference.
    zip=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (zip%status/=0) error stop 'ZIP fit failed'
    boot=zip%parametric_lr_bootstrap(4,null_value=zip%params(4)-0.10_dp, &
        n_reps=19,seed=19361,max_iter=250,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'ZIP:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'ZIP parametric LR inference failed'
    end if
    if (boot%n_success<18 .or. .not. allocated(boot%bootstrap_lr)) &
        error stop 'ZIP bootstrap refits missing'
    if (.not. all(ieee_is_finite(boot%bootstrap_lr)) .or. any(boot%bootstrap_lr<0.0_dp)) &
        error stop 'Invalid parametric LR bootstrap sample'
    if (boot%pvalue<1.0_dp/20.0_dp .or. boot%pvalue>1.0_dp) &
        error stop 'Invalid MC p-value'
    again=zip%parametric_lr_bootstrap(4,null_value=zip%params(4)-0.10_dp, &
        n_reps=19,seed=19361,max_iter=250,tol=1.0e-4_dp)
    if (again%status/=0) error stop 'Repeat parametric LR test failed'
    if (any(boot%bootstrap_lr/=again%bootstrap_lr) .or. boot%pvalue/=again%pvalue) &
        error stop 'Parametric bootstrap is not reproducible'
    invalid=zip%parametric_lr_bootstrap(4,n_reps=8)
    if (invalid%status==0) error stop 'Accepted fewer than 19 parametric draws'
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,exog_infl=z)
    if (zinb%status/=0) error stop 'ZINB original fit failed'
    boot=zinb%parametric_lr_bootstrap(4,null_value=zinb%params(4)+0.1_dp, &
        n_reps=19,seed=19361,max_iter=250,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'ZINB:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'ZINB parametric LR inference failed'
    end if
    ! A positive NB2 alpha null is expressed on the REPORTED scale.
    boot=zinb%parametric_lr_bootstrap(size(zinb%params),null_value=zinb%alpha, &
        n_reps=19,seed=19361,max_iter=250,tol=1.0e-4_dp)
    if (boot%status/=0 .or. boot%observed_lr>0.0001_dp) then
        print *, 'ZINB alpha:',trim(boot%message),boot%observed_lr
        error stop 'ZINB dispersion-scale null LR failed'
    end if
    if (abs(boot%restricted_params(size(zinb%params))-zinb%alpha)>1.0e-12_dp) &
        error stop 'Parametric LR NB2 alpha reported scale wrong'
    ! Inversion of an interior NB2 dispersion hypothesis on the REPORTED alpha scale.
    ci=zinb%parametric_lr_confidence_set(size(zinb%params), &
        zinb%alpha*[0.95_dp,1.0_dp,1.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'ZINB count alpha')
    invalid=zinb%parametric_lr_bootstrap(size(zinb%params),null_value=0.0_dp,n_reps=19)
    if (invalid%status==0) error stop 'Parametric LR accepted alpha=0 null'
    zh=xh(:,1:2)
    hurdle=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hurdle%status/=0) error stop 'Hurdle original fit failed'
    boot=hurdle%parametric_lr_bootstrap(5,null_value=hurdle%params(5)-0.10_dp, &
        n_reps=19,seed=19361,max_iter=250,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'Hurdle:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'Hurdle parametric LR inference failed'
    end if
    ci=hurdle%parametric_lr_confidence_set(5, &
        hurdle%params(5)+[-0.05_dp,0.0_dp,0.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'Hurdle Poisson count slope')
    hurdle_nb=hurdle_negative_binomial_fit(real(count_hnb,dp),xh,exog_zero=zh)
    if (hurdle_nb%status/=0) error stop 'Hurdle NB2 original fit failed'
    boot=hurdle_nb%parametric_lr_bootstrap(hurdle_nb%n_zero+2, &
        null_value=hurdle_nb%params(hurdle_nb%n_zero+2)+0.10_dp, &
        n_reps=19,seed=19361,max_iter=300,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'Hurdle NB2:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'Hurdle NB2 parametric LR inference failed'
    end if
    ci=hurdle_nb%parametric_lr_confidence_set(size(hurdle_nb%params), &
        hurdle_nb%alpha*[0.95_dp,1.0_dp,1.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=300,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'Hurdle NB count alpha')
    do i=1,nnb
        t=real(i,dp)
        xnb(i,:)=[1.0_dp,sin(t/49.0_dp)+t/2200.0_dp,cos(t/39.0_dp)-t/2350.0_dp]
    end do
    hurdle_nb_gate=hurdle_poisson_fit(real(count_p,dp),xnb,zero_dist='negbin')
    if (hurdle_nb_gate%status/=0) error stop 'Poisson count/NB2 zero original fit failed'
    boot=hurdle_nb_gate%parametric_lr_bootstrap(hurdle_nb_gate%n_zero+3, &
        null_value=hurdle_nb_gate%params(hurdle_nb_gate%n_zero+3)+0.1_dp, &
        n_reps=19,seed=19361,max_iter=500,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'Poisson/NB2 zero:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'Poisson count/NB2 zero parametric LR inference failed'
    end if
    ci=hurdle_nb_gate%parametric_lr_confidence_set(hurdle_nb_gate%n_zero+1, &
        hurdle_nb_gate%alpha_zero*[0.95_dp,1.0_dp,1.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=500,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'Hurdle NB gate alpha / Poisson count')
    hurdle_nb_both=hurdle_negative_binomial_fit(real(count_nb,dp),xnb,zero_dist='negbin')
    if (hurdle_nb_both%status/=0) error stop 'NB2 count/NB2 zero original fit failed'
    boot=hurdle_nb_both%parametric_lr_bootstrap(hurdle_nb_both%n_zero+3, &
        null_value=hurdle_nb_both%params(hurdle_nb_both%n_zero+3)+0.1_dp, &
        n_reps=19,seed=19361,max_iter=500,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *, 'NB2/NB2 zero:',trim(boot%message),boot%n_success,boot%n_failed
        error stop 'NB2 count/NB2 zero parametric LR inference failed'
    end if
    ci=hurdle_nb_both%parametric_lr_confidence_set(hurdle_nb_both%n_zero+1, &
        hurdle_nb_both%alpha_zero*[0.95_dp,1.0_dp,1.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=500,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'Hurdle NB gate alpha / NB count')
    ci=hurdle_nb_both%parametric_lr_confidence_set(size(hurdle_nb_both%params), &
        hurdle_nb_both%alpha*[0.95_dp,1.0_dp,1.05_dp],n_reps=19,seed=19361, &
        confidence_level=0.80_dp,max_iter=500,tol=1.0e-4_dp)
    call assert_parametric_ci(ci,'Hurdle NB count alpha / NB gate')
    ! Null inversion must reject invalid dispersion grids before invoking refits.
    invalid=hurdle_nb_both%parametric_lr_bootstrap(hurdle_nb_both%n_zero+1, &
        null_value=0.0_dp,n_reps=19)
    if (invalid%status==0) error stop 'Hurdle alpha=0 should not pass'
    ci=hurdle_nb_both%parametric_lr_confidence_set(hurdle_nb_both%n_zero+1, &
        [-0.1_dp,0.0_dp,0.1_dp],n_reps=19)
    if (ci%status==0 .or. allocated(ci%pvalues)) &
        error stop 'Confidence set accepted a nonpositive alpha grid'
    ! The extra censored-NB2 alpha must also use its original reported scale.
    invalid=hurdle_nb_both%parametric_lr_bootstrap(hurdle_nb_both%n_zero+1, &
        null_value=0.0_dp,n_reps=19)
    if (invalid%status==0) error stop 'Hurdle zero-gate dispersion alpha=0 accepted'
    print *, 'Simulated ZIP/ZINB/hurdle moments and null parametric LR tests passed'
contains

    subroutine assert_parametric_ci(ci,label)
        type(count_bootstrap_confidence_set), intent(in) :: ci !! candidate inverted confidence set
        character(len=*), intent(in) :: label !! model / tested coefficient identifier
        if (.not. allocated(ci%pvalues)) then
            print *, trim(label),': ',trim(ci%message)
            error stop 'Parametric CI did not return evaluated grid'
        end if
        if (size(ci%pvalues)/=3 .or. ci%n_evaluated/=3 .or. &
            ci%test_method/='parametric_lr') error stop 'Parametric CI metadata invalid'
        if (any(ci%test_status/=0)) then
            print *, trim(label),' failed null test(s): ',ci%test_status
            error stop 'Parametric CI restricted null failed'
        end if
        if (any(ci%n_success<18) .or. any(ci%pvalues<0.0_dp) .or. &
            any(ci%pvalues>1.0_dp) .or. any(ci%n_failed_reps>1)) then
            print *, trim(label),' success counts: ',ci%n_success
            error stop 'Parametric CI Monte Carlo diagnostics wrong'
        end if
        if (any(ci%mc_ci_lower>ci%mc_ci_upper) .or. &
            any(ci%mc_ci_lower<0.0_dp) .or. any(ci%mc_ci_upper>1.0_dp)) &
            error stop 'Parametric CI Wilson intervals invalid'
    end subroutine assert_parametric_ci

    subroutine check_simulations()
        integer, parameter :: ns=40000
        real(dp) :: xs(ns,1),zs(ns,1),offset_s(ns),mu,lambda0,p0gate,p0count, &
            p0,expect_zero,expect_mean,alpha,alpha0
        real(dp), allocatable :: sample(:),again_y(:)
        real(dp) :: pars(4)
        integer :: s,s2,mode
        logical :: valid
        xs=1.0_dp
        zs=1.0_dp
        offset_s=0.0_dp
        mu=2.5_dp
        lambda0=0.9_dp
        alpha=0.7_dp
        alpha0=0.8_dp
        do mode=1,6
            s=19733
            select case(mode)
            case(1)
                pars(:2)=[log(0.30_dp/0.70_dp),log(mu)]
                call count_simulate_model(pars(:2),xs,zs,offset_s,'zip',.false.,s,sample,valid)
                p0=exp(-mu)
                expect_zero=0.30_dp+0.70_dp*p0
                expect_mean=0.70_dp*mu
            case(2)
                pars(:3)=[log(0.30_dp/0.70_dp),log(mu),log(alpha)]
                call count_simulate_model(pars(:3),xs,zs,offset_s,'zinb2',.false.,s,sample,valid)
                p0=(1.0_dp+alpha*mu)**(-1.0_dp/alpha)
                expect_zero=0.30_dp+0.70_dp*p0
                expect_mean=0.70_dp*mu
            case(3)
                pars(:2)=[log(lambda0),log(mu)]
                call count_simulate_model(pars(:2),xs,zs,offset_s,'hpoisson',.false.,s,sample,valid)
                p0gate=exp(-lambda0)
                p0count=exp(-mu)
                expect_zero=p0gate
                expect_mean=(1.0_dp-p0gate)*mu/(1.0_dp-p0count)
            case(4)
                pars(:3)=[log(lambda0),log(mu),log(alpha)]
                call count_simulate_model(pars(:3),xs,zs,offset_s,'hnb2',.false.,s,sample,valid)
                p0gate=exp(-lambda0)
                p0count=(1.0_dp+alpha*mu)**(-1.0_dp/alpha)
                expect_zero=p0gate
                expect_mean=(1.0_dp-p0gate)*mu/(1.0_dp-p0count)
            case(5)
                pars(:3)=[log(lambda0),log(alpha0),log(mu)]
                call count_simulate_model(pars(:3),xs,zs,offset_s,'hpoisson',.true.,s,sample,valid)
                p0gate=(1.0_dp+alpha0*lambda0)**(-1.0_dp/alpha0)
                p0count=exp(-mu)
                expect_zero=p0gate
                expect_mean=(1.0_dp-p0gate)*mu/(1.0_dp-p0count)
            case(6)
                pars=[log(lambda0),log(alpha0),log(mu),log(alpha)]
                call count_simulate_model(pars,xs,zs,offset_s,'hnb2',.true.,s,sample,valid)
                p0gate=(1.0_dp+alpha0*lambda0)**(-1.0_dp/alpha0)
                p0count=(1.0_dp+alpha*mu)**(-1.0_dp/alpha)
                expect_zero=p0gate
                expect_mean=(1.0_dp-p0gate)*mu/(1.0_dp-p0count)
            end select
            if (.not. valid) error stop 'Simulation returned invalid sample'
            if (any(sample/=real(nint(sample),dp)) .or. any(sample<0.0_dp)) &
                error stop 'Simulation did not generate nonnegative integer counts'
            if (abs(real(count(sample==0.0_dp),dp)/real(ns,dp)-expect_zero)>0.015_dp) then
                print *, mode,' empirical zero ',real(count(sample==0.0_dp),dp)/real(ns,dp),expect_zero
                error stop 'Simulated model zero probability mismatch'
            end if
            if (abs(sum(sample)/real(ns,dp)-expect_mean)>0.09_dp) then
                print *, mode,' empirical mean ',sum(sample)/real(ns,dp),expect_mean
                error stop 'Simulated count mean mismatch'
            end if
            s2=19733
            select case(mode)
            case(1)
                call count_simulate_model(pars(:2),xs,zs,offset_s,'zip',.false.,s2,again_y,valid)
            case(2)
                call count_simulate_model(pars(:3),xs,zs,offset_s,'zinb2',.false.,s2,again_y,valid)
            case(3)
                call count_simulate_model(pars(:2),xs,zs,offset_s,'hpoisson',.false.,s2,again_y,valid)
            case(4)
                call count_simulate_model(pars(:3),xs,zs,offset_s,'hnb2',.false.,s2,again_y,valid)
            case(5)
                call count_simulate_model(pars(:3),xs,zs,offset_s,'hpoisson',.true.,s2,again_y,valid)
            case(6)
                call count_simulate_model(pars,xs,zs,offset_s,'hnb2',.true.,s2,again_y,valid)
            end select
            if (.not. valid .or. any(sample/=again_y) .or. s/=s2) &
                error stop 'Simulation not exactly reproducible with same seed'
        end do
        ! Stress the PTRS high-rate Poisson branch and the gamma sampler
        ! with shape below one (alpha > 1), including log-offsets.
        s=27311
        call count_simulate_model([log(0.1_dp/0.9_dp),log(55.0_dp)], &
            xs,zs,offset_s,'zip',.false.,s,sample,valid)
        if (.not. valid) error stop 'High-rate Poisson sampler failed'
        if (abs(sum(sample)/real(ns,dp)-49.5_dp)>0.55_dp) &
            error stop 'High-rate Poisson mean mismatch'
        s=27311
        call count_simulate_model([log(0.1_dp/0.9_dp),log(40.0_dp),log(2.0_dp)], &
            xs,zs,offset_s,'zinb2',.false.,s,sample,valid)
        if (.not. valid) error stop 'NB2 gamma shape <1 sampler failed'
        if (abs(sum(sample)/real(ns,dp)-36.0_dp)>1.5_dp) &
            error stop 'High-dispersion NB2 mean mismatch'
        s=27311
        call count_simulate_model([log(1.0_dp),log(1.0e-5_dp)], &
            xs,zs,offset_s,'hpoisson',.false.,s,sample,valid)
        if (.not. valid) error stop 'Tiny-mean zero-truncated Poisson sampling failed'
        if (abs(sum(sample)/real(ns,dp)-(1.0_dp-exp(-1.0_dp)))>0.02_dp) &
            error stop 'Tiny-mean conditional positive sampling mismatch'
        s=27311
        offset_s=log(2.0_dp)
        call count_simulate_model([log(0.1_dp/0.9_dp),log(2.5_dp)], &
            xs,zs,offset_s,'zip',.false.,s,sample,valid)
        if (.not. valid) error stop 'Offset count sampler failed'
        if (abs(sum(sample)/real(ns,dp)-4.5_dp)>0.12_dp) &
            error stop 'Combined offset/exposure not applied to count mean'
    end subroutine check_simulations
end program test_count_parametric
