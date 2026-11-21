! SPDX-License-Identifier: MIT
! v0.53: simultaneous control propagates into ZINB and NB hurdle variants.
program test_count_certified_models
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_negative_binomial_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set, count_mc_alpha_spend
    implicit none
    integer, parameter :: dp=real64, nzi=240,nh=360,nnb=960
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
    type(zero_inflated_results) :: zinb
    type(hurdle_results) :: hurdle_nb,hurdle_nb_gate,hurdle_both
    type(count_bootstrap_confidence_set) :: ci
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,exog_infl=z)
    if (zinb%status/=0) error stop 'ZINB fit failed'
    ci=zinb%parametric_lr_confidence_set(size(zinb%params), &
        zinb%alpha*[0.9_dp,1.0_dp,1.1_dp], &
        n_reps=19,seed=19361,confidence_level=0.80_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',certification_aware=.true.,max_iter=250,tol=1.0e-4_dp)
    call verify(ci,'ZINB2 dispersion')
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    zh=xh(:,1:2)
    hurdle_nb=hurdle_negative_binomial_fit(real(count_hnb,dp),xh,exog_zero=zh)
    if (hurdle_nb%status/=0) error stop 'Hurdle NB fit failed'
    ci=hurdle_nb%parametric_lr_confidence_set(size(hurdle_nb%params), &
        hurdle_nb%alpha*[0.95_dp,1.0_dp,1.05_dp], &
        n_reps=19,seed=19361,confidence_level=0.80_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',certification_aware=.true.,max_iter=300,tol=1.0e-4_dp)
    call verify(ci,'Hurdle NB2 positive dispersion')
    do i=1,nnb
        t=real(i,dp)
        xnb(i,:)=[1.0_dp,sin(t/49.0_dp)+t/2200.0_dp,cos(t/39.0_dp)-t/2350.0_dp]
    end do
    hurdle_nb_gate=hurdle_poisson_fit(real(count_p,dp),xnb,zero_dist='negbin')
    if (hurdle_nb_gate%status/=0) error stop 'Poisson/NB hurdle fit failed'
    ci=hurdle_nb_gate%parametric_lr_confidence_set(hurdle_nb_gate%n_zero+1, &
        hurdle_nb_gate%alpha_zero*[0.95_dp,1.0_dp,1.05_dp], &
        n_reps=19,seed=19361,confidence_level=0.80_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',certification_aware=.true.,max_iter=500,tol=1.0e-4_dp)
    call verify(ci,'Poisson/NB2 zero-process dispersion')
    hurdle_both=hurdle_negative_binomial_fit(real(count_nb,dp),xnb,zero_dist='negbin')
    if (hurdle_both%status/=0) error stop 'NB/NB hurdle fit failed'
    ci=hurdle_both%parametric_lr_confidence_set(hurdle_both%n_zero+1, &
        hurdle_both%alpha_zero*[0.95_dp,1.0_dp,1.05_dp], &
        n_reps=19,seed=19361,confidence_level=0.80_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5, &
        mc_control='simultaneous',certification_aware=.true.,max_iter=500,tol=1.0e-4_dp)
    call verify(ci,'NB2/NB2 zero-process dispersion')
    print '(a)', 'Certification-aware ZINB/NB2 hurdle variants: PASS'
contains
    subroutine verify(result,label)
        type(count_bootstrap_confidence_set), intent(in) :: result !! model inversion
        character(len=*), intent(in) :: label !! test label
        integer :: k
        if (result%n_evaluated/=3 .or. result%mc_control/='simultaneous' .or. &
            .not.result%certification_aware) then
            print *, trim(label),': malformed result'
            error stop 'Simultaneous model output incorrect'
        end if
        if (.not. allocated(result%provisional_accepted)) &
            error stop 'Certified mode must expose provisional acceptance separately'
        if (any(result%accepted.neqv.result%mc_certified_accept)) &
            error stop 'Certified mode incorrectly exposes provisional acceptance'
        if (any(result%test_status/=0)) then
            print *, trim(label),': null statuses=',result%test_status
            error stop 'Simultaneous model null fit failed'
        end if
        do k=1,3
            if (result%mc_evaluation_order(k)/=k .or. &
                abs(result%mc_null_error_rate(k)-count_mc_alpha_spend(k,0.05_dp))>1.0e-15_dp) &
                error stop 'Model interface did not propagate familywise risk allocation'
        end do
        if (sum(result%mc_null_error_rate)>0.05_dp) &
            error stop 'Model-specific allocation exceeds family MC error budget'
    end subroutine verify
end program test_count_certified_models
