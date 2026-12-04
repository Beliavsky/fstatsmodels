! SPDX-License-Identifier: MIT
program example_krippendorff_alpha
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : krippendorff_alpha
    implicit none
    real(dp) :: ratings(12,4), nan
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    ratings(1,:)  = [1.0_dp, 1.0_dp, nan, 1.0_dp]
    ratings(2,:)  = [2.0_dp, 2.0_dp, 3.0_dp, 2.0_dp]
    ratings(3,:)  = 3.0_dp
    ratings(4,:)  = 3.0_dp
    ratings(5,:)  = 2.0_dp
    ratings(6,:)  = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
    ratings(7,:)  = 4.0_dp
    ratings(8,:)  = [1.0_dp, 1.0_dp, 2.0_dp, 1.0_dp]
    ratings(9,:)  = 2.0_dp
    ratings(10,:) = [nan, 5.0_dp, 5.0_dp, 5.0_dp]
    ratings(11,:) = [nan, nan, 1.0_dp, 1.0_dp]
    ratings(12,:) = [nan, 3.0_dp, nan, nan]
    print '(a,f10.6)', 'Nominal:  ', krippendorff_alpha(ratings)
    print '(a,f10.6)', 'Ordinal:  ', krippendorff_alpha(ratings,'ordinal')
    print '(a,f10.6)', 'Interval: ', krippendorff_alpha(ratings,'interval')
    print '(a,f10.6)', 'Ratio:    ', krippendorff_alpha(ratings,'ratio')
end program example_krippendorff_alpha
