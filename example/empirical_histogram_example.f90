! SPDX-License-Identifier: MIT
program empirical_histogram_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : histogram_distribution, histdist, empiricalcdf, &
        quantiles, edf_normal_inverse_transformed
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: data(8)=[3.0_dp,1.0_dp,2.0_dp,5.0_dp,3.0_dp,6.0_dp,4.0_dp,8.0_dp]
    type(histogram_distribution) :: h
    print *, 'Hazen plotting positions: ', empiricalcdf(data,'Hazen')
    print *, 'Quartiles: ', quantiles(data,[0.25_dp,0.5_dp,0.75_dp])
    print *, 'Normal scores: ', edf_normal_inverse_transformed(data)
    h=histdist(data,method='freedman')
    if (h%status/=0) error stop 'Histogram fit failed'
    print *, 'Bin edges: ',h%bin_edges()
    print *, 'Bin probabilities: ',h%probabilities()
    print *, 'CDF at 4, 6: ',h%cdf([4.0_dp,6.0_dp])
    print *, 'Histogram quantiles: ',h%ppf([0.25_dp,0.5_dp,0.75_dp])
end program empirical_histogram_example
