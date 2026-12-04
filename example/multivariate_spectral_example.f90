! SPDX-License-Identifier: MIT
program multivariate_spectral_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : multivariate_spectral_test, multivariate_spectral_results, lmd_success
    use statsmodels_tsa, only : spectral_tsa => multivariate_spectral_test
    implicit none
    real(dp) :: y(150,4)
    type(multivariate_spectral_results) :: exact, projected
    integer :: i
    do i=1,size(y,1)
        y(i,:)=[sin(0.19_dp*i),cos(0.43_dp*i),sin(0.31_dp*i),cos(0.23_dp*i)]
    end do
    exact=multivariate_spectral_test(y,max_lag=4,nboot=99,seed=12345)
    projected=spectral_tsa(y,max_lag=4,nboot=99,seed=12345,method='projection',nfreq=32)
    if (exact%status/=lmd_success.or.projected%status/=lmd_success) error stop 'spectral example failed'
    print *, 'Exact statistic and p-value: ',exact%statistic,exact%pvalue
    print *, 'Projected statistic and p-value: ',projected%statistic,projected%pvalue
end program multivariate_spectral_example
