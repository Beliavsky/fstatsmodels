! SPDX-License-Identifier: MIT
program mv_elliptical_fit_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mv_elliptical_distribution, mv_elliptical_fit_results, mvt, mvnormal_fit, mvt_fit
    implicit none
    integer, parameter :: dp = real64, n = 200
    real(dp) :: x(n,2), w(n), sigma(2,2), mu(2)
    type(mv_elliptical_distribution) :: truth
    type(mv_elliptical_fit_results) :: gaussian, student, regularized
    integer :: status, nseed
    integer, allocatable :: seed(:)

    mu = [0.0_dp,1.0_dp]
    sigma = reshape([1.0_dp,0.6_dp,0.6_dp,1.5_dp],[2,2])
    truth = mvt(mu,sigma,4.0_dp)
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = 12345
    call random_seed(put=seed)
    call truth%rvs(x,status)
    if (status /= 0) error stop 'simulation failed'
    x(1,:) = [10.0_dp,12.0_dp] ! an extreme observation
    gaussian = mvnormal_fit(x)
    student = mvt_fit(x) ! jointly estimate location, shape and df
    if (.not. gaussian%converged .or. .not. student%converged) error stop 'MLE failed'
    print '(a,2f10.5)', 'Gaussian location: ', gaussian%location
    print '(a,2f10.5)', 'Student-t location:', student%location
    print '(a,f10.5)', 'Estimated df:     ', student%df
    print '(a,l1)', 'DF at bound:      ', student%df_at_bound
    print '(a,2f12.4)', 'Log likelihoods:  ', gaussian%loglike,student%loglike
    print '(a,2f12.4)', 'AIC:              ', gaussian%aic,student%aic
    print '(a,f10.5)', 'Outlier precision: ', student%posterior_weights(1)
    print '(a,2f10.5)', 'Student-t SDs:     ', student%model%std()

    ! Fixed degrees of freedom, fractional weights and diagonal shape shrinkage.
    w = 1.0_dp
    w(1) = 0.5_dp
    regularized = mvt_fit(x,df=4.0_dp,weights=w,regularization=0.05_dp)
    if (.not. regularized%converged) error stop 'regularized fitting failed'
    print '(a,2f10.5)', 'Regularized location:', regularized%location
    print '(a,2f10.5)', 'Regularized shape row 1:', regularized%shape(1,:)
    print '(a,i0)', 'EM iterations: ', regularized%iterations
end program mv_elliptical_fit_example
