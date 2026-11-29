! SPDX-License-Identifier: MIT
program mv_elliptical_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mv_elliptical_distribution, mvnormal, mvt, mv_probability_result
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: mu(3),sigma(3,3),x(3),draws(5,3),projection(2,3)
    integer :: status
    type(mv_elliptical_distribution) :: normal,student,conditional,portfolio,standardized
    type(mv_probability_result) :: probability

    mu = [-1.0_dp,0.0_dp,2.0_dp]
    sigma = reshape([1.0_dp,0.5_dp,0.75_dp,0.5_dp,1.5_dp,0.6_dp,0.75_dp,0.6_dp,2.0_dp],[3,3])
    x = [0.0_dp,1.0_dp,1.5_dp]
    normal = mvnormal(mu,sigma)
    student = mvt(mu,sigma,5.0_dp)
    if (.not. normal%valid() .or. .not. student%valid()) error stop 'invalid model'
    print '(a,f12.8)', 'Normal density:    ',normal%pdf(x)
    print '(a,f12.8)', 'Student-t density: ',student%pdf(x)
    print '(a,3f10.5)', 'Student-t SDs:     ',student%std()

    ! Condition on the second variable being 1.0; retain the first and third.
    conditional = student%conditional([1,3],[1.0_dp])
    if (.not. conditional%valid()) error stop 'invalid conditional distribution'
    print '(a,f8.3)', 'Conditional df:     ',conditional%df()
    print '(a,2f10.5)', 'Conditional means: ',conditional%mean()

    ! Two linear combinations, for example returns of two portfolios.
    projection(1,:) = [0.4_dp,0.3_dp,0.3_dp]
    projection(2,:) = [0.0_dp,1.0_dp,-1.0_dp]
    portfolio = student%affine_transformed([0.0_dp,0.0_dp],projection)
    print '(a,2f10.5)', 'Portfolio scales:  ',portfolio%std_sigma()
    standardized = student%standardized()
    print '(a,3f10.5)', 'Whitened point:    ',student%standardize(x)
    print '(a,3f10.5)', 'Standardized SDs:  ',standardized%std()

    probability = normal%rectangle_probability(mu-1.0_dp,mu+1.0_dp,maxpts=8192,seed=123)
    print '(a,f12.8,a,es12.4,a,l1)', 'Rectangle probability: ',probability%probability, &
        ', estimated error: ',probability%error,', converged: ',probability%converged
    call student%rvs(draws,status)
    if (status/=0) error stop 'simulation failed'
    print '(a,3f10.5)', 'First Student-t draw: ',draws(1,:)
end program mv_elliptical_example
