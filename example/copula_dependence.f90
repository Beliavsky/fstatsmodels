! SPDX-License-Identifier: MIT
! Gaussian and Archimedean copulas through the public statsmodels module.
program copula_dependence
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : copula_model, copula_fit_results, gaussian_copula, &
        student_t_copula, clayton_copula, frank_copula, gumbel_copula, &
        copula_fit_tau, copula_fit_mle
    implicit none
    integer, parameter :: dp=real64
    type(copula_model) :: model, alternative
    type(copula_fit_results) :: fitted, rankfit
    real(dp), allocatable :: observations(:,:)
    real(dp) :: u(2), tails(2)

    model=gaussian_copula(0.65_dp)
    if (model%status/=0) error stop 'Gaussian copula initialization failed'
    observations=model%rvs(200,seed=20261115)
    fitted=copula_fit_mle(observations,'gaussian')
    rankfit=copula_fit_tau(observations,'gaussian')
    if (fitted%status/=0 .or. rankfit%status/=0) error stop 'Gaussian copula fitting failed'
    print '(a,f8.4)', 'Gaussian generating correlation: ',model%rho
    print '(a,f8.4)', 'Maximum likelihood correlation: ',fitted%model%rho
    print '(a,f8.4)', 'Kendall-tau-based correlation: ',rankfit%model%rho
    print '(a,f12.4)', 'Gaussian pseudo log likelihood: ',fitted%loglik

    u=[0.3_dp,0.7_dp]
    alternative=student_t_copula(0.65_dp,5.0_dp)
    tails=alternative%tail_dependence()
    print '(a,f10.6)', 'Student-t copula density at (0.3,0.7): ',alternative%pdf(u)
    print '(a,2f10.6)', 'Student-t lower/upper tail dependence: ',tails

    alternative=clayton_copula(2.0_dp)
    print '(a,f10.6)', 'Clayton conditional CDF: ',alternative%conditional_cdf(u(2),u(1))
    alternative=frank_copula(-3.0_dp)
    print '(a,f10.6)', 'Frank CDF: ',alternative%cdf(u)
    alternative=gumbel_copula(1.8_dp)
    tails=alternative%tail_dependence()
    print '(a,f10.6)', 'Gumbel copula upper tail dependence: ',tails(2)
end program copula_dependence
