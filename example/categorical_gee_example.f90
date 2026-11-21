! SPDX-License-Identifier: MIT
program categorical_gee_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ordinal_gee_fit, nominal_gee_fit, categorical_gee_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=180
    integer :: y(n), groups(n),i
    real(dp) :: x(n,2), xn(n,2), mu, u
    type(categorical_gee_results) :: ord,nom
    do i=1,n
        x(i,1)=sin(0.35_dp*real(i,dp))
        x(i,2)=cos(0.19_dp*real(i,dp))
        xn(i,1)=1.0_dp
        xn(i,2)=x(i,1)
        groups(i)=100+7*((i-1)/5)
        mu=0.4_dp*x(i,1)-0.35_dp*x(i,2)
        u=real(mod(i*149,1009),dp)/1009.0_dp
        y(i)=1
        if (u>1.0_dp/(1.0_dp+exp(0.8_dp+mu))) y(i)=2
        if (u>1.0_dp/(1.0_dp+exp(-0.8_dp+mu))) y(i)=3
    end do
    ord=ordinal_gee_fit(y,x,groups)
    if (ord%status/=0) error stop 'OrdinalGEE example did not converge'
    nom=nominal_gee_fit(y,xn,groups)
    if (nom%status/=0) error stop 'NominalGEE example did not converge'
    print '(a,*(1x,f12.7))','OrdinalGEE coefficients:',ord%params
    print '(a,*(1x,f12.7))','NominalGEE coefficients:',nom%params
    print '(a,3(1x,f12.7))','Ordinal probabilities, first row:',ord%fitted_prob(1,:)
    print '(a,3(1x,f12.7))','Nominal probabilities, first row:',nom%fitted_prob(1,:)
end program categorical_gee_example
