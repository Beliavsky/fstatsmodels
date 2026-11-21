! Ordinal categories, proportional-odds and ordered-normal models.
program ordered_regression
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: ordered_logit_fit, ordered_probit_fit, ordered_results
    implicit none
    integer, parameter :: dp=real64, n=200
    real(dp) :: x(n,2), latent(n), t, xnew(2,2)
    integer :: y(n),i
    type(ordered_results) :: fit
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(0.17_dp*t)+t/150.0_dp
        x(i,2)=cos(0.11_dp*t)+t/180.0_dp
        latent(i)=0.55_dp*x(i,1)-0.75_dp*x(i,2) &
            +0.95_dp*sin(1.123_dp*t)+0.75_dp*cos(0.553_dp*t)
    end do
    y=0
    where(latent>=-1.05_dp) y=1
    where(latent>=0.10_dp) y=2
    where(latent>=1.15_dp) y=3
    xnew(1,:)=[0.2_dp,-0.3_dp]
    xnew(2,:)=[1.1_dp,0.7_dp]
    fit=ordered_logit_fit(y,x)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Ordered Logit failed'
    end if
    print *, 'Ordered Logit slopes:', fit%params(:fit%n_exog)
    print *, 'Ordered Logit cutpoints:', fit%thresholds
    print *, 'Ordered Logit log likelihood:', fit%llf
    print *, 'Class probabilities at two points:'
    print '(4f12.6)',transpose(fit%predict_proba(xnew))
    fit=ordered_probit_fit(y,x)
    if (fit%status/=0) error stop 'Ordered Probit failed'
    print *, 'Ordered Probit slopes:', fit%params(:fit%n_exog)
    print *, 'Ordered Probit cutpoints:', fit%thresholds
    print *, 'Ordered Probit log likelihood:', fit%llf
end program ordered_regression
