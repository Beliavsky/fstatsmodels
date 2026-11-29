program negative_binomial_p_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: negative_binomial_p_fit, negative_binomial_p_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=24
    integer :: i,p,y(n)
    real(dp) :: x(n,1),exposure(n)
    real(dp), allocatable :: prob(:,:)
    type(negative_binomial_p_results) :: fit
    y=[0,2,0,9,1,0,5,0,7,1,0,8,0,12,2,0,18,1,0,12,4,0,21,2]
    do i=1,n
        x(i,1)=real(i-1,dp)/real(n-1,dp)
        exposure(i)=1.0_dp+0.2_dp*mod(i,3)
    end do
    do p=1,2
        fit=negative_binomial_p_fit(y,x,p=p,exposure=exposure,add_intercept=.true.)
        if (fit%status/=0) error stop fit%message
        print *, 'NB power: ',p
        print *, 'beta and alpha: ',fit%params
        print *, 'standard errors: ',fit%bse
        print *, 'log likelihood, AIC: ',fit%llf,fit%aic
        prob=fit%predict_prob(x,[0,1,2],exposure=exposure)
        print *, 'First observation P(Y=0,1,2): ',prob(1,:)
    end do
end program negative_binomial_p_example
