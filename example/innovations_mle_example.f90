program innovations_mle_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : innovations_mle, innovations_mle_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(96), noise(96)
    integer :: i
    type(innovations_mle_results) :: fitted

    do i=1,size(x)
        noise(i)=sin(real(i,dp)*1.183_dp)+0.4_dp*cos(real(i,dp)*0.772_dp)
    end do
    x=0.0_dp
    do i=1,size(x)
        x(i)=noise(i)
        if (i>1) x(i)=x(i)+0.45_dp*x(i-1)+0.25_dp*noise(i-1)
    end do
    fitted=innovations_mle(x,ar_order=1,ma_order=1,max_iter=1100)
    if (fitted%status/=0) error stop 'Innovations MLE failed'
    print *, 'AR coefficient: ',fitted%ar
    print *, 'MA coefficient: ',fitted%ma
    print *, 'Innovation variance: ',fitted%sigma2
    print *, 'Exact Gaussian log-likelihood: ',fitted%llf
    print *, 'Converged: ',fitted%converged
end program innovations_mle_example
