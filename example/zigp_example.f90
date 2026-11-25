program zigp_example
    !! ZIGP-2 count regression with a logit model for extra structural zeros.
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : zigp_results, zero_inflated_generalized_poisson_fit
    implicit none
    integer, parameter :: n=120
    integer :: y(n),i
    real(dp) :: x(n,2),z(n,1),exposure(n),offset(n)
    real(dp), allocatable :: pred(:),prob(:,:)
    type(zigp_results) :: fit
    logical :: ok
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=sin(0.13_dp*real(i,dp))
        z(i,1)=1.0_dp
        exposure(i)=0.9_dp+0.2_dp*real(mod(i,7),dp)
        offset(i)=0.05_dp*cos(0.1_dp*real(i,dp))
        y(i)=mod(i*i+i/3,5)
        if (mod(i,5)==0) y(i)=0
    end do
    fit=zero_inflated_generalized_poisson_fit(y,x,z,p=2,offset=offset,exposure=exposure)
    if (fit%status/=0) error stop trim(fit%message)
    print '(a,*(1x,f11.5))', 'ZIGP-2 parameters [gate, count, dispersion]:',fit%params
    print '(a,f12.5)', 'Maximized log likelihood: ',fit%llf
    pred=fit%predict(x(1:1,:),z(1:1,:),offset(1:1),exposure(1:1),ok)
    if (.not.ok) error stop 'ZIGP prediction failed'
    prob=fit%predict_prob(x(1:1,:),[0,1,2,3],z(1:1,:),offset(1:1),exposure(1:1),ok)
    if (.not.ok) error stop 'ZIGP probability prediction failed'
    print '(a,f12.5)', 'First observation predicted mean: ',pred(1)
    print '(a,4f12.5)', 'Probabilities P(0), P(1), P(2), P(3): ',prob(1,:)
end program zigp_example
