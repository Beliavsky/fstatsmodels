! Alternative-specific random coefficients, shared by all choices of a person.
program mixed_logit_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64, int64
    use statsmodels, only : mixed_logit_draws, mixed_logit_fit, mixed_logit_results, &
        mixed_logit_prediction, mixed_logit_success
    implicit none
    integer, parameter :: ng=100, nt=6, n=ng*nt, j=3, k=2
    real(dp) :: x(n,j,k), b(k), v(j), prob(j), u, theta(3), w(1,128)
    real(dp), allocatable :: z(:,:), simdraw(:,:)
    integer :: y(n), groups(n), i, g, a, t, chosen
    integer(int64) :: state
    type(mixed_logit_results) :: fit
    type(mixed_logit_prediction) :: pred, individual
    state=7429_int64
    z=mixed_logit_draws(1,128,seed=29)
    simdraw=mixed_logit_draws(1,ng,seed=672)
    do g=1,ng
        ! Preference for quality is positive on average; price coefficient is fixed.
        b=[0.8_dp+1.1_dp*simdraw(1,g),-0.9_dp]
        do t=1,nt
            i=(g-1)*nt+t
            groups(i)=1000+7*g
            do a=1,j
                x(i,a,1)=2.0_dp*uniform()-1.0_dp
                x(i,a,2)=2.0_dp*uniform()
            end do
            v=matmul(x(i,:,:),b)
            prob=exp(v-maxval(v))
            prob=prob/sum(prob)
            u=uniform()
            chosen=j
            do a=1,j-1
                if (u<=sum(prob(:a))) then
                    chosen=a
                    exit
                end if
            end do
            y(i)=chosen
        end do
    end do
    ! First k parameters are fixed coefficients or means in latent normal space.
    ! The remaining parameter is log of the random coefficient's standard deviation.
    theta=[0.5_dp,-0.5_dp,log(0.7_dp)]
    fit=mixed_logit_fit(x,y,[1],theta,draws=z,groups=groups)
    if (fit%status/=mixed_logit_success) error stop 'Mixed logit example did not converge'
    print '(a,2f12.6)', 'Estimated preference means: ',fit%params(:k)
    print '(a,f12.6)', 'Quality coefficient standard deviation: ',fit%factor(1,1)
    print '(a,f14.6)', 'Simulated log likelihood: ',fit%loglike
    ! Population prediction and prediction conditional on individual 1's past choices.
    pred=fit%predict(x(:1,:,:))
    w(1,:)=fit%evaluation%posterior(fit%evaluation%group_index(1),:)
    individual=fit%predict(x(:1,:,:),draw_weights=w)
    print '(a,3f12.6)', 'Population probabilities: ',pred%probabilities(1,:)
    print '(a,3f12.6)', 'Posterior-weighted probabilities: ',individual%probabilities(1,:)
contains
    function uniform() result(value)
        real(dp) :: value
        state=mod(48271_int64*state,2147483647_int64)
        value=real(state,dp)/2147483647.0_dp
    end function uniform
end program mixed_logit_example
