! A two-level travel-choice model with an availability mask.
program nested_logit_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : nested_logit_fit, nested_logit_predict, nested_logit_results, nested_logit_prediction
    implicit none
    integer, parameter :: dp=real64, n=1500, j=3, p=2
    real(dp) :: x(n,j,p), random, cumulative, beta(p), tau(2)
    logical :: available(n,j)
    integer :: i,k,seed_size,chosen(n),nest(j)
    integer, allocatable :: seed(:)
    type(nested_logit_prediction) :: pred
    type(nested_logit_results) :: fit
    ! Alternatives 1 and 2 belong to the same nest; alternative 3 is alone.
    nest=[1,1,2]
    beta=[-1.1_dp,0.7_dp]
    tau=[0.55_dp,1.0_dp]
    call random_seed(size=seed_size)
    allocate(seed(seed_size))
    seed=[(315+i*31,i=1,seed_size)]
    call random_seed(put=seed)
    call random_number(x)
    x=4.0_dp*x-2.0_dp
    available=.true.
    available(1:n:5,2)=.false.
    pred=nested_logit_predict(x,nest,beta,tau,available)
    if (pred%status/=0) error stop 'Prediction failed'
    do i=1,n
        call random_number(random)
        cumulative=0.0_dp
        chosen(i)=findloc(available(i,:),.true.,dim=1,back=.true.)
        do k=1,j
            if (.not.available(i,k)) cycle
            cumulative=cumulative+pred%probabilities(i,k)
            if (random<cumulative) then
                chosen(i)=k
                exit
            end if
        end do
    end do
    ! Estimate tau for the first nest; singleton scale is fixed by default.
    fit=nested_logit_fit(x,chosen,nest,available=available)
    if (.not.fit%converged) error stop 'Estimation did not converge'
    print '(a,2f12.5)', 'True beta:      ',beta
    print '(a,2f12.5)', 'Estimated beta: ',fit%params
    print '(a,2f12.5)', 'True tau:       ',tau
    print '(a,2f12.5)', 'Estimated tau:  ',fit%tau
    print '(a,f12.5)', 'Log likelihood: ',fit%loglike
    pred=fit%predict(x(:1,:,:),available(:1,:),marginal_effects=.true.)
    print '(a,3f12.5)', 'Predicted probabilities, first choice set: ',pred%probabilities(1,:)
    print '(a,3f12.5)', 'Derivatives with respect to first utility: ',pred%utility_derivatives(1,:,1)
end program nested_logit_example
