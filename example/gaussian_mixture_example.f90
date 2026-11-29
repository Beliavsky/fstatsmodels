program gaussian_mixture_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gaussian_mixture_fit, gaussian_mixture_select, &
        gaussian_mixture_results, gaussian_mixture_selection, gmmix_success, mvnormal, mv_elliptical_distribution
    implicit none
    integer, parameter :: dp=real64,n=240,p=2
    real(dp) :: x(n,p),q(3,p),draws(5,p),cov(p,p)
    integer :: i,j,k,info,labels(5),ns
    integer, allocatable :: seed(:)
    type(gaussian_mixture_results) :: fit
    type(gaussian_mixture_selection) :: selection
    type(mv_elliptical_distribution) :: source

    ! Reproducible Gaussian data from three separated components.
    call random_seed(size=ns)
    allocate(seed(ns))
    seed=12345
    call random_seed(put=seed)
    cov=0.0_dp
    cov(1,1)=0.4_dp
    cov(2,2)=0.25_dp
    do j=0,2
        source=mvnormal([6.0_dp*j,2.0_dp*j],cov)
        call source%rvs(x(j*(n/3)+1:(j+1)*(n/3),:),info)
        if (info/=0) error stop 'data generation failed'
    end do
    selection=gaussian_mixture_select(x,[1,2,3,4],'diag','bic',n_init=5,seed=123)
    if (selection%status/=gmmix_success) error stop 'model selection failed'
    print '(a,i0)', 'Selected components: ',selection%selected
    print '(a)', 'Components         AIC         BIC'
    do i=1,size(selection%counts)
        print '(i10,2f12.3)',selection%counts(i),selection%aic(i),selection%bic(i)
    end do
    fit=gaussian_mixture_fit(x,selection%selected,'full',n_init=5,seed=123)
    if (.not. fit%converged) error stop 'EM did not converge'
    print '(a,f12.3)', 'Log likelihood: ',fit%loglike
    print '(a)', 'Component weight and mean:'
    do k=1,fit%ncomponents
        print '(i3,3f12.5)',k,fit%weights(k),fit%means(k,:)
    end do
    q(1,:)=[0.0_dp,0.0_dp]
    q(2,:)=[6.0_dp,2.0_dp]
    q(3,:)=[12.0_dp,4.0_dp]
    print '(a)', 'Predicted component labels:'
    print '(*(i4))',fit%predict(q)
    print '(a)', 'Posterior component probabilities:'
    do i=1,3
        print '(*(f12.5))',reshape(fit%predict_proba(q(i:i,:)),[fit%ncomponents])
    end do
    call fit%rvs(draws,info,labels)
    if (info/=gmmix_success) error stop 'sampling failed'
    print '(a)', 'Simulated labels and observations:'
    do i=1,size(labels)
        print '(i4,2f12.5)',labels(i),draws(i,:)
    end do
end program gaussian_mixture_example
