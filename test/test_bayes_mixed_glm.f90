program test_bayes_mixed_glm
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_bayes_mixed_glm, only: binomial_bayes_mixed_glm_fit, &
        poisson_bayes_mixed_glm_fit, bayes_mixed_glm_results
    implicit none
    integer, parameter :: dp=real64
    integer :: n,p,q,i,g,io,ifam
    integer, allocatable :: ident(:),ident2(:)
    real(dp), allocatable :: x(:,:),z(:,:),yb(:),yp(:),expected(:,:),expected_se(:,:), expected_ll(:)
    real(dp), allocatable :: pred(:),z2(:,:),two_ref(:)
    real(dp) :: two_ll
    type(bayes_mixed_glm_results) :: fit,bad
    open(newunit=io,file='test/data/bayes_mixed_glm_reference.dat',status='old',action='read')
    read(io,*) n,p,q
    allocate(x(n,p),z(n,q),yb(n),yp(n),ident(q),expected(p+1+q,2),expected_se(p+1+q,2),expected_ll(2))
    z=0.0_dp
    ident=0
    do i=1,n
        read(io,*) x(i,:),yb(i),yp(i),g
        z(i,g+1)=1.0_dp
    end do
    do ifam=1,2
        read(io,*) expected(:,ifam)
        read(io,*) expected_ll(ifam)
        read(io,*) expected_se(:,ifam)
    end do
    close(io)
    do ifam=1,2
        if (ifam==1) then
            fit=binomial_bayes_mixed_glm_fit(yb,x,z,ident,fe_p=2.0_dp,vcp_p=0.6_dp,max_iter=500, &
                tol=1.0e-7_dp)
        else
            fit=poisson_bayes_mixed_glm_fit(yp,x,z,ident,fe_p=2.0_dp,vcp_p=0.6_dp,max_iter=500, &
                tol=1.0e-7_dp)
        end if
        print '(a,i0,a,i0,a,l1,a,es12.4,a,es12.4)', 'family ',ifam,' status ',fit%status, &
            ' converged ',fit%converged,' gradient ',fit%gradient_norm, ' ll ',fit%logposterior
        if (allocated(fit%params)) then
            print '(a,20f10.5)','  params: ',fit%params
            print '(a,20f10.5)','  ref:    ',expected(:,ifam)
            print *, 'max diff ', maxval(abs(fit%params-expected(:,ifam)))
        end if
        if (fit%status/=0) error stop 'Bayesian mixed GLM fit did not converge'
        if (maxval(abs(fit%params-expected(:,ifam)))>2.0e-3_dp) error stop 'Bayesian mixed GLM MAP coefficients mismatch'
        if (abs(fit%logposterior-expected_ll(ifam))>1.0e-4_dp) error stop 'Bayesian mixed GLM log posterior mismatch'
        if (maxval(abs(fit%bse-expected_se(:,ifam)))>1.0e-3_dp) &
            error stop 'Bayesian GLMM Laplace standard error mismatch'
        pred=fit%predict(x,z,include_random=.true.)
        if (maxval(abs(pred-fit%fittedvalues))>1.0e-12_dp) error stop 'Conditional prediction mismatch'
    end do
    allocate(z2(n,2*q),ident2(2*q),two_ref(p+2+2*q))
    z2(:,1:q)=z
    do i=1,q
        z2(:,q+i)=z(:,i)*x(:,2)
    end do
    ident2(:q)=0
    ident2(q+1:)=1
    open(newunit=io,file='test/data/bayes_mixed_glm_two_classes_reference.dat',status='old',action='read')
    read(io,*) two_ref
    read(io,*) two_ll
    close(io)
    fit=poisson_bayes_mixed_glm_fit(yp,x,z2,ident2,fe_p=2.0_dp,vcp_p=0.6_dp, &
        max_iter=700,tol=1.0e-6_dp)
    if (fit%status/=0) then
        print *, trim(fit%message), fit%gradient_norm
        error stop 'Two-class Bayesian Poisson mixed GLM did not converge'
    end if
    if (maxval(abs(fit%params-two_ref))>1.0e-3_dp) error stop 'Two-class Poisson MAP mismatch'
    if (abs(fit%logposterior-two_ll)>1.0e-5_dp) error stop 'Two-class Poisson log posterior mismatch'
    print *, 'Two-class Poisson MAP log posterior ',fit%logposterior
    bad=binomial_bayes_mixed_glm_fit(yb,x,z,ident+2)
    if (bad%status==0) error stop 'Invalid variance classes accepted'
    print *, 'Bayesian binomial/Poisson mixed GLM reference tests PASSED'
end program test_bayes_mixed_glm
