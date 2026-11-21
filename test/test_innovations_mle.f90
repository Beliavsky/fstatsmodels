program test_innovations_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_innovations_exact, innovations_likelihood_results, &
        innovations_mle, innovations_mle_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u, i, ncase, n, p, q, d, k, failures, comparisons, mle_ok, improved
    real(dp), allocatable :: y(:), ar(:), ma(:), expected_u(:), expected_var(:), expected_params(:)
    real(dp) :: fixed_sigma, expected_llf, error, max_error, max_param, max_llf, ll_delta
    type(innovations_likelihood_results) :: actual
    type(innovations_mle_results) :: fitted

    failures=0
    comparisons=0
    max_error=0.0_dp
    max_llf=0.0_dp
    max_param=0.0_dp
    mle_ok=0
    improved=0
    open(newunit=u,file='test/fixtures/innovations_mle_exact_reference.dat',status='old',action='read')
    read(u,*) ncase
    do i=1,ncase
        read(u,*) n,p,q
        allocate(y(n),ar(p),ma(q),expected_u(n),expected_var(n))
        if (p>0) read(u,*) ar
        if (q>0) read(u,*) ma
        read(u,*) fixed_sigma, expected_llf
        read(u,*) y
        read(u,*) expected_u
        read(u,*) expected_var
        actual=arma_innovations_exact(y,ar,ma,sigma2=fixed_sigma)
        if (actual%status/=0) then
            print *, 'FAIL innovations case',i,trim(actual%message)
            failures=failures+1
        else
            error=maxval(abs(actual%innovations-expected_u))
            error=max(error,maxval(abs(actual%innovation_variance/fixed_sigma-expected_var)))
            error=max(error,abs(actual%llf-expected_llf))
            max_error=max(max_error,error)
            if (error>3.0e-9_dp) then
                print *, 'FAIL innovations values case',i,'error',error
                failures=failures+1
            end if
            comparisons=comparisons+2*n+1
        end if
        deallocate(y,ar,ma,expected_u,expected_var)
    end do
    close(u)
    print *, 'Exact Gaussian innovations reference cases:',ncase, &
        'numerical comparisons:',comparisons,'maximum absolute difference:',max_error

    open(newunit=u,file='test/fixtures/innovations_mle_fit_reference.dat',status='old',action='read')
    read(u,*) ncase
    do i=1,ncase
        read(u,*) n,p,q,d
        allocate(y(n),expected_params(p+q+1))
        read(u,*) y
        read(u,*) expected_params
        read(u,*) expected_llf
        fitted=innovations_mle(y,p,q,difference_order=d,max_iter=1100,tol=1.0e-8_dp)
        if (fitted%status/=0) then
            print *, 'FAIL MLE case',i,'p,q,d:',p,q,d,'status:',fitted%status,trim(fitted%message)
            failures=failures+1
        else
            error=0.0_dp
            if (p>0) error=max(error,maxval(abs(fitted%ar-expected_params(1:p))))
            if (q>0) error=max(error,maxval(abs(fitted%ma-expected_params(p+1:p+q))))
            error=max(error,abs(fitted%sigma2-expected_params(p+q+1)))
            ll_delta=abs(fitted%llf-expected_llf)
            max_param=max(max_param,error)
            max_llf=max(max_llf,ll_delta)
            if (fitted%llf<expected_llf-2.0e-3_dp .or. &
                (ll_delta<2.0e-3_dp .and. error>3.0e-2_dp)) then
                print *, 'FAIL MLE parameters case',i,'p,q,d:',p,q,d,'par',error,'ll',ll_delta
                failures=failures+1
            else
                mle_ok=mle_ok+1
                if (fitted%llf>expected_llf+2.0e-3_dp) improved=improved+1
            end if
            comparisons=comparisons+p+q+2
        end if
        deallocate(y,expected_params)
    end do
    close(u)
    print *, 'MLE reference cases:',ncase,'matched or improved:',mle_ok,'higher likelihood:',improved, &
        'max parameter difference:',max_param, &
        'max loglikelihood difference:',max_llf

    ! Invalid inputs and stationarity validation.
    actual=arma_innovations_exact([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1.15_dp],[0.0_dp])
    if (actual%status==0) failures=failures+1
    actual=arma_innovations_exact([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[0.5_dp],[0.0_dp],sigma2=-1.0_dp)
    if (actual%status==0) failures=failures+1
    fitted=innovations_mle([1.0_dp,2.0_dp,3.0_dp],1,1)
    if (fitted%status==0) failures=failures+1
    fitted=innovations_mle([(real(k,dp),k=1,16)],1,1,difference_order=3)
    if (fitted%status==0) failures=failures+1
    print *, 'Total numerical checks:',comparisons+4,'failures:',failures
    if (failures/=0) error stop 'innovations_mle reference tests failed'
end program test_innovations_mle
