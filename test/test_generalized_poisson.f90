program test_generalized_poisson
    !! Numeric comparison against Python statsmodels 0.14.6 GP-1/GP-2.
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : generalized_poisson_fit, generalized_poisson_results, &
        generalized_poisson_loglike_score, generalized_poisson_information, generalized_poisson_probabilities
    implicit none
    integer :: u,ncases,case_id,n,k,p,i,j,with_constant,hasoff,hasexp,dfm,dfr
    integer, allocatable :: y(:)
    real(dp), allocatable :: x(:,:),offs(:),expval(:),trial(:),trial_score(:),trial_info(:,:), &
        raw(:),bse(:),cov(:,:),expected_mu(:),expected_var(:),expected_prob(:,:), &
        score(:),information(:,:),prob(:,:),mu(:),vars(:),stats(:)
    real(dp) :: trial_ll,ll,nan
    type(generalized_poisson_results) :: fit,baseline
    logical :: valid
    integer :: checks=0
    real(dp) :: maxerr=0.0_dp
    character(len=1024) :: path
    path='test/fixtures/generalized_poisson_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    do case_id=1,ncases
        read(u,*) n,k,p,with_constant,hasoff,hasexp
        allocate(y(n),x(n,k),offs(n),expval(n),trial(k+1),trial_score(k+1),trial_info(k+1,k+1), &
            raw(k+1),bse(k+1),cov(k+1,k+1),expected_mu(n),expected_var(n), &
            expected_prob(n,7),stats(3))
        do i=1,n
            read(u,*) y(i),x(i,:),offs(i),expval(i)
        end do
        read(u,*) trial
        read(u,*) trial_ll
        read(u,*) trial_score
        do i=1,k+1
            read(u,*) trial_info(i,:)
        end do
        read(u,*) raw
        read(u,*) bse
        do i=1,k+1
            read(u,*) cov(i,:)
        end do
        read(u,*) expected_mu
        read(u,*) expected_var
        do i=1,n
            read(u,*) expected_prob(i,:)
        end do
        read(u,*) stats
        read(u,*) dfm,dfr
        call generalized_poisson_loglike_score(y,x,trial,ll,score,valid,p,offs,expval)
        if (.not.valid) error stop 'Trial likelihood rejected'
        call check(ll,trial_ll,'trial log likelihood',case_id,1.0e-9_dp)
        call check_vec(score,trial_score,'trial analytic gradient',case_id,2.0e-9_dp)
        call generalized_poisson_information(y,x,trial,information,valid,p,offs,expval)
        if (.not.valid) error stop 'Trial information rejected'
        call check_mat(information,trial_info,'trial analytic information',case_id,2.0e-9_dp)
        prob=generalized_poisson_probabilities(x,raw,[(i,i=0,6)],p,offs,expval,valid)
        if (.not.valid) error stop 'Probability matrix rejected'
        call check_mat(prob,expected_prob,'GP count probability mass',case_id,3.0e-9_dp)
        if (with_constant==1) then
            fit=generalized_poisson_fit(y,x(:,2:),p,offs,expval,add_intercept=.true.)
            if (.not.fit%inserted_intercept) error stop 'Intercept insertion not reported'
        else
            fit=generalized_poisson_fit(y,x,p,offs,expval)
        end if
        if (fit%status/=0) then
            print *, 'Case=',case_id,' p=',p,' status=',fit%status,trim(fit%message), &
                ' scaled score=',fit%gradient_inf_norm
            error stop 'Generalized Poisson fit failed'
        end if
        if (fit%nobs/=n.or.fit%n_exog/=k.or.fit%p/=p.or.fit%df_resid/=n-k-1.or.fit%df_model/=k) &
            error stop 'GP model metadata invalid'
        call check_vec(fit%params,raw,'MLE beta and raw alpha',case_id,4.0e-6_dp)
        call check_vec(fit%bse,bse,'MLE standard errors',case_id,4.0e-6_dp)
        call check_mat(fit%cov_params,cov,'MLE covariance',case_id,4.0e-6_dp)
        call check_vec(fit%fittedvalues,expected_mu,'fitted means',case_id,4.0e-6_dp)
        call check_vec(fit%fitted_variance,expected_var,'fitted variances',case_id,6.0e-6_dp)
        call check(fit%llf,stats(1),'max log likelihood',case_id,3.0e-8_dp)
        call check(fit%aic,stats(2),'AIC',case_id,3.0e-8_dp)
        call check(fit%bic,stats(3),'BIC',case_id,3.0e-8_dp)
        if (with_constant==1) then
            mu=fit%predict(x(:,2:),offs,expval,valid)
            vars=fit%variance(x(:,2:),offs,expval,valid)
            prob=fit%predict_prob(x(:,2:),[(i,i=0,6)],offs,expval,valid)
        else
            mu=fit%predict(x,offs,expval,valid)
            vars=fit%variance(x,offs,expval,valid)
            prob=fit%predict_prob(x,[(i,i=0,6)],offs,expval,valid)
        end if
        if (.not.valid) error stop 'Fitted prediction failed'
        call check_vec(mu,expected_mu,'predict() means',case_id,4.0e-6_dp)
        call check_vec(vars,expected_var,'variance()',case_id,6.0e-6_dp)
        call check_mat(prob,expected_prob,'predict_prob()',case_id,6.0e-6_dp)
        if (with_constant==1) then
            mu=fit%predict(x(1:1,2:),offs(1:1),expval(1:1),valid)
            if (.not.valid) error stop 'Single-row intercept prediction failure'
            call check(mu(1),expected_mu(1),'single-row prediction',case_id,4.0e-6_dp)
        end if
        if (case_id==1) then
            baseline=generalized_poisson_fit(y,x,p,offset=offs+log(expval))
            if (baseline%status/=0) error stop 'Equivalent exposure/log offset model failed'
            call check_vec(baseline%params,fit%params,'Exposure/log offset parity',case_id,1.0e-8_dp)
            baseline=generalized_poisson_fit(y,x,p,offs,expval,start_params=raw)
            if (baseline%status/=0) error stop 'Starting from fitted coefficients failed'
            call check_vec(baseline%params,raw,'Explicit starting values',case_id,4.0e-6_dp)
            baseline=generalized_poisson_fit(y,x,p,offs,expval,start_params=fit%params,max_iter=1)
            if (baseline%status/=0) error stop 'Converged initial value incorrectly rejected'
        end if
        deallocate(y,x,offs,expval,trial,trial_score,trial_info,raw,bse,cov,expected_mu, &
            expected_var,expected_prob,stats,score,information,prob,mu,vars)
    end do
    close(u)
    ! The GP family also permits negative alpha when both likelihood
    ! scale arguments remain positive; check this underdispersed region.
    open(newunit=u,file='test/fixtures/generalized_poisson_underdispersion.dat',status='old',action='read')
    read(u,*) ncases
    do case_id=1,ncases
        read(u,*) n,k,p
        allocate(y(n),x(n,k),offs(n),expval(n),raw(k+1),trial_score(k+1), &
            trial_info(k+1,k+1),expected_prob(n,6))
        do i=1,n
            read(u,*) y(i),x(i,:),offs(i),expval(i)
        end do
        read(u,*) raw
        read(u,*) trial_ll
        read(u,*) trial_score
        do i=1,k+1
            read(u,*) trial_info(i,:)
        end do
        do i=1,n
            read(u,*) expected_prob(i,:)
        end do
        call generalized_poisson_loglike_score(y,x,raw,ll,score,valid,p,offs,expval)
        if (.not.valid) error stop 'Valid underdispersion likelihood rejected'
        call check(ll,trial_ll,'underdispersed likelihood',case_id,1.0e-10_dp)
        call check_vec(score,trial_score,'underdispersed score',case_id,1.0e-9_dp)
        call generalized_poisson_information(y,x,raw,information,valid,p,offs,expval)
        if (.not.valid) error stop 'Valid underdispersion information rejected'
        call check_mat(information,trial_info,'underdispersed Hessian',case_id,1.0e-9_dp)
        prob=generalized_poisson_probabilities(x,raw,[(i,i=0,5)],p,offs,expval,valid)
        if (.not.valid) error stop 'Valid underdispersion PMF rejected'
        call check_mat(prob,expected_prob,'underdispersed PMF',case_id,1.0e-10_dp)
        deallocate(y,x,offs,expval,raw,trial_score,trial_info,expected_prob,score,information,prob)
    end do
    close(u)
    allocate(y(16),x(16,2),offs(16),expval(16))
    do i=1,16
        x(i,1)=1.0_dp
        x(i,2)=real(i-8,dp)/8.0_dp
        y(i)=mod(i*7,6)
    end do
    offs=0.0_dp
    expval=1.0_dp
    baseline=generalized_poisson_fit(y,x,p=3)
    if (baseline%status==0) error stop 'Invalid GP parameterization accepted'
    baseline=generalized_poisson_fit(y,x,max_iter=0)
    if (baseline%status==0) error stop 'Invalid iteration limit accepted'
    baseline=generalized_poisson_fit(y,x,tol=-1.0_dp)
    if (baseline%status==0) error stop 'Invalid optimizer tolerance accepted'
    baseline=generalized_poisson_fit(y,x,start_params=[0.0_dp,0.0_dp])
    if (baseline%status==0) error stop 'Invalid start vector length accepted'
    baseline=generalized_poisson_fit(y,x,exposure=expval(:15))
    if (baseline%status==0) error stop 'Short exposure accepted'
    expval(2)=0.0_dp
    baseline=generalized_poisson_fit(y,x,exposure=expval)
    if (baseline%status==0) error stop 'Zero exposure accepted'
    expval=1.0_dp
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    offs(1)=nan
    baseline=generalized_poisson_fit(y,x,offset=offs)
    if (baseline%status==0) error stop 'NaN offset accepted'
    offs=0.0_dp
    baseline=generalized_poisson_fit(y,spread(x(:,1),2,2))
    if (baseline%status==0) error stop 'Rank deficient design accepted'
    y(1)=-1
    baseline=generalized_poisson_fit(y,x)
    if (baseline%status==0) error stop 'Negative count accepted'
    y(1)=0
    call generalized_poisson_loglike_score(y,x,[0.7_dp,0.1_dp,-4.0_dp],ll,score,valid)
    if (valid) error stop 'Invalid negative-alpha scale accepted'
    print '(a,i0,a,i0,a,es13.5)', 'PASS generalized Poisson datasets=',32+ncases, &
        ', comparisons=',checks,', maximum scaled discrepancy=',maxerr
contains
    subroutine check(actual,expected,label,num,tol)
        real(dp), intent(in) :: actual                  !! Fortran result
        real(dp), intent(in) :: expected                !! statsmodels reference
        character(len=*), intent(in) :: label           !! Compared quantity
        integer, intent(in) :: num                      !! Dataset index
        real(dp), intent(in) :: tol                      !! Scaled tolerance
        real(dp) :: error
        checks=checks+1
        if (.not.ieee_is_finite(actual).or..not.ieee_is_finite(expected)) then
            print *, 'Nonfinite ',trim(label),' case',num,actual,expected
            error stop 'GP result nonfinite'
        end if
        error=abs(actual-expected)/max(1.0_dp,abs(actual),abs(expected))
        maxerr=max(maxerr,error)
        if (error>tol) then
            print *, 'Mismatch ',trim(label),' case',num,' actual=',actual,' expected=',expected, &
                ' error=',error,' tolerance=',tol
            error stop 'GP reference mismatch'
        end if
    end subroutine check
    subroutine check_vec(actual,expected,label,num,tol)
        real(dp), intent(in) :: actual(:)              !! Fortran array
        real(dp), intent(in) :: expected(:)            !! Reference array
        character(len=*), intent(in) :: label          !! Compared quantity
        integer, intent(in) :: num                     !! Dataset index
        real(dp), intent(in) :: tol                     !! Scaled tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'GP vector shapes differ'
        do j=1,size(actual)
            call check(actual(j),expected(j),label,num,tol)
        end do
    end subroutine check_vec
    subroutine check_mat(actual,expected,label,num,tol)
        real(dp), intent(in) :: actual(:,:)            !! Fortran matrix
        real(dp), intent(in) :: expected(:,:)          !! Reference matrix
        character(len=*), intent(in) :: label          !! Compared quantity
        integer, intent(in) :: num                     !! Dataset index
        real(dp), intent(in) :: tol                     !! Scaled tolerance
        integer :: j
        if (any(shape(actual)/=shape(expected))) error stop 'GP matrix shapes differ'
        do j=1,size(actual,2)
            call check_vec(actual(:,j),expected(:,j),label,num,tol)
        end do
    end subroutine check_mat
end program test_generalized_poisson
