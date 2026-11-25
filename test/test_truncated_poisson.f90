! SPDX-License-Identifier: MIT
! Numerical comparisons against statsmodels 0.14.6 TruncatedLFPoisson.
program test_truncated_poisson
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : truncated_poisson_fit, truncated_poisson_results, &
        truncated_poisson_loglike_score, truncated_poisson_information, truncated_poisson_probabilities
    implicit none
    integer, parameter :: dp=real64
    type(truncated_poisson_results) :: fit,bad
    integer, allocatable :: y(:), counts(:)
    real(dp), allocatable :: x(:,:),offs(:),expos(:),trial(:),score_ref(:),information_ref(:,:), &
        beta_ref(:),bse_ref(:),cov_ref(:,:),mean_ref(:),main_ref(:),var_ref(:),prob_ref(:,:), &
        score(:),info(:,:),probs(:,:),mean(:),vars(:),main(:)
    integer :: u,case_id,ncases,n,k,t,add_it,has_offset,has_exposure,i,dfm,dfr,checks
    real(dp) :: lltrial,ll,stats(3),maxerr,nan
    logical :: valid
    character(len=512) :: fixture

    fixture='test/fixtures/truncated_poisson_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0;maxerr=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,t,add_it,has_offset,has_exposure
        allocate(y(n),x(n,k),offs(n),expos(n),trial(k),score_ref(k),information_ref(k,k), &
            beta_ref(k),bse_ref(k),cov_ref(k,k),mean_ref(n),main_ref(n),var_ref(n), &
            prob_ref(n,t+6),counts(t+6))
        do i=1,n
            read(u,*) y(i),x(i,:),offs(i),expos(i)
        end do
        read(u,*) trial
        read(u,*) lltrial
        read(u,*) score_ref
        do i=1,k
            read(u,*) information_ref(i,:)
        end do
        read(u,*) beta_ref
        read(u,*) bse_ref
        do i=1,k
            read(u,*) cov_ref(i,:)
        end do
        read(u,*) mean_ref
        read(u,*) main_ref
        read(u,*) var_ref
        do i=1,n
            read(u,*) prob_ref(i,:)
        end do
        read(u,*) stats
        read(u,*) dfm,dfr
        counts=[(i-1,i=1,t+6)]
        call truncated_poisson_loglike_score(y,x,trial,ll,score,valid,truncation=t,offset=offs,exposure=expos)
        if (.not.valid) error stop 'Truncated Poisson trial likelihood rejected'
        call check(ll,lltrial,'trial log likelihood',case_id,1.0e-9_dp)
        call check_vec(score,score_ref,'trial score',case_id,1.0e-9_dp)
        call truncated_poisson_information(x,trial,info,valid,truncation=t,offset=offs,exposure=expos)
        if (.not.valid) error stop 'Truncated Poisson information evaluation rejected'
        call check_mat(info,information_ref,'analytic Fisher information',case_id,1.0e-8_dp)
        probs=truncated_poisson_probabilities(x,trial,counts,t,offs,expos,valid)
        if (.not.valid) error stop 'Truncated Poisson trial PMF rejected'
        if (any(probs(:,1:t+1)/=0.0_dp)) error stop 'Positive probability below truncation'
        if (add_it==1) then
            fit=truncated_poisson_fit(y,x(:,2:),truncation=t,offset=offs,exposure=expos, &
                add_intercept=.true.)
            if (.not.fit%inserted_intercept) error stop 'Truncated Poisson intercept insertion failed'
        else
            fit=truncated_poisson_fit(y,x,truncation=t,offset=offs,exposure=expos)
        end if
        if (fit%status/=0) then
            print *, 'Truncated Poisson case',case_id,' failed: ',trim(fit%message), &
                ' gradient norm',fit%gradient_inf_norm
            error stop 'Truncated Poisson fitting failed'
        end if
        if (fit%df_model/=dfm.or.fit%df_resid/=dfr.or.fit%nobs/=n.or.fit%n_exog/=k.or.fit%truncation/=t) &
            error stop 'Incorrect truncated Poisson model metadata'
        call check_vec(fit%params,beta_ref,'MLE coefficients',case_id,5.0e-7_dp)
        call check_vec(fit%bse,bse_ref,'MLE standard errors',case_id,5.0e-7_dp)
        call check_mat(fit%cov_params,cov_ref,'MLE covariance',case_id,5.0e-7_dp)
        call check_vec(fit%fittedvalues,mean_ref,'conditional expected counts',case_id,5.0e-7_dp)
        call check_vec(fit%main_mean,main_ref,'base Poisson means',case_id,5.0e-7_dp)
        call check(fit%llf,stats(1),'fitted log likelihood',case_id,1.0e-8_dp)
        call check(fit%aic,stats(2),'AIC',case_id,1.0e-8_dp)
        call check(fit%bic,stats(3),'BIC',case_id,1.0e-8_dp)
        if (add_it==1) then
            mean=fit%predict(x(:,2:),offs,expos,valid)
            main=fit%predict_main(x(:,2:),offs,expos,valid)
            vars=fit%variance(x(:,2:),offs,expos,valid)
            probs=fit%predict_prob(x(:,2:),counts,offs,expos,valid)
        else
            mean=fit%predict(x,offs,expos,valid)
            main=fit%predict_main(x,offs,expos,valid)
            vars=fit%variance(x,offs,expos,valid)
            probs=fit%predict_prob(x,counts,offs,expos,valid)
        end if
        if (.not.valid) error stop 'Truncated Poisson prediction failed'
        call check_vec(mean,mean_ref,'new-data conditional mean',case_id,5.0e-7_dp)
        call check_vec(main,main_ref,'new-data base mean',case_id,5.0e-7_dp)
        call check_vec(vars,var_ref,'conditional variance',case_id,5.0e-7_dp)
        call check_mat(probs,prob_ref,'conditional probability mass',case_id,5.0e-7_dp)
        if (add_it==1) then
            mean=fit%predict(x(1:1,2:),offs(1:1),expos(1:1),valid)
            if (.not.valid) error stop 'Single-row prediction failed with inserted intercept'
            call check(mean(1),mean_ref(1),'single-row prediction',case_id,5.0e-7_dp)
        end if
        if (case_id==1) then
            ! Exposure is an *additive log offset*; test the two Fortran APIs
            ! against each other, independent of Python's exposure handling.
            bad=truncated_poisson_fit(y,x,truncation=t,offset=offs+log(expos))
            if (bad%status/=0) error stop 'Equivalent log exposure offset failed'
            call check_vec(bad%params,fit%params,'exposure/log-offset equivalence',case_id,5.0e-8_dp)
            call check(bad%llf,fit%llf,'exposure/log-offset likelihood',case_id,5.0e-9_dp)
            bad=truncated_poisson_fit(y,x,truncation=t,offset=offs,exposure=expos,start_params=beta_ref)
            if (bad%status/=0) error stop 'Start_params failed'
            call check_vec(bad%params,beta_ref,'starting from fitted parameters',case_id,5.0e-7_dp)
        end if
        deallocate(y,x,offs,expos,trial,score_ref,information_ref,beta_ref,bse_ref,cov_ref, &
            mean_ref,main_ref,var_ref,prob_ref,counts,score,info,probs,mean,vars,main)
    end do
    close(u)
    allocate(y(12),x(12,2),expos(12))
    do i=1,12
        y(i)=mod(7*i,5)+1
        x(i,1)=1.0_dp
        x(i,2)=real(i-6,dp)/5.0_dp
    end do
    expos=1.0_dp
    bad=truncated_poisson_fit(y,x,max_iter=0)
    if (bad%status==0) error stop 'Invalid max_iter was accepted'
    bad=truncated_poisson_fit(y,x,tol=0.0_dp)
    if (bad%status==0) error stop 'Invalid tolerance was accepted'
    bad=truncated_poisson_fit(y,x,truncation=-1)
    if (bad%status==0) error stop 'Negative truncation was accepted'
    bad=truncated_poisson_fit(y,x,truncation=2)
    if (bad%status==0) error stop 'Observed count within truncation was accepted'
    bad=truncated_poisson_fit(y,x,start_params=[1.0_dp])
    if (bad%status==0) error stop 'Wrong-sized starting parameters were accepted'
    bad=truncated_poisson_fit(y,spread(x(:,1),dim=2,ncopies=2))
    if (bad%status==0) error stop 'Rank-deficient design was accepted'
    expos(1)=-1.0_dp
    bad=truncated_poisson_fit(y,x,exposure=expos)
    if (bad%status==0) error stop 'Negative exposure was accepted'
    expos=1.0_dp
    bad=truncated_poisson_fit(y,x,exposure=expos(1:11))
    if (bad%status==0) error stop 'Wrong-sized exposure accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    expos(1)=nan
    bad=truncated_poisson_fit(y,x,exposure=expos)
    if (bad%status==0) error stop 'NaN exposure accepted'
    expos=1.0_dp
    x(2,2)=nan
    bad=truncated_poisson_fit(y,x)
    if (bad%status==0) error stop 'NaN design was accepted'
    print '(a,i0,a,i0,a,es13.5)', 'PASS truncated Poisson reference datasets=',ncases, &
        ', numerical comparisons=',checks,', largest scaled discrepancy=',maxerr
contains
    subroutine check(a,b,label,num,tol)
        real(dp), intent(in) :: a                  !! Fortran calculation
        real(dp), intent(in) :: b                  !! Python reference
        character(len=*), intent(in) :: label     !! Diagnostic comparison label
        integer, intent(in) :: num                !! Test dataset number
        real(dp), intent(in) :: tol                !! Maximum scaled discrepancy
        real(dp) :: err
        checks=checks+1
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) then
            print *, 'Nonfinite comparison',trim(label),num,a,b
            error stop 'Nonfinite truncated Poisson output'
        end if
        err=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        maxerr=max(maxerr,err)
        if (err>tol) then
            print *, 'Mismatch',trim(label),'case',num,'actual',a,'expected',b,'difference',err,'tol',tol
            error stop 'Truncated Poisson reference test mismatch'
        end if
    end subroutine check
    subroutine check_vec(a,b,label,num,tol)
        real(dp), intent(in) :: a(:)                  !! Fortran vector
        real(dp), intent(in) :: b(:)                  !! Reference vector
        character(len=*), intent(in) :: label       !! Diagnostic label
        integer, intent(in) :: num                  !! Test dataset
        real(dp), intent(in) :: tol                  !! Allowed scaled discrepancy
        integer :: j
        if (size(a)/=size(b)) error stop 'Truncated Poisson vector shape mismatch'
        do j=1,size(a)
            call check(a(j),b(j),label,num,tol)
        end do
    end subroutine check_vec
    subroutine check_mat(a,b,label,num,tol)
        real(dp), intent(in) :: a(:,:)              !! Fortran matrix
        real(dp), intent(in) :: b(:,:)              !! Reference matrix
        character(len=*), intent(in) :: label       !! Diagnostic label
        integer, intent(in) :: num                  !! Test dataset
        real(dp), intent(in) :: tol                  !! Allowed scaled discrepancy
        integer :: r,c
        if (any(shape(a)/=shape(b))) error stop 'Truncated Poisson matrix shape mismatch'
        do r=1,size(a,1)
            do c=1,size(a,2)
                call check(a(r,c),b(r,c),label,num,tol)
            end do
        end do
    end subroutine check_mat
end program test_truncated_poisson
