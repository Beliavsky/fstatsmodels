! SPDX-License-Identifier: MIT
program test_truncated_generalized_poisson
    !! Independently generated GP-1/GP-2 truncated likelihood, gradient,
    !! observed Hessian, fitted MLE and probability/moment comparisons.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : truncated_generalized_poisson_fit, truncated_generalized_poisson_results, &
        truncated_generalized_poisson_loglike_score, truncated_generalized_poisson_information, &
        truncated_generalized_poisson_probabilities
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,case_id,n,k,p,t,addit,hasoff,hasexp,i,j,dfm,dfr,checks
    integer, allocatable :: y(:),counts(:)
    real(dp), allocatable :: x(:,:),off(:),expos(:),trial(:),refscore(:),refinfo(:,:), &
        reftheta(:),refbse(:),refcov(:,:),refmean(:),refmain(:),refvar(:),refprob(:,:), &
        score(:),info(:,:),probs(:,:),means(:),variances(:),base(:)
    real(dp) :: llref,ll,stats(3),maxerr
    logical :: valid
    type(truncated_generalized_poisson_results) :: fit,other
    character(len=512) :: fixture

    fixture='test/fixtures/truncated_generalized_poisson_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0;maxerr=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,p,t,addit,hasoff,hasexp
        allocate(y(n),x(n,k),off(n),expos(n),trial(k+1),refscore(k+1),refinfo(k+1,k+1), &
            reftheta(k+1),refbse(k+1),refcov(k+1,k+1),refmean(n),refmain(n),refvar(n), &
            refprob(n,t+7),counts(t+7))
        do i=1,n
            read(u,*) y(i),x(i,:),off(i),expos(i)
        end do
        read(u,*) trial
        read(u,*) llref
        read(u,*) refscore
        do i=1,k+1
            read(u,*) refinfo(i,:)
        end do
        read(u,*) reftheta
        read(u,*) refbse
        do i=1,k+1
            read(u,*) refcov(i,:)
        end do
        read(u,*) refmean
        read(u,*) refmain
        read(u,*) refvar
        do i=1,n
            read(u,*) refprob(i,:)
        end do
        read(u,*) stats
        read(u,*) dfm,dfr
        counts=[(i-1,i=1,t+7)]
        call truncated_generalized_poisson_loglike_score(y,x,trial,ll,score,valid,p,t,off,expos)
        if (.not.valid) error stop 'Trial GP truncated log likelihood invalid'
        call check(ll,llref,'trial conditional log likelihood',case_id,1.0e-9_dp)
        call check_vec(score,refscore,'trial score',case_id,3.0e-8_dp)
        call truncated_generalized_poisson_information(y,x,trial,info,valid,p,t,off,expos)
        if (.not.valid) error stop 'Trial information invalid'
        call check_mat(info,refinfo,'trial observed information',case_id,3.0e-7_dp)
        probs=truncated_generalized_poisson_probabilities(x,reftheta,counts,p,t,off,expos,valid)
        if (.not.valid) error stop 'Truncated probabilities invalid'
        call check_mat(probs,refprob,'conditional probability masses',case_id,2.0e-9_dp)
        if (any(probs(:,1:t+1)/=0.0_dp)) error stop 'Probability nonzero in excluded region'
        if (addit==1) then
            fit=truncated_generalized_poisson_fit(y,x(:,2:),p=p,truncation=t,offset=off,exposure=expos, &
                add_intercept=.true.)
            if (.not.fit%inserted_intercept) error stop 'Intercept should have been inserted'
        else
            fit=truncated_generalized_poisson_fit(y,x,p=p,truncation=t,offset=off,exposure=expos)
        end if
        if (fit%status/=0) then
            print *, 'Case:',case_id,' p=',p,' t=',t,' status=',fit%status,trim(fit%message), &
                ' scaled gradient=',fit%gradient_inf_norm
            error stop 'Truncated GP fit failed'
        end if
        if (fit%nobs/=n.or.fit%n_exog/=k.or.fit%p/=p.or.fit%truncation/=t.or. &
            fit%df_model/=dfm.or.fit%df_resid/=dfr) error stop 'Invalid model metadata'
        call check_vec(fit%params,reftheta,'MLE parameters',case_id,1.0e-4_dp)
        call check_vec(fit%bse,refbse,'MLE standard errors',case_id,2.0e-4_dp)
        call check_mat(fit%cov_params,refcov,'MLE covariance',case_id,2.0e-4_dp)
        call check_vec(fit%fittedvalues,refmean,'fitted truncated means',case_id,1.0e-4_dp)
        call check_vec(fit%main_mean,refmain,'fitted base means',case_id,1.0e-4_dp)
        call check_vec(fit%variance_trunc,refvar,'fitted truncated variances',case_id,2.0e-4_dp)
        call check(fit%llf,stats(1),'max log likelihood',case_id,2.0e-6_dp)
        call check(fit%aic,stats(2),'AIC',case_id,2.0e-6_dp)
        call check(fit%bic,stats(3),'BIC',case_id,2.0e-6_dp)
        if (addit==1) then
            means=fit%predict(x(:,2:),off,expos,valid)
            variances=fit%variance(x(:,2:),off,expos,valid)
            base=fit%predict_base(x(:,2:),off,expos,valid)
            probs=fit%predict_prob(x(:,2:),counts,off,expos,valid)
        else
            means=fit%predict(x,off,expos,valid)
            variances=fit%variance(x,off,expos,valid)
            base=fit%predict_base(x,off,expos,valid)
            probs=fit%predict_prob(x,counts,off,expos,valid)
        end if
        if (.not.valid) error stop 'Invalid GP predictions'
        call check_vec(means,refmean,'predict() truncated mean',case_id,1.0e-4_dp)
        call check_vec(variances,refvar,'variance() conditional',case_id,2.0e-4_dp)
        call check_vec(base,refmain,'predict_base() untruncated',case_id,1.0e-4_dp)
        call check_mat(probs,refprob,'predict_prob() conditional',case_id,1.0e-4_dp)
        if (addit==1) then
            means=fit%predict(x(1:1,2:),off(1:1),expos(1:1),valid)
            if (.not.valid) error stop 'Single-row intercept prediction rejected'
            call check(means(1),refmean(1),'single-row prediction',case_id,1.0e-4_dp)
        end if
        if (case_id==1) then
            other=truncated_generalized_poisson_fit(y,x,p=p,truncation=t,offset=off+log(expos))
            if (other%status/=0) error stop 'Offset-exposure equivalent fit failed'
            call check_vec(other%params,fit%params,'exposure parity',case_id,5.0e-8_dp)
            other=truncated_generalized_poisson_fit(y,x,p=p,truncation=t, &
                offset=off,exposure=expos,start_params=reftheta)
            if (other%status/=0) error stop 'Starting from reference solution failed'
            call check_vec(other%params,reftheta,'start_params parity',case_id,1.0e-4_dp)
        end if
        deallocate(y,x,off,expos,trial,refscore,refinfo,reftheta,refbse,refcov,refmean, &
            refmain,refvar,refprob,counts,score,info,probs,means,variances,base)
    end do
    close(u)
    ! Negative and invalid inputs must not produce silent successful fits.
    allocate(y(15),x(15,2),off(15),expos(15),trial(3))
    x(:,1)=1.0_dp;off=0.0_dp;expos=1.0_dp
    do i=1,15
        x(i,2)=real(i-8,dp)/7.0_dp
        y(i)=1+mod(2*i,5)
    end do
    other=truncated_generalized_poisson_fit(y,x,max_iter=0)
    if (other%status==0) error stop 'Invalid max_iter accepted'
    other=truncated_generalized_poisson_fit(y,x,p=3)
    if (other%status==0) error stop 'Invalid GP parameterization accepted'
    other=truncated_generalized_poisson_fit(y,x,truncation=4)
    if (other%status==0) error stop 'Responses not exceeding truncation accepted'
    other=truncated_generalized_poisson_fit(y,x,exposure=-expos)
    if (other%status==0) error stop 'Negative exposures accepted'
    trial=[1.0_dp,0.0_dp,-2.0_dp]
    call truncated_generalized_poisson_loglike_score(y,x,trial,ll,score,valid)
    if (valid) error stop 'Invalid dispersion accepted'
    print '(a,i0,a,i0,a,es11.3)', 'PASS truncated GP numerical reference cases=',ncases, &
        ' comparisons=',checks,' max scaled error=',maxerr
contains
    subroutine check(a,b,name,case_id,tolerance)
        real(dp), intent(in) :: a,b,tolerance
        character(len=*), intent(in) :: name
        integer, intent(in) :: case_id
        real(dp) :: err
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) then
            print *, trim(name),' nonfinite, case=',case_id
            error stop 'Nonfinite comparison'
        end if
        err=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        maxerr=max(maxerr,err)
        checks=checks+1
        if (err>tolerance) then
            print *, trim(name),' case=',case_id,' got=',a,' ref=',b,' discrepancy=',err, &
                ' tolerance=',tolerance
            error stop 'Numerical mismatch'
        end if
    end subroutine check
    subroutine check_vec(a,b,name,case_id,tolerance)
        real(dp), intent(in) :: a(:),b(:),tolerance
        character(len=*), intent(in) :: name
        integer, intent(in) :: case_id
        integer :: h
        if (size(a)/=size(b)) error stop 'Vector dimensions disagree'
        do h=1,size(a)
            call check(a(h),b(h),name,case_id,tolerance)
        end do
    end subroutine check_vec
    subroutine check_mat(a,b,name,case_id,tolerance)
        real(dp), intent(in) :: a(:,:),b(:,:),tolerance
        character(len=*), intent(in) :: name
        integer, intent(in) :: case_id
        integer :: r
        if (any(shape(a)/=shape(b))) error stop 'Matrix dimensions disagree'
        do r=1,size(a,1)
            call check_vec(a(r,:),b(r,:),name,case_id,tolerance)
        end do
    end subroutine check_mat
end program test_truncated_generalized_poisson
