! SPDX-License-Identifier: MIT
! TruncatedLFNegativeBinomialP p=1 and p=2: independent scipy/statsmodels fixtures.
program test_truncated_negbin
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_truncated_negbin, only : truncated_negbin_fit, truncated_negbin_results, &
        truncated_negbin_loglike_score, truncated_negbin_information, truncated_negbin_probabilities
    implicit none
    integer, parameter :: dp=real64
    type(truncated_negbin_results) :: fit,bad
    integer, allocatable :: y(:),counts(:)
    real(dp), allocatable :: x(:,:),offs(:),expos(:),trial(:),score_ref(:),info_ref(:,:), &
        beta_ref(:),bse_ref(:),cov_ref(:,:),mean_ref(:),main_ref(:),var_ref(:),prob_ref(:,:), &
        score(:),info(:,:),probs(:,:),means(:),variances(:),base(:)
    integer :: u,case_id,ncases,n,k,p,t,add_it,has_offset,has_exposure,i,dfm,dfr,checks
    real(dp) :: lltrial,ll,stats(3),maxerr,nan
    logical :: valid
    character(len=512) :: fixture

    fixture='test/fixtures/truncated_negbin_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0;maxerr=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,p,t,add_it,has_offset,has_exposure
        allocate(y(n),x(n,k),offs(n),expos(n),trial(k+1),score_ref(k+1),info_ref(k+1,k+1), &
            beta_ref(k+1),bse_ref(k+1),cov_ref(k+1,k+1),mean_ref(n),main_ref(n),var_ref(n), &
            prob_ref(n,t+7),counts(t+7))
        do i=1,n
            read(u,*) y(i),x(i,:),offs(i),expos(i)
        end do
        read(u,*) trial
        read(u,*) lltrial
        read(u,*) score_ref
        do i=1,k+1
            read(u,*) info_ref(i,:)
        end do
        read(u,*) beta_ref
        read(u,*) bse_ref
        do i=1,k+1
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
        counts=[(i-1,i=1,t+7)]
        call truncated_negbin_loglike_score(y,x,trial,ll,score,valid,p=p,truncation=t,offset=offs,exposure=expos)
        if (.not.valid) error stop 'NB-P trial likelihood rejected'
        call check(ll,lltrial,'trial log likelihood',case_id,1.0e-8_dp)
        call check_vec(score,score_ref,'trial score',case_id,1.0e-7_dp)
        call truncated_negbin_information(y,x,trial,info,valid,p=p,truncation=t,offset=offs,exposure=expos)
        if (.not.valid) error stop 'NB-P observed information rejected'
        call check_mat(info,info_ref,'trial observed information',case_id,2.0e-5_dp)
        probs=truncated_negbin_probabilities(x,trial,counts,p,t,offs,expos,valid)
        if (.not.valid) error stop 'NB-P probability evaluation failed'
        if (any(probs(:,1:t+1)/=0.0_dp)) error stop 'Nonzero NB-P probability in truncated region'
        if (add_it==1) then
            fit=truncated_negbin_fit(y,x(:,2:),p=p,truncation=t,offset=offs,exposure=expos, &
                add_intercept=.true.)
            if (.not.fit%inserted_intercept) error stop 'NB-P inserted intercept not recorded'
        else
            fit=truncated_negbin_fit(y,x,p=p,truncation=t,offset=offs,exposure=expos)
        end if
        if (fit%status/=0) then
            print *, 'NB-P case',case_id,' failed: ',trim(fit%message), &
                ' scaled gradient',fit%gradient_inf_norm
            error stop 'NB-P fit failed'
        end if
        if (fit%p/=p.or.fit%truncation/=t.or.fit%nobs/=n.or.fit%n_exog/=k.or. &
            fit%df_model/=dfm.or.fit%df_resid/=dfr) error stop 'NB-P model metadata incorrect'
        call check_vec(fit%params,beta_ref,'MLE parameters',case_id,1.0e-4_dp)
        call check_vec(fit%bse,bse_ref,'MLE bse',case_id,1.0e-4_dp)
        call check_mat(fit%cov_params,cov_ref,'MLE covariance',case_id,2.0e-4_dp)
        call check_vec(fit%fittedvalues,mean_ref,'truncated means',case_id,1.0e-4_dp)
        call check_vec(fit%main_mean,main_ref,'base means',case_id,1.0e-4_dp)
        call check_vec(fit%variance_trunc,var_ref,'conditional variances',case_id,2.0e-4_dp)
        call check(fit%llf,stats(1),'fitted likelihood',case_id,1.0e-7_dp)
        call check(fit%aic,stats(2),'AIC',case_id,1.0e-7_dp)
        call check(fit%bic,stats(3),'BIC',case_id,1.0e-7_dp)
        if (add_it==1) then
            means=fit%predict(x(:,2:),offs,expos,valid)
            base=fit%predict_main(x(:,2:),offs,expos,valid)
            variances=fit%variance(x(:,2:),offs,expos,valid)
            probs=fit%predict_prob(x(:,2:),counts,offs,expos,valid)
        else
            means=fit%predict(x,offs,expos,valid)
            base=fit%predict_main(x,offs,expos,valid)
            variances=fit%variance(x,offs,expos,valid)
            probs=fit%predict_prob(x,counts,offs,expos,valid)
        end if
        if (.not.valid) error stop 'NB-P prediction failed'
        call check_vec(means,mean_ref,'conditional mean predictions',case_id,1.0e-4_dp)
        call check_vec(base,main_ref,'base mean predictions',case_id,1.0e-4_dp)
        call check_vec(variances,var_ref,'conditional variance predictions',case_id,2.0e-4_dp)
        call check_mat(probs,prob_ref,'conditional PMF predictions',case_id,1.0e-4_dp)
        if (add_it==1) then
            means=fit%predict(x(1:1,2:),offs(1:1),expos(1:1),valid)
            if (.not.valid) error stop 'NB-P single-row intercept prediction rejected'
            call check(means(1),mean_ref(1),'single observation prediction',case_id,1.0e-4_dp)
        end if
        if (case_id==1) then
            bad=truncated_negbin_fit(y,x,p=p,truncation=t,offset=offs+log(expos))
            if (bad%status/=0) error stop 'Equivalent NB-P log offset fit failed'
            call check_vec(bad%params,fit%params,'exposure/log-offset equivalence',case_id,2.0e-8_dp)
            bad=truncated_negbin_fit(y,x,p=p,truncation=t,offset=offs,exposure=expos, &
                start_params=beta_ref)
            if (bad%status/=0) error stop 'Start at fitted parameters failed'
            call check_vec(bad%params,beta_ref,'explicit starting parameters',case_id,1.0e-4_dp)
        end if
        deallocate(y,x,offs,expos,trial,score_ref,info_ref,beta_ref,bse_ref,cov_ref, &
            mean_ref,main_ref,var_ref,prob_ref,counts,score,info,probs,means,variances,base)
    end do
    close(u)
    allocate(y(14),x(14,2),expos(14))
    do i=1,14
        y(i)=mod(i*3,5)+1
        x(i,1)=1.0_dp
        x(i,2)=real(i-6,dp)/5.0_dp
    end do
    expos=1.0_dp
    bad=truncated_negbin_fit(y,x,max_iter=0)
    if (bad%status==0) error stop 'Invalid max_iter accepted'
    bad=truncated_negbin_fit(y,x,p=3)
    if (bad%status==0) error stop 'Invalid NB-P power accepted'
    bad=truncated_negbin_fit(y,x,truncation=-1)
    if (bad%status==0) error stop 'Negative truncation accepted'
    bad=truncated_negbin_fit(y,x,truncation=2)
    if (bad%status==0) error stop 'Count at/below truncation accepted'
    bad=truncated_negbin_fit(y,x,tol=0.0_dp)
    if (bad%status==0) error stop 'Invalid tolerance accepted'
    bad=truncated_negbin_fit(y,x,start_params=[0.1_dp,0.2_dp])
    if (bad%status==0) error stop 'Wrong-sized starting parameters accepted'
    bad=truncated_negbin_fit(y,x,start_params=[0.1_dp,0.2_dp,-0.4_dp])
    if (bad%status==0) error stop 'Negative alpha accepted'
    bad=truncated_negbin_fit(y,spread(x(:,1),2,2))
    if (bad%status==0) error stop 'Rank deficiency accepted'
    expos(1)=-1.0_dp
    bad=truncated_negbin_fit(y,x,exposure=expos)
    if (bad%status==0) error stop 'Negative exposure accepted'
    expos=1.0_dp
    bad=truncated_negbin_fit(y,x,exposure=expos(1:13))
    if (bad%status==0) error stop 'Short exposure accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    expos(1)=nan
    bad=truncated_negbin_fit(y,x,exposure=expos)
    if (bad%status==0) error stop 'NaN exposure accepted'
    expos=1.0_dp
    x(2,2)=nan
    bad=truncated_negbin_fit(y,x)
    if (bad%status==0) error stop 'NaN design accepted'
    print '(a,i0,a,i0,a,es13.5)', 'PASS truncated NB-P datasets=',ncases, &
        ', comparisons=',checks,', maximum scaled discrepancy=',maxerr
contains
    subroutine check(a,b,label,num,tol)
        real(dp), intent(in) :: a                    !! Computed value
        real(dp), intent(in) :: b                    !! Python reference value
        character(len=*), intent(in) :: label      !! Comparison label
        integer, intent(in) :: num                  !! Case number
        real(dp), intent(in) :: tol                 !! Scaled error limit
        real(dp) :: err
        checks=checks+1
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) then
            print *, 'Nonfinite',trim(label),num,a,b
            error stop 'NB-P nonfinite output'
        end if
        err=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        maxerr=max(maxerr,err)
        if (err>tol) then
            print *, 'Mismatch ',trim(label),' case',num,' actual',a,' expected',b,' scaled diff',err,' tol',tol
            error stop 'NB-P reference mismatch'
        end if
    end subroutine check
    subroutine check_vec(a,b,label,num,tol)
        real(dp), intent(in) :: a(:)               !! Computed vector
        real(dp), intent(in) :: b(:)               !! Reference vector
        character(len=*), intent(in) :: label    !! Comparison label
        integer, intent(in) :: num               !! Test case
        real(dp), intent(in) :: tol              !! Error threshold
        integer :: j
        if (size(a)/=size(b)) error stop 'NB-P vector shape mismatch'
        do j=1,size(a)
            call check(a(j),b(j),label,num,tol)
        end do
    end subroutine check_vec
    subroutine check_mat(a,b,label,num,tol)
        real(dp), intent(in) :: a(:,:)             !! Computed matrix
        real(dp), intent(in) :: b(:,:)             !! Reference matrix
        character(len=*), intent(in) :: label    !! Comparison label
        integer, intent(in) :: num               !! Test case
        real(dp), intent(in) :: tol              !! Error threshold
        integer :: i,j
        if (any(shape(a)/=shape(b))) error stop 'NB-P matrix shape mismatch'
        do i=1,size(a,1)
            do j=1,size(a,2)
                call check(a(i,j),b(i,j),label,num,tol)
            end do
        end do
    end subroutine check_mat
end program test_truncated_negbin
