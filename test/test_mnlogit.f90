! SPDX-License-Identifier: MIT
! Reference comparisons against statsmodels.discrete.discrete_model.MNLogit v0.14.6.
program test_mnlogit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : mnlogit_fit, multinomial_logit_fit, mnlogit_results, &
        mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities
    implicit none
    integer, parameter :: dp=real64
    type(mnlogit_results) :: fit,bad
    integer, allocatable :: y(:)
    real(dp), allocatable :: x(:,:), trial(:,:), score_ref(:,:), info_ref(:,:), &
        beta_ref(:,:), bse_ref(:,:), pvalue_ref(:,:), cov_ref(:,:), p_ref(:,:), &
        score(:,:), information(:,:), probabilities(:,:), pred(:,:)
    integer :: i,u,n,k,j,m,ncases,case_id,add_it,df_model,df_resid,checks
    real(dp) :: lltrial,ll,values(6),maxerr,nan
    logical :: valid
    character(len=512) :: fixture

    fixture='test/fixtures/mnlogit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0
    maxerr=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,j,add_it
        m=k*(j-1)
        allocate(y(n),x(n,k),trial(k,j-1),score_ref(k,j-1),info_ref(m,m), &
            beta_ref(k,j-1),bse_ref(k,j-1),pvalue_ref(k,j-1),cov_ref(m,m),p_ref(n,j))
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        read(u,*) trial
        read(u,*) lltrial
        read(u,*) score_ref
        do i=1,m
            read(u,*) info_ref(i,:)
        end do
        read(u,*) beta_ref
        read(u,*) bse_ref
        read(u,*) pvalue_ref
        do i=1,m
            read(u,*) cov_ref(i,:)
        end do
        do i=1,n
            read(u,*) p_ref(i,:)
        end do
        read(u,*) values
        read(u,*) df_model,df_resid

        call mnlogit_loglike_score(y,x,trial,ll,score,valid)
        if (.not.valid) error stop 'Direct MNLogit likelihood rejected valid data'
        call check(ll,lltrial,'trial likelihood',case_id,1.0e-10_dp)
        call check_matrix(score,score_ref,'trial analytic score',case_id,1.0e-10_dp)
        call mnlogit_information(x,trial,information,valid)
        if (.not.valid) error stop 'MNLogit information rejected valid data'
        call check_matrix(information,info_ref,'trial information',case_id,1.0e-10_dp)
        probabilities=mnlogit_probabilities(x,trial,valid)
        if (.not.valid) error stop 'MNLogit trial probabilities rejected valid data'
        do i=1,n
            call check(sum(probabilities(i,:)),1.0_dp,'softmax normalization',case_id,1.0e-13_dp)
        end do
        if (add_it==1) then
            fit=mnlogit_fit(y,x(:,2:),add_intercept=.true.)
            if (.not.fit%inserted_intercept) error stop 'MNLogit failed to add constant'
        else
            fit=mnlogit_fit(y,x)
        end if
        if (fit%status/=0) then
            print *, 'MNLogit case',case_id,'failed with',trim(fit%message), &
                'gradient norm=',fit%gradient_inf_norm
            error stop 'MNLogit did not converge'
        end if
        if (fit%n_categories/=j.or.fit%nregressors/=k.or.fit%nobs/=n.or. &
            fit%df_model/=df_model.or.fit%df_resid/=df_resid) then
            print *, 'MNLogit dimension/df mismatch',case_id,fit%df_model,df_model,fit%df_resid,df_resid
            error stop 'MNLogit model dimensions differ from statsmodels'
        end if
        call check_matrix(fit%params,beta_ref,'MLE coefficients',case_id,5.0e-6_dp)
        call check_matrix(fit%bse,bse_ref,'coefficient standard errors',case_id,5.0e-6_dp)
        call check_matrix(fit%pvalues,pvalue_ref,'Wald p-values',case_id,5.0e-6_dp)
        call check_matrix(fit%cov_params,cov_ref,'coefficient covariance',case_id,5.0e-6_dp)
        call check_matrix(fit%fittedvalues,p_ref,'fitted probabilities',case_id,5.0e-6_dp)
        call check(fit%llf,values(1),'log likelihood',case_id,1.0e-8_dp)
        call check(fit%llnull,values(2),'null log likelihood',case_id,1.0e-7_dp)
        call check(fit%llr,values(3),'likelihood ratio',case_id,1.0e-7_dp)
        call check(fit%prsquared,values(4),'pseudo R-squared',case_id,1.0e-8_dp)
        call check(fit%aic,values(5),'AIC',case_id,1.0e-8_dp)
        call check(fit%bic,values(6),'BIC',case_id,1.0e-8_dp)
        if (add_it==1) then
            pred=fit%predict(x(:,2:),valid)
        else
            pred=fit%predict(x,valid)
        end if
        if (.not.valid) error stop 'MNLogit prediction did not succeed'
        call check_matrix(pred,p_ref,'new-data prediction',case_id,5.0e-6_dp)
        if (add_it==1) then
            pred=fit%predict(x(1:1,2:),valid)
            if (.not.valid) error stop 'Single-row prediction with an inserted constant failed'
            call check_matrix(pred,p_ref(1:1,:),'single-row prediction',case_id,5.0e-6_dp)
        end if
        if (case_id==1) then
            bad=multinomial_logit_fit(y,x,start_params=beta_ref)
            if (bad%status/=0) error stop 'Long-form API or start_params failed'
            call check_matrix(bad%params,beta_ref,'long-form model',case_id,2.0e-6_dp)
        end if
        deallocate(y,x,trial,score_ref,info_ref,beta_ref,bse_ref,pvalue_ref,cov_ref,p_ref,score, &
            information,probabilities,pred)
    end do
    close(u)
    allocate(y(7),x(7,2))
    y=[0,1,2,0,1,2,1]
    do i=1,7
        x(i,1)=1.0_dp
        x(i,2)=real(i-4,dp)
    end do
    bad=mnlogit_fit(y,x)
    if (bad%status/=0) error stop 'Valid small multinomial model failed'
    bad=mnlogit_fit(y,x,max_iter=0)
    if (bad%status==0) error stop 'Invalid maximum iterations accepted'
    bad=mnlogit_fit(y,x,tol=0.0_dp)
    if (bad%status==0) error stop 'Invalid tolerance accepted'
    bad=mnlogit_fit([0,2,2,0,2,0,2],x)
    if (bad%status==0) error stop 'Missing categorical outcome label accepted'
    bad=mnlogit_fit([1,1,1,1,1,1,1],x)
    if (bad%status==0) error stop 'One-category outcome accepted'
    bad=mnlogit_fit(y,x,start_params=reshape([0.0_dp,0.0_dp],[2,1]))
    if (bad%status==0) error stop 'Incorrect starting coefficient shape accepted'
    bad=mnlogit_fit(y,spread(x(:,1),dim=2,ncopies=2))
    if (bad%status==0) error stop 'Rank-deficient X accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    x(1,1)=nan
    bad=mnlogit_fit(y,x)
    if (bad%status==0) error stop 'NaN predictor accepted'
    probabilities=mnlogit_probabilities(reshape([1.0_dp,1000.0_dp],[1,2]), &
        reshape([0.0_dp,1.0_dp,0.0_dp,-1.0_dp],[2,2]),valid)
    if (.not.valid) error stop 'Large softmax arguments incorrectly rejected'
    if (.not.all(ieee_is_finite(probabilities))) error stop 'Softmax overflow'
    call check(sum(probabilities(1,:)),1.0_dp,'extreme softmax normalization',0,1.0e-13_dp)
    print '(a,i0,a,i0,a,es12.4)', 'PASS MNLogit reference cases=',ncases, &
        ', numerical comparisons=',checks,', maximum scaled discrepancy=',maxerr
contains
    subroutine check(a,b,label,num,tol)
        real(dp), intent(in) :: a                   !! Observed scalar
        real(dp), intent(in) :: b                   !! Reference scalar
        character(len=*), intent(in) :: label      !! Test name
        integer, intent(in) :: num                  !! Case index
        real(dp), intent(in) :: tol                  !! Relative scaled tolerance
        real(dp) :: error
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) then
            print *, 'Nonfinite test result',trim(label),num,a,b
            error stop 'MNLogit numerical comparison is nonfinite'
        end if
        error=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        checks=checks+1
        maxerr=max(maxerr,error)
        if (error>tol) then
            print *, 'MNLogit comparison failed',trim(label),'case',num, &
                'actual',a,'expected',b,'error',error,'tolerance',tol
            error stop 'MNLogit reference mismatch'
        end if
    end subroutine check
    subroutine check_matrix(a,b,label,num,tol)
        real(dp), intent(in) :: a(:,:)              !! Observed matrix
        real(dp), intent(in) :: b(:,:)              !! Reference matrix
        character(len=*), intent(in) :: label      !! Test name
        integer, intent(in) :: num                  !! Case index
        real(dp), intent(in) :: tol                  !! Relative scaled tolerance
        integer :: r,c
        if (any(shape(a)/=shape(b))) then
            print *, 'Shape mismatch',trim(label),num,shape(a),shape(b)
            error stop 'MNLogit matrix shape'
        end if
        do r=1,size(a,1)
            do c=1,size(a,2)
                call check(a(r,c),b(r,c),label,num,tol)
            end do
        end do
    end subroutine check_matrix
end program test_mnlogit
