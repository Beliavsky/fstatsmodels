! SPDX-License-Identifier: MIT
! Reference checks against scipy.stats / statsmodels.miscmodels.tmodel.TLinearModel.
program test_tmodel
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : student_t_regression_fit, student_t_regression_results, &
        student_t_regression_loglike_score, student_t_regression_information
    implicit none
    integer, parameter :: dp=real64
    type(student_t_regression_results) :: fit,bad,alternate
    real(dp), allocatable :: y(:),x(:,:),trial(:),score(:),ref_score(:),ref_info(:,:), &
        info(:,:),params(:),bse(:),cov(:,:),pred(:),weights(:),raw(:)
    real(dp) :: nu,ll,reference_ll,fit_ll,aic,bic,maxerror,nan
    integer :: n,k,mode,m,i,case_id,ncases,u,checks
    logical :: valid
    character(len=512) :: path

    path='test/fixtures/tmodel_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0;maxerror=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,mode,nu
        m=k+2
        if (mode==1) m=k+1
        allocate(y(n),x(n,k),trial(m),ref_score(m),ref_info(m,m), &
                 params(m),bse(m),cov(m,m),pred(n),weights(n))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) trial
        read(u,*) reference_ll
        read(u,*) ref_score
        do i=1,m
            read(u,*) ref_info(i,:)
        end do
        read(u,*) params
        read(u,*) bse
        do i=1,m
            read(u,*) cov(i,:)
        end do
        read(u,*) fit_ll,aic,bic
        read(u,*) pred
        read(u,*) weights
        if (mode==1) then
            call student_t_regression_loglike_score(y,x,trial,ll,score,valid,fixed_df=nu)
            if (.not.valid) error stop 'Fixed-df likelihood rejected valid data'
            call student_t_regression_information(y,x,trial,info,valid,fixed_df=nu)
            fit=student_t_regression_fit(y,x,fixed_df=nu)
        else
            call student_t_regression_loglike_score(y,x,trial,ll,score,valid)
            if (.not.valid) error stop 'Free-df likelihood rejected valid data'
            call student_t_regression_information(y,x,trial,info,valid)
            fit=student_t_regression_fit(y,x)
        end if
        if (.not.valid) error stop 'Student-t information invalid'
        call check(ll,reference_ll,'trial likelihood',case_id,1.0e-10_dp)
        call check_vec(score,ref_score,'trial score',case_id,8.0e-10_dp)
        call check_matrix(info,ref_info,'trial information',case_id,2.0e-7_dp)
        if (fit%status/=0) then
            print *, 'Student-t fit failure case=',case_id,' mode=',mode, &
                ' code=',fit%status,' iteration=',fit%iterations, &
                ' gradient=',fit%gradient_inf_norm, trim(fit%message)
            error stop 'Student-t fitting failed'
        end if
        if (fit%nobs/=n.or.fit%nregressors/=k) error stop 'Wrong t model result dimensions'
        if (fit%df_fixed.neqv.(mode==1)) error stop 'Wrong fixed flag'
        call check_vec(fit%params,params,'fit parameters',case_id,6.0e-5_dp)
        call check_vec(fit%bse,bse,'standard errors',case_id,2.0e-4_dp)
        call check_matrix(fit%cov_params,cov,'covariance matrix',case_id,4.0e-4_dp)
        call check(fit%llf,fit_ll,'fitted loglike',case_id,1.0e-7_dp)
        call check(fit%aic,aic,'AIC',case_id,1.0e-7_dp)
        call check(fit%bic,bic,'BIC',case_id,1.0e-7_dp)
        call check_vec(fit%fittedvalues,pred,'fitted predictions',case_id,5.0e-5_dp)
        call check_vec(fit%weights,weights,'conditional weights',case_id,5.0e-5_dp)
        raw=fit%predict(x)
        call check_vec(raw,pred,'prediction',case_id,5.0e-5_dp)
        if (mode==1) call check(fit%df,nu,'fixed degrees of freedom',case_id,1.0e-13_dp)
        if (mode==0) call check(fit%df,fit%params(k+1),'fitted degrees of freedom',case_id,1.0e-13_dp)
        call check(fit%scale,fit%params(m),'scale',case_id,1.0e-13_dp)
        if (case_id==2) then
            alternate=student_t_regression_fit(y,x(:,2:),fixed_df=nu,add_intercept=.true., &
                start_params=params)
            if (alternate%status/=0.or..not.alternate%inserted_intercept) &
                error stop 'Automatic intercept or start parameters failed'
            raw=alternate%predict(x(:,2:))
            call check_vec(raw,pred,'prediction with automatic intercept',case_id,5.0e-5_dp)
        end if
        deallocate(y,x,trial,ref_score,ref_info,params,bse,cov,pred,weights)
    end do
    close(u)

    allocate(y(6),x(6,1),trial(3))
    y=[1.0_dp,1.3_dp,1.1_dp,2.0_dp,2.3_dp,2.1_dp]
    x=1.0_dp
    bad=student_t_regression_fit(y,x,fixed_df=-1.0_dp)
    if (bad%status==0) error stop 'Nonpositive fixed df accepted'
    bad=student_t_regression_fit(y,x,fixed_df=0.0_dp)
    if (bad%status==0) error stop 'Zero fixed df accepted'
    bad=student_t_regression_fit(y,x,start_params=[0.0_dp,2.0_dp,-1.0_dp])
    if (bad%status==0) error stop 'Negative initial scale accepted'
    bad=student_t_regression_fit(y,x,start_params=[0.0_dp,2.0_dp])
    if (bad%status==0) error stop 'Incorrect starting vector length accepted'
    trial=[0.0_dp,3.0_dp,-1.0_dp]
    call student_t_regression_loglike_score(y,x,trial,ll,score,valid)
    if (valid) error stop 'Invalid scale accepted in likelihood'
    trial=[0.0_dp,-1.0_dp,1.0_dp]
    call student_t_regression_information(y,x,trial,info,valid)
    if (valid) error stop 'Invalid df accepted in information'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    y(2)=nan
    bad=student_t_regression_fit(y,x)
    if (bad%status==0) error stop 'NaN accepted in fit'
    print '(a,i0,a,i0,a,es12.4)', &
        'PASS Student-t model reference cases=',ncases,', comparisons=',checks, &
        ', maximum scaled discrepancy=',maxerror
contains
    subroutine check(a,b,label,case_num,tolerance)
        real(dp), intent(in) :: a             !! Actual scalar
        real(dp), intent(in) :: b             !! Reference scalar
        character(len=*), intent(in) :: label !! Name for diagnostics
        integer, intent(in) :: case_num       !! Fixture case index
        real(dp), intent(in) :: tolerance     !! Relative scaled error threshold
        real(dp) :: err
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) then
            print *, 'Nonfinite value',trim(label),'case',case_num,a,b
            error stop 'Nonfinite comparison'
        end if
        err=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        checks=checks+1
        maxerror=max(maxerror,err)
        if (err>tolerance) then
            print *, trim(label), ' case=',case_num,'actual=',a,'ref=',b, &
                'scaled error=',err,'limit=',tolerance
            error stop 'Student-t numerical mismatch'
        end if
    end subroutine check
    subroutine check_vec(a,b,label,case_num,tolerance)
        real(dp), intent(in) :: a(:)           !! Actual vector
        real(dp), intent(in) :: b(:)           !! Reference vector
        character(len=*), intent(in) :: label  !! Name
        integer, intent(in) :: case_num        !! Case index
        real(dp), intent(in) :: tolerance      !! Scaled error tolerance
        integer :: j
        if (size(a)/=size(b)) error stop 'Vector shape mismatch'
        do j=1,size(a)
            call check(a(j),b(j),label,case_num,tolerance)
        end do
    end subroutine check_vec
    subroutine check_matrix(a,b,label,case_num,tolerance)
        real(dp), intent(in) :: a(:,:)          !! Actual matrix
        real(dp), intent(in) :: b(:,:)          !! Reference matrix
        character(len=*), intent(in) :: label  !! Name
        integer, intent(in) :: case_num        !! Case index
        real(dp), intent(in) :: tolerance      !! Scaled error tolerance
        integer :: i,j
        if (any(shape(a)/=shape(b))) error stop 'Matrix shape mismatch'
        do i=1,size(a,1)
            do j=1,size(a,2)
                call check(a(i,j),b(i,j),label,case_num,tolerance)
            end do
        end do
    end subroutine check_matrix
end program test_tmodel
