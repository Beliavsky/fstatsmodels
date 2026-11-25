! SPDX-License-Identifier: MIT
! Statsmodels 0.14.6 beta regression reference tests, including analytic Hessians.
program test_betareg
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : beta_regression_fit, beta_regression_results, &
        beta_regression_loglike_score, beta_regression_information
    implicit none
    integer, parameter :: dp=real64
    character(len=512) :: filename
    type(beta_regression_results) :: fit, alt
    real(dp), allocatable :: y(:),x(:,:),z(:,:),trial(:),score(:),reference_score(:), &
        expected_info(:,:),observed_info(:,:),theta(:), &
        bse(:),cov(:,:),mu(:),phi(:),variances(:),prediction(:), information(:,:)
    real(dp) :: trial_ll, llf, aic, bic, ll, maximum_error, nan
    integer :: case_count,case_id,n,k,q,mode,u,i,m,checks
    logical :: valid

    filename='test/fixtures/betareg_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),action='read',status='old')
    read(u,*) case_count
    maximum_error=0.0_dp;checks=0
    do case_id=1,case_count
        read(u,*) n,k,q,mode
        m=k+q
        allocate(y(n),x(n,k),z(n,q),trial(m),reference_score(m), &
                 observed_info(m,m),expected_info(m,m),theta(m),bse(m),cov(m,m), &
                 mu(n),phi(n),variances(n))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) z(i,:)
        end do
        read(u,*) trial
        read(u,*) trial_ll
        read(u,*) reference_score
        do i=1,m
            read(u,*) observed_info(i,:)
        end do
        do i=1,m
            read(u,*) expected_info(i,:)
        end do
        read(u,*) theta
        read(u,*) bse
        do i=1,m
            read(u,*) cov(i,:)
        end do
        read(u,*) llf,aic,bic
        read(u,*) mu
        read(u,*) phi
        read(u,*) variances
        if (mode==0) then
            call beta_regression_loglike_score(y,x,trial,llf=ll,score=score,valid=valid)
            call beta_regression_information(y,x,trial,information=information,valid=valid)
        else
            call beta_regression_loglike_score(y,x,trial,z,ll,score,valid)
            call beta_regression_information(y,x,trial,z,information,valid)
        end if
        if (.not.valid) error stop 'Beta likelihood or information rejected valid input'
        call check_scalar(ll,trial_ll,'loglike',case_id,5.0e-9_dp)
        call check_vector(score,reference_score,'score',case_id,3.0e-9_dp)
        call check_matrix(information,observed_info,'observed information',case_id,4.0e-9_dp)
        if (mode==0) then
            call beta_regression_information(y,x,trial,information=information,valid=valid,observed=.false.)
        else
            call beta_regression_information(y,x,trial,z,information,valid,observed=.false.)
        end if
        if (.not.valid) error stop 'Expected information calculation failed'
        call check_matrix(information,expected_info,'Fisher information',case_id,4.0e-9_dp)
        if (mode==0) then
            fit=beta_regression_fit(y,x)
        else
            fit=beta_regression_fit(y,x,z)
        end if
        if (fit%status/=0) then
            print *, 'Beta fit failed: case=',case_id, 'status=',fit%status, &
                     'iterations=',fit%iterations,' score=',fit%gradient_inf_norm, trim(fit%message)
            error stop 1
        end if
        if (fit%nobs/=n.or.fit%nmean/=k.or.fit%nprecision/=q) error stop 'Wrong beta model dimensions'
        call check_vector(fit%params,theta,'parameters',case_id,6.0e-5_dp)
        call check_vector(fit%bse,bse,'standard errors',case_id,6.0e-5_dp)
        call check_matrix(fit%cov_params,cov,'covariance',case_id,6.0e-5_dp)
        call check_scalar(fit%llf,llf,'maximized likelihood',case_id,5.0e-6_dp)
        call check_scalar(fit%aic,aic,'aic',case_id,5.0e-6_dp)
        call check_scalar(fit%bic,bic,'bic',case_id,5.0e-6_dp)
        call check_vector(fit%fittedvalues,mu,'training mean',case_id,5.0e-5_dp)
        call check_vector(fit%precision,phi,'training precision',case_id,7.0e-5_dp)
        call check_vector(fit%variance,variances,'training variance',case_id,5.0e-5_dp)
        if (mode==0) then
            prediction=fit%predict(x)
            call check_vector(prediction,mu,'predict mean',case_id,5.0e-5_dp)
            prediction=fit%predict(x,which='precision')
            call check_vector(prediction,phi,'predict precision',case_id,7.0e-5_dp)
            prediction=fit%predict(x,which='var')
        else
            prediction=fit%predict(x,z)
            call check_vector(prediction,mu,'predict mean',case_id,5.0e-5_dp)
            prediction=fit%predict(x,z,'precision')
            call check_vector(prediction,phi,'predict precision',case_id,7.0e-5_dp)
            prediction=fit%predict(x,z,'var')
        end if
        call check_vector(prediction,variances,'predict variance',case_id,5.0e-5_dp)
        if (case_id==2) then
            ! An explicit starting point and automatically added precision constant.
            alt=beta_regression_fit(y,x,z(:,2:q),add_precision_intercept=.true.,start_params=theta)
            if (alt%status/=0) error stop 'Automatic precision intercept or start_params failed'
            call check_vector(alt%params,theta,'precision intercept and start',case_id,5.0e-5_dp)
            prediction=alt%predict(x,z(:,2:q),'linear-precision')
            call check_vector(exp(prediction),phi,'precision linear predictor',case_id,7.0e-5_dp)
        end if
        if (case_id==1) then
            ! add_intercept reproduces a design that already contains the column.
            alt=beta_regression_fit(y,x(:,2:k),add_intercept=.true.)
            if (alt%status/=0) error stop 'Automatic beta intercept failed'
            call check_vector(alt%params,fit%params,'automatic intercept',case_id,5.0e-5_dp)
            prediction=alt%predict(x(:,2:k))
            call check_vector(prediction,mu,'intercept prediction',case_id,5.0e-5_dp)
        end if
        deallocate(y,x,z,trial,reference_score,observed_info,expected_info,theta,bse,cov,mu,phi,variances)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=beta_regression_fit([0.0_dp,0.5_dp,0.8_dp,0.7_dp], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]))
    if (fit%status==0) error stop 'Beta regression accepts zero response'
    fit=beta_regression_fit([0.1_dp,0.5_dp,1.0_dp,0.7_dp], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]))
    if (fit%status==0) error stop 'Beta regression accepts one response'
    fit=beta_regression_fit([0.1_dp,0.5_dp,0.8_dp,nan], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]))
    if (fit%status==0) error stop 'Beta regression accepts nonfinite response'
    fit=beta_regression_fit([0.1_dp,0.5_dp,0.8_dp,0.7_dp], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]),start_params=[1.0_dp])
    if (fit%status==0) error stop 'Beta regression accepts wrong starting parameter dimension'
    fit=beta_regression_fit([0.1_dp,0.5_dp,0.8_dp,0.7_dp], &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,1]), &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp],[4,2]))
    if (fit%status==0) error stop 'Beta regression accepts rank-deficient precision matrix'
    print '(a,i0,a,i0,a,es11.3)', 'PASS BetaModel cases=',case_count, &
        ', numerical comparisons=',checks,', maximum scaled error=',maximum_error
contains
    subroutine check_scalar(actual,expected,label,case_index,threshold)
        real(dp), intent(in) :: actual      !! Calculated statistic
        real(dp), intent(in) :: expected    !! Python reference
        character(len=*), intent(in) :: label !! Metric
        integer, intent(in) :: case_index  !! Test index
        real(dp), intent(in) :: threshold  !! Maximum scaled discrepancy
        real(dp) :: err
        if (.not.ieee_is_finite(actual).or..not.ieee_is_finite(expected)) then
            print *, 'Nonfinite BetaModel result',case_index,label,actual,expected
            error stop 1
        end if
        err=abs(actual-expected)/max(1.0_dp,abs(expected))
        maximum_error=max(maximum_error,err)
        if (err>threshold) then
            print *, 'BetaModel result discrepancy',case_index,label,actual,expected,err
            error stop 1
        end if
        checks=checks+1
    end subroutine check_scalar
    subroutine check_vector(actual,expected,label,case_index,threshold)
        real(dp), intent(in) :: actual(:)   !! Calculated vector
        real(dp), intent(in) :: expected(:) !! Python reference
        character(len=*), intent(in) :: label !! Metric
        integer, intent(in) :: case_index !! Test index
        real(dp), intent(in) :: threshold !! Maximum scaled discrepancy
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Beta vector dimension mismatch'
        do j=1,size(actual)
            call check_scalar(actual(j),expected(j),label,case_index,threshold)
        end do
    end subroutine check_vector
    subroutine check_matrix(actual,expected,label,case_index,threshold)
        real(dp), intent(in) :: actual(:,:)   !! Calculated matrix
        real(dp), intent(in) :: expected(:,:) !! Python reference
        character(len=*), intent(in) :: label !! Metric
        integer, intent(in) :: case_index !! Test index
        real(dp), intent(in) :: threshold !! Maximum scaled discrepancy
        integer :: i
        if (any(shape(actual)/=shape(expected))) error stop 'Beta matrix dimension mismatch'
        do i=1,size(actual,1)
            call check_vector(actual(i,:),expected(i,:),label,case_index,threshold)
        end do
    end subroutine check_matrix
end program test_betareg
