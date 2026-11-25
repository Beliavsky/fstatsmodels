! SPDX-License-Identifier: MIT
! Dense reference comparisons with statsmodels 0.14.6 GLS.
program test_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : gls_fit, gls, gls_results, ols, wls, regression_results
    implicit none
    integer, parameter :: dp=real64
    character(len=512) :: filename
    type(gls_results) :: fit
    type(regression_results) :: baseline
    real(dp), allocatable :: y(:),x(:,:),sigma(:,:), params(:),bse(:),pvalues(:)
    real(dp), allocatable :: covariance(:,:),fitted(:),resid(:),wresid(:),pred(:)
    real(dp) :: numbers(11), nan, maximum_error
    integer :: case_count,case_id,n,k,p,mode,intercept,df_model,df_resid,k_constant
    integer :: u,i,checks
    logical :: add_it

    filename='test/fixtures/gls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),action='read',status='old')
    read(u,*) case_count
    maximum_error=0.0_dp
    checks=0
    do case_id=1,case_count
        read(u,*) n,k,mode,intercept,p
        allocate(y(n),x(n,k),sigma(n,n),params(p),bse(p),pvalues(p), &
                 covariance(p,p),fitted(n),resid(n),wresid(n))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) sigma(i,:)
        end do
        read(u,*) params
        read(u,*) bse
        read(u,*) pvalues
        do i=1,p
            read(u,*) covariance(i,:)
        end do
        read(u,*) fitted
        read(u,*) resid
        read(u,*) wresid
        read(u,*) numbers
        read(u,*) df_model,df_resid,k_constant
        add_it=intercept/=0
        select case(mode)
        case(1)
            fit=gls_fit(y,x,sigma,add_intercept=add_it)
        case(2)
            fit=gls_fit(y,x,[(sigma(i,i),i=1,n)],add_intercept=add_it)
        case(3)
            fit=gls(y,x,sigma(1,1),add_intercept=add_it)
        case(4)
            fit=gls_fit(y,x,add_intercept=add_it)
        case default
            error stop 'Invalid test fixture covariance mode'
        end select
        if (fit%status/=0) then
            print *, 'FAIL GLS case',case_id,trim(fit%message)
            error stop 1
        end if
        if (fit%df_model/=df_model.or.fit%df_resid/=df_resid.or. &
            fit%k_constant/=k_constant) then
            print *, 'FAIL GLS model degrees case',case_id,fit%df_model,df_model, &
                fit%df_resid,df_resid,fit%k_constant,k_constant
            error stop 1
        end if
        if (size(fit%params)/=p) error stop 'Incorrect coefficient dimension'
        call check_vector(fit%params,params,'params',case_id)
        call check_vector(fit%bse,bse,'bse',case_id)
        call check_vector(fit%pvalues,pvalues,'pvalues',case_id)
        call check_matrix(fit%cov_params,covariance,'covariance',case_id)
        call check_vector(fit%fittedvalues,fitted,'fittedvalues',case_id)
        call check_vector(fit%resid,resid,'resid',case_id)
        call check_vector(fit%wresid,wresid,'wresid',case_id)
        call check_scalar(fit%ssr,numbers(1),'ssr',case_id)
        call check_scalar(fit%scale,numbers(2),'scale',case_id)
        call check_scalar(fit%llf,numbers(3),'llf',case_id)
        call check_scalar(fit%aic,numbers(4),'aic',case_id)
        call check_scalar(fit%bic,numbers(5),'bic',case_id)
        call check_scalar(fit%rsquared,numbers(6),'rsquared',case_id)
        call check_scalar(fit%rsquared_adj,numbers(7),'rsquared_adj',case_id)
        call check_scalar(fit%centered_tss,numbers(8),'centered_tss',case_id)
        if (ieee_is_finite(numbers(9))) call check_scalar(fit%fvalue,numbers(9),'fvalue',case_id)
        if (ieee_is_finite(numbers(10))) call check_scalar(fit%f_pvalue,numbers(10),'f_pvalue',case_id)
        call check_scalar(fit%logdet_sigma,numbers(11),'logdet_sigma',case_id)
        pred=fit%predict(x)
        call check_vector(pred,fitted,'predict',case_id)
        if (mode==2) then
            if (add_it) then
                baseline=wls(y,fit%exog,1.0_dp/[(sigma(i,i),i=1,n)])
            else
                baseline=wls(y,x,1.0_dp/[(sigma(i,i),i=1,n)])
            end if
            if (baseline%status/=0) error stop 'WLS cross-check fit failed'
            call check_vector(fit%params,baseline%params,'WLS equivalence',case_id)
        else if (mode==4) then
            baseline=ols(y,fit%exog)
            if (baseline%status/=0) error stop 'OLS cross-check fit failed'
            call check_vector(fit%params,baseline%params,'OLS equivalence',case_id)
        end if
        deallocate(y,x,sigma,params,bse,pvalues,covariance,fitted,resid,wresid)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=gls_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]), &
                reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp],[2,2]))
    if (fit%status==0) error stop 'Sigma size validation failed'
    fit=gls_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]), &
                reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp,-1.0_dp],[3,3]))
    if (fit%status/=2) error stop 'Non-SPD Sigma validation failed'
    fit=gls_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]), &
                [1.0_dp,0.0_dp,1.0_dp])
    if (fit%status==0) error stop 'Zero diagonal variance validation failed'
    fit=gls_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]),-2.0_dp)
    if (fit%status==0) error stop 'Negative scalar covariance validation failed'
    fit=gls_fit([1.0_dp,2.0_dp,nan],reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]))
    if (fit%status==0) error stop 'Nonfinite response validation failed'
    print '(a,i0,a,i0,a,es11.3)', 'PASS GLS cases=',case_count, &
        ', numerical comparisons=',checks,', maximum scaled error=',maximum_error
contains
    subroutine check_scalar(actual,expected,label,case_index)
        real(dp), intent(in) :: actual           !! Computed value
        real(dp), intent(in) :: expected         !! Statsmodels reference
        character(len=*), intent(in) :: label   !! Metric label
        integer, intent(in) :: case_index       !! Fixture case number
        real(dp) :: difference
        if (.not.ieee_is_finite(actual).or..not.ieee_is_finite(expected)) then
            print *, 'FAIL GLS nonfinite',case_index,label,actual,expected
            error stop 1
        end if
        difference=abs(actual-expected)/max(1.0_dp,abs(expected))
        maximum_error=max(maximum_error,difference)
        checks=checks+1
        if (difference>1.0e-7_dp) then
            print *, 'FAIL GLS',case_index,label,'actual',actual,'expected',expected, &
                 'scaled difference',difference
            error stop 1
        end if
    end subroutine check_scalar

    subroutine check_vector(actual,expected,label,case_index)
        real(dp), intent(in) :: actual(:)        !! Computed vector
        real(dp), intent(in) :: expected(:)      !! Reference vector
        character(len=*), intent(in) :: label   !! Metric label
        integer, intent(in) :: case_index       !! Case number
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Vector size mismatch'
        do j=1,size(actual)
            call check_scalar(actual(j),expected(j),label,case_index)
        end do
    end subroutine check_vector

    subroutine check_matrix(actual,expected,label,case_index)
        real(dp), intent(in) :: actual(:,:)      !! Computed matrix
        real(dp), intent(in) :: expected(:,:)    !! Reference matrix
        character(len=*), intent(in) :: label   !! Metric label
        integer, intent(in) :: case_index       !! Case number
        integer :: j
        if (any(shape(actual)/=shape(expected))) error stop 'Matrix shape mismatch'
        do j=1,size(actual,2)
            call check_vector(actual(:,j),expected(:,j),label,case_index)
        end do
    end subroutine check_matrix
end program test_gls
