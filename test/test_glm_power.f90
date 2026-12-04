! SPDX-License-Identifier: MIT
program test_glm_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results
    implicit none
    integer, parameter :: dp=real64
    integer :: id, n, k, nparams, ifam, add_flag, i, u, ul, cases, checks
    real(dp) :: power, expected_stats(6), max_error, err,llref
    real(dp), allocatable :: y(:),x(:,:),offset(:),exposure(:),params(:),bse(:),cov(:,:),fitmean(:),fitvar(:)
    real(dp), allocatable :: means(:),vars(:)
    logical :: valid, insert_it
    type(glm_power_results) :: fit
    character(len=350) :: file

    file='test/fixtures/glm_power_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),action='read',status='old')
    if (command_argument_count()==0) open(newunit=ul,file= &
        'test/fixtures/glm_power_llf_reference.dat',action='read',status='old')
    read(u,*) cases
    max_error=0.0_dp;checks=0
    do id=1,cases
        read(u,*) ifam,n,k,add_flag,nparams,power
        insert_it=add_flag/=0
        allocate(y(n),x(n,k),offset(n),exposure(n),params(nparams),bse(nparams),cov(nparams,nparams), &
                 fitmean(n),fitvar(n))
        read(u,*) y
        read(u,*) offset
        read(u,*) exposure
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) params
        read(u,*) bse
        do i=1,nparams
            read(u,*) cov(i,:)
        end do
        read(u,*) fitmean
        read(u,*) fitvar
        read(u,*) expected_stats
        select case(ifam)
        case(1)
            fit=glm_gamma_log(y,x,add_intercept=insert_it,offset=offset,exposure=exposure)
        case(2)
            fit=glm_inverse_gaussian_log(y,x,add_intercept=insert_it,offset=offset,exposure=exposure)
        case(3)
            fit=glm_tweedie_log(y,x,power,add_intercept=insert_it,offset=offset,exposure=exposure)
        case default
            error stop 'Unknown GLM family code'
        end select
        if (fit%status/=0) then
            print *, 'Failure on data set',id,'family',ifam,': ',trim(fit%message)
            error stop 'GLM fitting failed'
        end if
        if (fit%inserted_intercept.neqv.insert_it) error stop 'Unexpected inserted intercept'
        call check_array(fit%params,params,'params')
        call check_array(fit%bse,bse,'bse')
        call check_array(reshape(fit%cov_params,[nparams**2]),reshape(cov,[nparams**2]),'cov')
        call check_array(fit%fittedvalues,fitmean,'fitted')
        call check_array(fit%fitted_variance,fitvar,'variance')
        call check_one(fit%scale,expected_stats(1),'scale')
        call check_one(fit%deviance,expected_stats(2),'deviance')
        call check_one(fit%pearson_chi2,expected_stats(3),'pearson')
        if (ifam<=2) then
            call check_one(fit%llf,expected_stats(4),'llf')
            call check_one(fit%aic,expected_stats(5),'aic')
            call check_one(fit%bic_llf,expected_stats(6),'bic')
        else
            if (.not.all(ieee_is_finite([fit%llf,fit%aic,fit%bic_llf]))) error stop 'Tweedie likelihood missing'
            if (command_argument_count()==0) then
                read(ul,*) llref
                call check_one(fit%llf,llref,'Tweedie llf')
                call check_one(fit%aic,-2*llref+2*nparams,'Tweedie AIC')
                call check_one(fit%bic_llf,-2*llref+log(real(n,dp))*nparams,'Tweedie BIC')
            end if
        end if
        means=fit%predict(x,offset=offset,exposure=exposure,valid=valid)
        if (.not.valid) error stop 'GLM prediction rejected training design'
        call check_array(means,fitmean,'predict')
        vars=fit%variance(x,offset=offset,exposure=exposure,valid=valid)
        if (.not.valid) error stop 'GLM variance rejected training design'
        call check_array(vars,fitvar,'predict variance')
        ! Predicting one row tests the inserted-intercept new-design path.
        means=fit%predict(x(1:1,:),offset=offset(1:1),exposure=exposure(1:1),valid=valid)
        if (.not.valid) error stop 'GLM one-row prediction rejected'
        call check_one(means(1),fitmean(1),'one row')
        deallocate(y,x,offset,exposure,params,bse,cov,fitmean,fitvar)
    end do
    close(u)
    if (command_argument_count()==0) close(ul)
    print '(a,i0,a,i0,a,es12.4)', 'PASS GLM power families: ',cases, &
        ' data sets, ',checks,' scalar numerical checks; max scaled error ',max_error
    ! Bad input checks.
    block
        real(dp) :: bad_y(5), bad_x(5,1), bad_exposure(5)
        bad_y=[1.0_dp,1.2_dp,1.5_dp,0.0_dp,1.4_dp]
        bad_x=1.0_dp;bad_exposure=1.0_dp
        fit=glm_gamma_log(bad_y,bad_x)
        if (fit%status==0) error stop 'Gamma accepted zero response'
        fit=glm_inverse_gaussian_log(bad_y,bad_x)
        if (fit%status==0) error stop 'Inverse Gaussian accepted zero response'
        fit=glm_tweedie_log(bad_y,bad_x,-0.8_dp)
        if (fit%status==0) error stop 'Tweedie accepted unsupported variance power'
        bad_exposure(2)=-1.0_dp
        fit=glm_tweedie_log(bad_y,bad_x,1.5_dp,exposure=bad_exposure)
        if (fit%status==0) error stop 'Tweedie accepted negative exposure'
    end block
contains
    subroutine check_array(a,b,name)
        real(dp), intent(in) :: a(:)  !! Fortran values
        real(dp), intent(in) :: b(:)  !! Reference values
        character(len=*), intent(in) :: name  !! Field label
        integer :: i
        if (size(a)/=size(b)) error stop 'GLM array dimension mismatch'
        do i=1,size(a)
            call check_one(a(i),b(i),name)
        end do
    end subroutine check_array
    subroutine check_one(a,b,name)
        real(dp), intent(in) :: a   !! Actual value
        real(dp), intent(in) :: b   !! Python reference value
        character(len=*), intent(in) :: name  !! Field label
        if (.not.ieee_is_finite(a)) then
            print *, 'Nonfinite case',id,'field ',name,' value ',a
            error stop 'Nonfinite numerical value'
        end if
        err=abs(a-b)/(1.0_dp+abs(b))
        max_error=max(max_error,err)
        checks=checks+1
        if (err>2.0e-5_dp) then
            print *, 'Reference discrepancy: case',id, ' family',ifam, ' field ',name
            print *, 'actual,expected,scaled error',a,b,err
            error stop 'GLM power reference mismatch'
        end if
    end subroutine check_one
end program test_glm_power
