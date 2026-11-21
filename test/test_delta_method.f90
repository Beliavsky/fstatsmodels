! SPDX-License-Identifier: MIT
program test_delta_method
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : delta_method, nonlinear_delta_method, nonlinear_delta_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, ncases, icase, k, m, kind, use_t, use_extra, i, j, idf
    integer :: checks, good, case_kind
    real(dp) :: df, alpha, wald, prob, max_error
    real(dp), allocatable :: params(:), vparams(:,:), null_value(:), extra(:), pred(:), &
        grad(:,:), cov_out(:,:), variances(:), standard(:), conf_int(:,:)
    type(nonlinear_delta_results) :: fit, numerical, bad

    open(newunit=unit,file='test/fixtures/delta_method_reference.dat',status='old', &
         action='read',iostat=ios)
    if (ios/=0) error stop 'Missing delta method reference fixture'
    read(unit,*,iostat=ios) ncases
    if (ios/=0 .or. ncases<1) error stop 'Invalid number of cases'
    checks=0
    good=0
    max_error=0.0_dp
    do icase=1,ncases
        read(unit,*,iostat=ios) k,m,kind,use_t,use_extra,df,alpha
        if (ios/=0 .or. k<2 .or. m<1) error stop 'Bad reference header'
        allocate(params(k),vparams(k,k),null_value(m),extra(m),pred(m), &
                 grad(m,k),cov_out(m,m),variances(m),standard(m),conf_int(m,2))
        read(unit,*,iostat=ios) params
        if (ios/=0) error stop 'Bad input parameters'
        do i=1,k
            read(unit,*,iostat=ios) vparams(i,:)
            if (ios/=0) error stop 'Bad input covariance'
        end do
        read(unit,*,iostat=ios) null_value
        read(unit,*,iostat=ios) extra
        read(unit,*,iostat=ios) pred
        do i=1,m
            read(unit,*,iostat=ios) grad(i,:)
            if (ios/=0) error stop 'Bad reference Jacobian'
        end do
        do i=1,m
            read(unit,*,iostat=ios) cov_out(i,:)
            if (ios/=0) error stop 'Bad reference delta covariance'
        end do
        read(unit,*,iostat=ios) variances
        read(unit,*,iostat=ios) standard
        do i=1,m
            read(unit,*,iostat=ios) conf_int(i,:)
            if (ios/=0) error stop 'Bad reference confidence interval'
        end do
        read(unit,*,iostat=ios) wald,prob,idf
        if (ios/=0) error stop 'Bad reference Wald test'
        case_kind=kind
        if (use_extra==1) then
            fit=nonlinear_delta_method(params,vparams,transform,jacobian=analytic_jacobian, &
                  alpha=alpha,use_t=use_t==1,df=df,null_value=null_value,var_extra=extra)
            numerical=delta_method(params,vparams,transform,alpha=alpha, &
                  use_t=use_t==1,df=df,null_value=null_value,var_extra=extra)
        else
            fit=nonlinear_delta_method(params,vparams,transform,jacobian=analytic_jacobian, &
                  alpha=alpha,use_t=use_t==1,df=df,null_value=null_value)
            numerical=delta_method(params,vparams,transform,alpha=alpha, &
                  use_t=use_t==1,df=df,null_value=null_value)
        end if
        if (fit%status/=0 .or. numerical%status/=0) then
            print *, 'FAILED delta-method case',icase,trim(fit%message),trim(numerical%message)
            error stop 1
        end if
        call compare_vector(fit%predicted,pred,1.0e-10_dp)
        call compare_matrix(fit%gradient,grad,1.0e-10_dp)
        call compare_matrix(fit%covariance,cov_out,1.0e-10_dp)
        call compare_vector(fit%variance,variances,1.0e-10_dp)
        call compare_vector(fit%std_error,standard,1.0e-10_dp)
        call compare_matrix(fit%conf_int,conf_int,2.0e-9_dp)
        call compare_scalar(fit%wald_statistic,wald,2.0e-10_dp)
        call compare_scalar(fit%wald_pvalue,prob,2.0e-10_dp)
        if (fit%wald_df/=idf) error stop 'Wrong Wald degrees of freedom'
        checks=checks+1
        call compare_vector(numerical%predicted,pred,1.0e-8_dp)
        call compare_matrix(numerical%gradient,grad,5.0e-8_dp)
        call compare_matrix(numerical%covariance,cov_out,5.0e-8_dp)
        call compare_vector(numerical%variance,variances,5.0e-8_dp)
        call compare_vector(numerical%std_error,standard,5.0e-8_dp)
        call compare_matrix(numerical%conf_int,conf_int,5.0e-8_dp)
        call compare_scalar(numerical%wald_statistic,wald,5.0e-8_dp)
        call compare_scalar(numerical%wald_pvalue,prob,5.0e-8_dp)
        good=good+1
        if (icase==1) then
            bad=delta_method(params,vparams(:k-1,:k-1),transform)
            call expect_failure(bad,'Covariance shape')
            bad=delta_method(params,vparams,transform,alpha=-0.1_dp)
            call expect_failure(bad,'Negative alpha')
            bad=delta_method(params,vparams,transform,alpha=1.0_dp)
            call expect_failure(bad,'One alpha')
            bad=delta_method(params,vparams,transform,use_t=.true.)
            call expect_failure(bad,'Missing t df')
            bad=delta_method(params,vparams,transform,use_t=.true.,df=-4.0_dp)
            call expect_failure(bad,'Negative t df')
            bad=delta_method(params,vparams,transform,null_value=[0.0_dp,0.0_dp])
            call expect_failure(bad,'Null has wrong size')
            bad=delta_method(params,vparams,transform,var_extra=[-1.0_dp])
            call expect_failure(bad,'Negative extra variance')
            bad=delta_method(params,vparams,transform,step=-1.0_dp)
            call expect_failure(bad,'Invalid numerical step')
            bad=delta_method(params,vparams,transform,jacobian=wrong_jacobian)
            call expect_failure(bad,'Wrong analytic Jacobian')
            bad=delta_method(params,vparams,transform,jacobian=bad_nan_jacobian)
            call expect_failure(bad,'Nonfinite analytic Jacobian')
            bad=delta_method(params,0.0_dp*vparams,transform,null_value=null_value)
            call expect_failure(bad,'Singular Wald covariance')
            ! Tiny yet full-rank covariance matrices must not be rejected by
            ! an absolute pivot tolerance in the joint Wald calculation.
            fit=delta_method(params,1.0e-15_dp*vparams,transform, &
                null_value=null_value)
            if (fit%status/=0) error stop 'Tiny SPD covariance was rejected'
            checks=checks+1
            bad=delta_method(params,vparams,empty_transform)
            call expect_failure(bad,'Empty transformation')
            ! Normal intervals without a null hypothesis should also work.
            fit=delta_method(params,vparams,transform,jacobian=analytic_jacobian)
            if (fit%status/=0 .or. fit%wald_df/=0) error stop 'No-null evaluation failed'
            checks=checks+2
        end if
        deallocate(params,vparams,null_value,extra,pred,grad,cov_out,variances,standard,conf_int)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es13.5)', 'DELTA METHOD: ',good,' reference datasets, ', &
         checks,' checks; max scaled error = ',max_error
contains

    function transform(x) result(y)
        real(dp), intent(in) :: x(:)         !! Base parameter vector
        real(dp), allocatable :: y(:)        !! Nonlinear transformation
        real(dp) :: q
        select case(case_kind)
        case(1)
            y=[x(1)/x(2)]
        case(2)
            y=[exp(x(1)),tanh(x(2))]
        case(3)
            y=[x(1)**2+x(2)*x(3),log(x(3))+x(1)]
        case(4)
            q=1.0_dp/(1.0_dp+exp(-x(1)))
            y=[q,log(x(2)),x(1)*x(3)+x(4)**2]
        case(5)
            y=[x(1)+2.0_dp*x(2),x(2)-x(3),x(1)**2+x(3)]
        case default
            error stop 'Unexpected transformation code'
        end select
    end function transform

    function analytic_jacobian(x) result(jac)
        real(dp), intent(in) :: x(:)         !! Base parameter vector
        real(dp), allocatable :: jac(:,:)    !! Analytic Jacobian
        real(dp) :: q
        jac=reshape([(0.0_dp,j=1,m*size(x))],[m,size(x)])
        select case(case_kind)
        case(1)
            jac(1,1)=1.0_dp/x(2)
            jac(1,2)=-x(1)/x(2)**2
        case(2)
            jac(1,1)=exp(x(1))
            jac(2,2)=1.0_dp/cosh(x(2))**2
        case(3)
            jac(1,1)=2.0_dp*x(1)
            jac(1,2)=x(3)
            jac(1,3)=x(2)
            jac(2,1)=1.0_dp
            jac(2,3)=1.0_dp/x(3)
        case(4)
            q=1.0_dp/(1.0_dp+exp(-x(1)))
            jac(1,1)=q*(1.0_dp-q)
            jac(2,2)=1.0_dp/x(2)
            jac(3,1)=x(3)
            jac(3,3)=x(1)
            jac(3,4)=2.0_dp*x(4)
        case(5)
            jac(1,1)=1.0_dp
            jac(1,2)=2.0_dp
            jac(2,2)=1.0_dp
            jac(2,3)=-1.0_dp
            jac(3,1)=2.0_dp*x(1)
            jac(3,3)=1.0_dp
        end select
    end function analytic_jacobian

    function wrong_jacobian(x) result(jac)
        real(dp), intent(in) :: x(:)         !! Base parameter vector
        real(dp), allocatable :: jac(:,:)    !! Intentionally invalid Jacobian shape
        allocate(jac(4,size(x)))
        jac=0.0_dp
    end function wrong_jacobian

    function bad_nan_jacobian(x) result(jac)
        use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
        real(dp), intent(in) :: x(:)         !! Base parameter vector
        real(dp), allocatable :: jac(:,:)    !! Intentionally nonfinite Jacobian
        allocate(jac(m,size(x)))
        jac=ieee_value(0.0_dp,ieee_quiet_nan)
    end function bad_nan_jacobian

    function empty_transform(x) result(y)
        real(dp), intent(in) :: x(:)         !! Base parameter vector
        real(dp), allocatable :: y(:)        !! Intentionally zero-length output
        allocate(y(0))
    end function empty_transform

    subroutine expect_failure(out,label)
        type(nonlinear_delta_results), intent(in) :: out !! Expected failure result
        character(len=*), intent(in) :: label             !! Failure check label
        if (out%status==0) then
            print *, 'Expected failure accepted: ',label
            error stop 1
        end if
        checks=checks+1
    end subroutine expect_failure

    subroutine compare_scalar(value,reference,tolerance)
        real(dp), intent(in) :: value         !! Computed value
        real(dp), intent(in) :: reference     !! Python reference
        real(dp), intent(in) :: tolerance     !! Relative plus absolute tolerance
        real(dp) :: scale, diff
        scale=max(1.0_dp,abs(reference))
        diff=abs(value-reference)/scale
        max_error=max(max_error,diff)
        if (.not.(diff<=tolerance)) then
            print *, 'Mismatch',icase,value,reference,diff,tolerance
            error stop 1
        end if
        checks=checks+1
    end subroutine compare_scalar

    subroutine compare_vector(value,reference,tolerance)
        real(dp), intent(in) :: value(:)       !! Computed vector
        real(dp), intent(in) :: reference(:)   !! Reference vector
        real(dp), intent(in) :: tolerance     !! Scaled tolerance
        integer :: ix
        if (size(value)/=size(reference)) error stop 'Vector shape mismatch'
        do ix=1,size(reference)
            call compare_scalar(value(ix),reference(ix),tolerance)
        end do
    end subroutine compare_vector

    subroutine compare_matrix(value,reference,tolerance)
        real(dp), intent(in) :: value(:,:)       !! Computed matrix
        real(dp), intent(in) :: reference(:,:)   !! Reference matrix
        real(dp), intent(in) :: tolerance       !! Scaled tolerance
        integer :: ii,jj
        if (any(shape(value)/=shape(reference))) error stop 'Matrix shape mismatch'
        do ii=1,size(value,1)
            do jj=1,size(value,2)
                call compare_scalar(value(ii,jj),reference(ii,jj),tolerance)
            end do
        end do
    end subroutine compare_matrix
end program test_delta_method
