! SPDX-License-Identifier: MIT
program test_dynamic_factor_ml
    !! Numerical optimization against independently maximized Python likelihoods.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_dynamic_factor, only : dynamic_factor_fit, dynamic_factor_results
    implicit none
    integer, parameter :: dp=real64
    character(len=32), parameter :: cases(8)=[character(len=32) :: &
        'variance_only','factor_ar_only','loadings_only','regression_only', &
        'error_ar_only','joint_small','unstructured_cov_only','joint_error_var_only']
    integer :: i
    do i=1,size(cases)
        call ml_case(trim(cases(i)))
    end do
    print '(a)', 'DynamicFactor: 8 estimated-parameter cases passed'
contains
    subroutine read_mat(unit,a)
        integer, intent(in) :: unit             !! Open reference file
        real(dp), intent(out) :: a(:,:)         !! Target values
        character(len=16000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_mat

    subroutine read_cube(unit,a)
        integer, intent(in) :: unit             !! Open reference file
        real(dp), intent(out) :: a(:,:,:)       !! Target values
        character(len=16000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_cube

    subroutine ml_case(name)
        character(len=*), intent(in) :: name !! Synthetic case label
        real(dp), allocatable :: y(:,:),load(:,:),ar(:,:,:),ear(:,:),earfull(:,:,:),cov(:,:),beta(:,:),x(:,:)
        real(dp) :: reference,shortfall,allowed
        integer :: unit,nobs,n,m,p,q,nx,mode,joint
        character(len=60) :: label
        character(len=180) :: path
        type(dynamic_factor_results) :: fit
        path='test/data/dynamic_factor_ml_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,'(A)') label
        read(unit,*) nobs,n,m,p,q,nx,mode,joint
        read(unit,*) reference
        allocate(y(nobs,n),load(n,m),ar(m,m,p),ear(n,q),earfull(n,n,q), &
            cov(n,n),beta(n,nx),x(nobs,nx))
        call read_mat(unit,y)
        call read_mat(unit,load)
        call read_cube(unit,ar)
        call read_mat(unit,ear)
        call read_cube(unit,earfull)
        call read_mat(unit,beta)
        call read_mat(unit,cov)
        call read_mat(unit,x)
        close(unit)
        select case (mode)
        case (1)
            fit=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar, &
                exog=x,beta=beta,error_order=q,error_ar=ear,max_iter=1600)
        case (2)
            fit=dynamic_factor_fit(y,m,p,loadings=load,error_cov=cov, &
                exog=x,beta=beta,error_order=q,error_ar=ear,max_iter=1600)
        case (3)
            fit=dynamic_factor_fit(y,m,p,factor_ar=ar,error_cov=cov, &
                exog=x,beta=beta,error_order=q,error_ar=ear,max_iter=1600)
        case (4)
            fit=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                exog=x,error_order=q,error_ar=ear,max_iter=1600)
        case (5)
            fit=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                exog=x,beta=beta,error_order=q,max_iter=1600)
        case (6)
            fit=dynamic_factor_fit(y,m,p,exog=x,beta=beta,error_order=q, &
                error_ar=ear,max_iter=3000,tol=2.0e-8_dp)
        case (7)
            fit=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar, &
                exog=x,beta=beta,error_order=q,error_ar=ear, &
                error_cov_type='unstructured',max_iter=2000)
        case (8)
            fit=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                exog=x,beta=beta,error_order=q,error_var=.true.,max_iter=2200)
        end select
        if (fit%status/=0) then
            print '(3a)', 'Estimation failed in ',trim(name),': '//trim(fit%message)
            error stop 'Dynamic factor fitting returned invalid status'
        end if
        shortfall=reference-fit%llf
        allowed=0.05_dp
        if (mode==6) allowed=0.5_dp
        print '(a,1x,a,3(a,es14.6),a,i0)',trim(name),'likelihood:', &
            ' Python=',reference,' Fortran=',fit%llf,' shortfall=',shortfall, &
            ' iterations=',fit%iterations
        if (shortfall>allowed) error stop 'DynamicFactor MLE worse than independent Python reference'
    end subroutine ml_case
end program test_dynamic_factor_ml
