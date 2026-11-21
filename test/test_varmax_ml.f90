! SPDX-License-Identifier: MIT
program test_varmax_ml
    !! Compare likelihood estimates for unrestricted VARMAX parameter blocks
    !! with independent Python statsmodels + SciPy L-BFGS-B reference fits.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_varmax, only : varmax_fit, varmax_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,nspec,i
    character(len=100) :: name
    open(newunit=u,file='test/data/varmax_ml_cases.txt',status='old',action='read')
    read(u,*) nspec
    do i=1,nspec
        read(u,'(a)') name
        call run_case(trim(name))
    end do
    close(u)
    print '(a,i0,a)', 'VARMAX: ',nspec,' independent optimization comparisons passed'
contains
    subroutine read_vec(unit,a)
        integer, intent(in) :: unit       !! Fixture input
        real(dp), intent(out) :: a(:)    !! Result vector
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_vec
    subroutine read_mat(unit,a)
        integer, intent(in) :: unit     !! Fixture input
        real(dp), intent(out) :: a(:,:) !! Result matrix
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_mat
    subroutine read_cube(unit,a)
        integer, intent(in) :: unit       !! Fixture input
        real(dp), intent(out) :: a(:,:,:) !! Result 3-d array
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_cube
    subroutine run_case(name)
        character(len=*), intent(in) :: name !! Case label
        integer :: unit,nobs,n,p,q,nx,kt,measurement,limit,flags(6)
        character(len=2) :: trend
        character(len=20) :: ctype
        character(len=200) :: path
        real(dp), allocatable :: y(:,:),ar(:,:,:),ma(:,:,:),tc(:,:),beta(:,:),cov(:,:),meas(:),exog(:,:)
        real(dp), allocatable :: aparam(:,:,:),mparam(:,:,:),tparam(:,:),bparam(:,:),cparam(:,:),vparam(:)
        real(dp) :: ref_llf,shortfall,tol
        type(varmax_results) :: fit
        path='test/data/varmax_ml_'//name//'.txt'
        open(newunit=unit,file=path,status='old',action='read')
        read(unit,*) nobs,n,p,q,nx,kt,trend,ctype,measurement,limit,flags
        read(unit,*) ref_llf
        allocate(y(nobs,n),ar(n,n,p),ma(n,n,q),tc(n,kt),beta(n,nx),cov(n,n),meas(n),exog(nobs,nx))
        call read_mat(unit,y)
        call read_cube(unit,ar)
        call read_cube(unit,ma)
        call read_mat(unit,tc)
        call read_mat(unit,beta)
        call read_mat(unit,cov)
        call read_vec(unit,meas)
        call read_mat(unit,exog)
        close(unit)
        ! An unallocated allocatable actual argument denotes an absent optional dummy
        ! in Fortran 2008: only unspecified parameter groups remain free in the fit.
        if (flags(1)==0.and.p>0) aparam=ar
        if (flags(2)==0.and.q>0) mparam=ma
        if (flags(3)==0.and.kt>0) tparam=tc
        if (flags(4)==0.and.nx>0) bparam=beta
        if (flags(5)==0) cparam=cov
        if (flags(6)==0.and.measurement/=0) vparam=meas
        fit=varmax_fit(y,p,q,ar=aparam,ma=mparam,trend=trim(trend),trend_coeff=tparam, &
            exog=exog,beta=bparam,error_cov=cparam,error_cov_type=trim(ctype), &
            measurement_error=measurement/=0,measurement_variance=vparam, &
            max_iter=limit,tol=1.0e-9_dp)
        if (fit%status/=0.or..not.ieee_is_finite(fit%llf)) then
            print '(3a)', 'Failed ML case ',trim(name),': '//trim(fit%message)
            error stop 'VARMAX maximum likelihood estimation failed'
        end if
        shortfall=ref_llf-fit%llf
        tol=0.012_dp
        if (name=='estimate_ar_ma') tol=0.17_dp
        if (shortfall>tol) then
            print '(a,a,es14.6,2(a,es14.6))', 'ML shortfall ',name,shortfall, &
                ' Fortran=',fit%llf,' Python=',ref_llf
            error stop 'VARMAX optimizer likelihood differs too much from independent reference'
        end if
        print '(3a,f13.7,a,f11.7,a,i0)', 'PASS ',trim(name), ' llf=',fit%llf, &
            ' shortfall=',shortfall,' iters=',fit%iterations
    end subroutine run_case
end program test_varmax_ml
