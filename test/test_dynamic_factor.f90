! SPDX-License-Identifier: MIT
program test_dynamic_factor
    !! Compare every fixed-parameter test against Python statsmodels 0.14.6.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels_dynamic_factor, only : dynamic_factor_fit, dynamic_factor_results, &
        dynamic_factor_forecast_results
    implicit none
    integer, parameter :: dp=real64
    character(len=44), parameter :: cases(26)=[character(len=44) :: &
        'factor_static','factor_ar1','factor_ar2','factor_two_ar1','factor_two_ar2', &
        'factor_static_error_ar','factor_error_ar1','factor_error_ar2','factor_two_error_ar1', &
        'factor_static_error_ar2','factor_ar1_missing','factor_ar2_missing', &
        'factor_error_missing','factor_correlated','factor_correlated_error_ar', &
        'factor_scalar_error','factor_exog','factor_exog_var','error_only', &
        'factor_error_ar2_missing_exog','known_initial_ar2','known_initial_error','factor_error_var1', &
        'factor_error_var2','factor_error_var_missing','error_var_only']
    integer :: j
    do j=1,size(cases)
        call check_case(trim(cases(j)))
    end do
    call invalid_inputs()
    print '(a,i0,a)', 'DynamicFactor: ',size(cases),' fixed-parameter statsmodels reference cases passed'
contains
    subroutine read_vec(unit, a)
        integer, intent(in) :: unit             !! Open text fixture unit
        real(dp), intent(out) :: a(:)           !! Fortran column-major numeric vector
        character(len=22000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_vec

    subroutine read_mat(unit, a)
        integer, intent(in) :: unit             !! Open text fixture unit
        real(dp), intent(out) :: a(:,:)         !! Fortran column-major matrix
        character(len=22000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_mat

    subroutine read_cube(unit, a)
        integer, intent(in) :: unit             !! Open text fixture unit
        real(dp), intent(out) :: a(:,:,:)       !! Three-index Fortran array
        character(len=22000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_cube

    subroutine read_hyper(unit,a)
        integer, intent(in) :: unit             !! Open text fixture unit
        real(dp), intent(out) :: a(:,:,:,:)     !! Four-index covariance tensor
        character(len=22000) :: line
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_hyper

    subroutine check_close(name, a, b)
        character(len=*), intent(in) :: name  !! Quantity being compared
        real(dp), intent(in) :: a(:)         !! Fortran model outputs
        real(dp), intent(in) :: b(:)         !! Python statsmodels references
        real(dp) :: err
        logical, allocatable :: valid(:)
        if (size(a)/=size(b)) error stop 'Incorrect reference shape'
        valid=.not.ieee_is_nan(b)
        if (any(ieee_is_nan(a).neqv.ieee_is_nan(b))) then
            print '(3a)', 'Missing-value disagreement in ',trim(name),''
            error stop 'Missing-value mismatch'
        end if
        if (.not.all(ieee_is_finite(pack(a,valid)))) error stop 'Nonfinite result'
        if (count(valid)==0) return
        err=maxval(abs(pack(a-b,valid)))
        if (err>3.0e-7_dp*(1.0_dp+maxval(abs(pack(b,valid))))) then
            print '(a,a,es16.7)', 'Numerical mismatch in ',trim(name),err
            error stop 'Dynamic-factor statsmodels reference mismatch'
        end if
    end subroutine check_close

    subroutine check_case(name)
        character(len=*), intent(in) :: name  !! Fixture label
        real(dp), allocatable :: y(:,:),load(:,:),ar(:,:,:),ear(:,:),earfull(:,:,:),cov(:,:),beta(:,:),x(:,:),xf(:,:)
        real(dp), allocatable :: pred(:,:),filt(:,:),smooth(:,:),fitted(:,:),fe(:,:,:),llobs(:)
        real(dp), allocatable :: fmean(:,:),fvar(:,:),fcov(:,:,:,:),a0(:),p0(:,:)
        real(dp) :: ref_llf
        character(len=180) :: path
        character(len=60) :: label
        character(len=20) :: ctype
        integer :: unit,nobs,n,m,p,q,nx,steps,s,known,joint
        type(dynamic_factor_results) :: res
        type(dynamic_factor_forecast_results) :: fc
        path='test/data/dynamic_factor_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,'(A)') label
        read(unit,*) nobs,n,m,p,q,nx,steps,known,joint
        read(unit,'(A)') ctype
        read(unit,*) ref_llf
        s=m*max(1,p)+n*q
        allocate(y(nobs,n),load(n,m),ar(m,m,p),ear(n,q),earfull(n,n,q), &
            beta(n,nx),cov(n,n),x(nobs,nx),xf(steps,nx))
        allocate(pred(s,nobs),filt(s,nobs),smooth(s,nobs),fitted(nobs,n),fe(n,n,nobs),llobs(nobs))
        allocate(fmean(steps,n),fvar(steps,n),fcov(n,n,steps,steps),a0(s),p0(s,s))
        call read_mat(unit,y)
        call read_mat(unit,load)
        call read_cube(unit,ar)
        call read_mat(unit,ear)
        call read_cube(unit,earfull)
        call read_mat(unit,beta)
        call read_mat(unit,cov)
        call read_mat(unit,x)
        call read_mat(unit,xf)
        call read_vec(unit,a0)
        call read_mat(unit,p0)
        call read_mat(unit,pred)
        call read_mat(unit,filt)
        call read_mat(unit,smooth)
        call read_mat(unit,fitted)
        call read_cube(unit,fe)
        call read_vec(unit,llobs)
        call read_mat(unit,fmean)
        call read_mat(unit,fvar)
        call read_hyper(unit,fcov)
        close(unit)
        if (joint/=0) then
            if (known/=0) then
                res=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                    exog=x,beta=beta,error_order=q,error_var=.true.,error_var_ar=earfull, &
                    error_cov_type=trim(ctype),optimized=.false., &
                    initial_state=a0,initial_covariance=p0)
            else
                res=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                    exog=x,beta=beta,error_order=q,error_var=.true.,error_var_ar=earfull, &
                    error_cov_type=trim(ctype),optimized=.false.)
            end if
        else if (known/=0) then
            res=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                exog=x,beta=beta,error_order=q,error_ar=ear, &
                error_cov_type=trim(ctype),optimized=.false., &
                initial_state=a0,initial_covariance=p0)
        else
            res=dynamic_factor_fit(y,m,p,loadings=load,factor_ar=ar,error_cov=cov, &
                exog=x,beta=beta,error_order=q,error_ar=ear, &
                error_cov_type=trim(ctype),optimized=.false.)
        end if
        if (res%status/=0) then
            print '(3a)', 'Failed case ',trim(name),': '//trim(res%message)
            error stop 'Fixed-parameter model unexpectedly failed'
        end if
        call check_close(name//' llf',[res%llf],[ref_llf])
        call check_close(name//' predicted',reshape(res%predicted_state,[size(pred)]),reshape(pred,[size(pred)]))
        call check_close(name//' filtered',reshape(res%filtered_state,[size(filt)]),reshape(filt,[size(filt)]))
        call check_close(name//' smoothed',reshape(res%smoothed_state,[size(smooth)]),reshape(smooth,[size(smooth)]))
        call check_close(name//' fitted',reshape(res%fittedvalues,[size(fitted)]),reshape(fitted,[size(fitted)]))
        call check_close(name//' F',reshape(res%forecast_error_cov,[size(fe)]),reshape(fe,[size(fe)]))
        call check_close(name//' loglikeobs',res%loglikeobs,llobs)
        if (nx>0) then
            fc=res%forecast(steps,exog_future=xf)
        else
            fc=res%forecast(steps)
        end if
        if (fc%status/=0) then
            print '(2a)', 'Forecast failure: ',trim(fc%message)
            error stop 'Dynamic factor forecast failure'
        end if
        call check_close(name//' forecast mean',reshape(fc%mean,[size(fmean)]),reshape(fmean,[size(fmean)]))
        call check_close(name//' forecast variance',reshape(fc%variance,[size(fvar)]),reshape(fvar,[size(fvar)]))
        call check_close(name//' cross covariance',reshape(fc%covariance,[size(fcov)]),reshape(fcov,[size(fcov)]))
        if (maxval(abs(fc%covariance(:,:,1,1)-transpose(fc%covariance(:,:,1,1))))>1.0e-7_dp) &
            error stop 'Asymmetric same-horizon forecast covariance'
        if (steps>1) then
            if (maxval(abs(fc%covariance(:,:,1,2)-transpose(fc%covariance(:,:,2,1))))>1.0e-7_dp) &
                error stop 'Asymmetric cross-horizon forecast covariance'
        end if
        print '(a,a)', '  PASS ',trim(name)
    end subroutine check_case

    subroutine invalid_inputs()
        real(dp) :: y(8,2),bad_cov(2,2),load(2,1),ar(1,1,1)
        type(dynamic_factor_results) :: fit
        y=1.0_dp
        load(:,1)=[0.6_dp,0.3_dp]
        ar=0.2_dp
        bad_cov=0.0_dp
        bad_cov(1,1)=-1.0_dp
        bad_cov(2,2)=1.0_dp
        fit=dynamic_factor_fit(y,1,1,load,ar,bad_cov,optimized=.false.)
        if (fit%status==0) error stop 'Negative observation variance was accepted'
        fit=dynamic_factor_fit(y,3,1,optimized=.false.)
        if (fit%status==0) error stop 'More factors than observed series were accepted'
    end subroutine invalid_inputs
end program test_dynamic_factor
