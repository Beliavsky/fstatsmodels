program test_kernel_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : kernel_regression_fit, kernel_regression_cv, &
        kernel_regression_results, kernel_cv_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,ic,id,n,k,m,do_cv,i,j,st,assertions,failed,cv_count
    real(dp), allocatable :: y(:),x(:,:),pred(:,:),bw(:),ref_mean(:),ref_mfx(:,:)
    real(dp) :: r2,cv,maxerr,reference
    type(kernel_regression_results) :: fitted,insample,vectorfit,bad
    type(kernel_cv_results) :: cross
    character(len=8) :: method,types
    assertions=0
    failed=0
    maxerr=0.0_dp
    cv_count=0
    open(newunit=u,file='test/data/kernel_regression_reference.txt',status='old',action='read',iostat=st)
    if (st/=0) error stop 'Missing KernelReg Python statsmodels reference fixture'
    read(u,*) ncases
    do ic=1,ncases
        read(u,*) id,n,k,m,do_cv
        read(u,*) method,types
        allocate(y(n),x(n,k),pred(m,k),bw(k),ref_mean(m),ref_mfx(m,k))
        read(u,*) bw
        read(u,*) y
        do i=1,n
            read(u,*) (x(i,j),j=1,k)
        end do
        do i=1,m
            read(u,*) (pred(i,j),j=1,k)
        end do
        read(u,*) ref_mean
        do i=1,m
            read(u,*) (ref_mfx(i,j),j=1,k)
        end do
        read(u,*) r2,cv
        fitted=kernel_regression_fit(y,x,bw,trim(method),pred,trim(types))
        call check_int('fit status', fitted%status,0,ic)
        if (fitted%status==0) then
            do i=1,m
                call check_real('fit mean',fitted%mean(i),ref_mean(i),ic)
                do j=1,k
                    call check_real('fit effects',fitted%marginal_effects(i,j),ref_mfx(i,j),ic)
                end do
            end do
        else
            print *, 'FAILED case ',ic,trim(fitted%message)
        end if
        insample=kernel_regression_fit(y,x,bw,trim(method),var_type=trim(types))
        call check_int('in-sample status',insample%status,0,ic)
        if (insample%status==0) call check_real('in-sample R2',insample%r_squared,r2,ic)
        if (do_cv==1) then
            cross=kernel_regression_cv(y,x,bw,trim(method),trim(types))
            cv_count=cv_count+1
            call check_int('CV status',cross%status,0,ic)
            if (cross%status==0) call check_real('CV-LS',cross%cv_ls,cv,ic)
        end if
        if (k==1) then
            vectorfit=kernel_regression_fit(y,x(:,1),bw(1),trim(method),pred(:,1),trim(types))
            call check_int('rank-1 overload status',vectorfit%status,0,ic)
            if (vectorfit%status==0 .and. fitted%status==0) then
                do i=1,m
                    call check_real('rank-1 mean',vectorfit%mean(i),fitted%mean(i),ic)
                    call check_real('rank-1 effects',vectorfit%marginal_effects(i,1), &
                                    fitted%marginal_effects(i,1),ic)
                end do
            end if
        end if
        deallocate(y,x,pred,bw,ref_mean,ref_mfx)
    end do
    close(u)

    ! Error behavior and boundary cases using the umbrella API.
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],-0.5_dp)
    call check_int('invalid bw',bad%status,1,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp,var_type='z')
    call check_int('invalid type',bad%status,1,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp)
    call check_int('mismatched observations',bad%status,1,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp,reg_type='bad')
    call check_int('invalid method',bad%status,1,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp,var_type='u')
    call check_int('valid unordered',bad%status,0,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,0.0_dp,0.0_dp],0.5_dp,var_type='u')
    call check_int('single unordered category',bad%status,1,0)
    reference=ieee_value(0.0_dp,ieee_quiet_nan)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,reference], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp)
    call check_int('nonfinite y',bad%status,1,0)
    bad=kernel_regression_fit([1.0_dp,2.0_dp,3.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp],0.5_dp,xvals=[reference])
    call check_int('nonfinite prediction',bad%status,1,0)
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'KernelReg ',ncases, &
        ' reference cases; CV cases=',cv_count,'; assertions=',assertions, &
        '; maximum scaled error=',maxerr
    if (failed>0) then
        print *, 'FAILED ',failed,' assertions'
        error stop 'KernelReg comparisons failed'
    end if
    print *, 'PASS kernel regression'
contains
    subroutine check_real(label,actual,expect,case_id)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: actual,expect
        integer, intent(in) :: case_id
        real(dp) :: diff
        assertions=assertions+1
        diff=abs(actual-expect)/max(1.0_dp,abs(expect))
        if (ieee_isnan(actual) .or. diff>5.0e-9_dp) then
            if (failed<20) print *, 'Mismatch ',trim(label),' case=',case_id, &
                ' actual=',actual,' expected=',expect,' rel=',diff
            failed=failed+1
        end if
        maxerr=max(maxerr,diff)
    end subroutine check_real
    subroutine check_int(label,actual,expect,case_id)
        character(len=*), intent(in) :: label
        integer, intent(in) :: actual,expect,case_id
        assertions=assertions+1
        if (actual/=expect) then
            if (failed<20) print *, 'Mismatch ',trim(label),' case=',case_id, &
                ' actual=',actual,' expected=',expect
            failed=failed+1
        end if
    end subroutine check_int
    logical function ieee_isnan(x)
        real(dp), intent(in) :: x
        ieee_isnan = (x/=x)
    end function ieee_isnan
end program test_kernel_regression
