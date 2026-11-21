! SPDX-License-Identifier: MIT
! Independent numerical comparisons for robust_compare (statsmodels, SciPy).
program test_robust_compare
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_robust_compare
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: alternatives(3) = &
        [character(len=16) :: 'two-sided','larger','smaller']
    character(len=16), parameter :: transformations(3) = &
        [character(len=16) :: 'abs','square','identity']
    character(len=16), parameter :: centers(4) = &
        [character(len=16) :: 'median','mean','trimmed','fixed']
    character(len=16), parameter :: summary_types(2) = &
        [character(len=16) :: 'trimmed','winsorized']
    integer :: nchecked=0
    real(dp) :: largest=0.0_dp
    call test_one_sample()
    call test_matrix()
    call test_scale()
    call test_yuen()
    call test_paired()
    call test_invalid()
    print '(a,i0,a,es13.5)', 'ROBUST_COMPARE PASS: ',nchecked, &
        ' independent reference cases; max normalized discrepancy ',largest
contains
    subroutine verify(got,expected,category,i,field)
        real(dp), intent(in) :: got              !! Observed Fortran value
        real(dp), intent(in) :: expected         !! Reference value, infinities mapped to +/-1e300
        character(len=*), intent(in) :: category !! Reference category
        integer, intent(in) :: i                 !! Case number
        character(len=*), intent(in) :: field    !! Name of result field
        real(dp) :: discrepancy
        if (abs(expected)>=1.0e299_dp) then
            if (ieee_is_finite(got)) then
                print *, 'FAIL expected infinity:',category,i,field,got,expected
                error stop 1
            end if
            if (expected<0.0_dp .neqv. got<0.0_dp) then
                print *, 'FAIL infinity sign:',category,i,field,got,expected
                error stop 1
            end if
            return
        end if
        if(.not.ieee_is_finite(got) .or. .not.ieee_is_finite(expected)) then
            print *, 'FAIL nonfinite:',category,i,field,got,expected
            error stop 1
        end if
        discrepancy=abs(got-expected)/(1.0_dp+abs(expected))
        largest=max(largest,discrepancy)
        if(discrepancy>3.0e-9_dp) then
            print *, 'FAIL:',category,i,field,got,expected,discrepancy
            error stop 1
        end if
    end subroutine verify

    subroutine status_ok(code,category,i)
        integer, intent(in) :: code              !! Status of tested procedure
        character(len=*), intent(in) :: category !! Category of test
        integer, intent(in) :: i                 !! Case number
        if(code/=0) then
            print *, 'FAIL nonzero status:',category,i,code
            error stop 1
        end if
    end subroutine status_ok

    subroutine test_one_sample()
        type(trimmed_mean_results) :: tm
        type(robust_test_results) :: t
        type(robust_interval_results) :: ci
        integer :: u,nc,i,n,a,mode,g,h,k
        real(dp) :: frac,alpha,val,expected(13)
        real(dp), allocatable :: x(:),extrim(:),exwin(:),slice(:)
        open(newunit=u,file='test/fixtures/robust_compare_one_sample.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,frac,a,mode,alpha,val
            allocate(x(n))
            read(u,*) x
            read(u,*) expected
            g=int(frac*real(n,dp))
            h=n-2*g
            allocate(extrim(h),exwin(n))
            read(u,*) extrim
            read(u,*) exwin
            tm=trimmed_mean_stats(x,frac)
            call status_ok(tm%status,'one_stats',i)
            t=trimmed_mean_test(x,frac,val,summary_types(mode+1),alternatives(a+1))
            ci=trimmed_mean_interval(x,frac,alpha,summary_types(mode+1),alternatives(a+1))
            call status_ok(t%status,'one_test',i)
            call status_ok(ci%status,'one_interval',i)
            call verify(real(tm%nobs,dp),expected(1),'one',i,'nobs')
            call verify(real(tm%ntrim,dp),expected(2),'one',i,'g')
            call verify(real(tm%nobs_reduced,dp),expected(3),'one',i,'h')
            call verify(tm%mean_trimmed,expected(4),'one',i,'trim_mean')
            call verify(tm%mean_winsorized,expected(5),'one',i,'winsor_mean')
            call verify(tm%var_winsorized,expected(6),'one',i,'winsor_var')
            call verify(tm%std_mean_trimmed,expected(7),'one',i,'trim_se')
            call verify(tm%std_mean_winsorized,expected(8),'one',i,'winsor_se')
            call verify(t%statistic,expected(9),'one',i,'t')
            call verify(t%pvalue,expected(10),'one',i,'p')
            call verify(t%df,expected(11),'one',i,'df')
            call verify(ci%lower,expected(12),'one',i,'ci_low')
            call verify(ci%upper,expected(13),'one',i,'ci_high')
            slice=trimboth(exwin,frac)
            if(size(slice)/=h) error stop 'FAIL trimboth dimension'
            do k=1,n
                call verify(tm%data_winsorized(k),exwin(k),'one',i,'winsor_vector')
            end do
            do k=1,h
                call verify(tm%data_trimmed(k),extrim(k),'one',i,'trim_vector')
            end do
            call verify(trim_mean(x,frac),expected(4),'one',i,'trim_mean_function')
            deallocate(x,extrim,exwin)
            nchecked=nchecked+1
        end do
        close(u)
    end subroutine test_one_sample

    subroutine test_matrix()
        type(trimmed_matrix_results) :: t
        integer :: u,nc,i,n,p,k
        real(dp) :: frac
        real(dp), allocatable :: x(:,:),expected(:,:)
        open(newunit=u,file='test/fixtures/robust_compare_matrix.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,p,frac
            allocate(x(n,p),expected(5,p))
            read(u,*) x
            read(u,*) expected
            t=trimmed_mean_matrix(x,frac)
            call status_ok(t%status,'matrix',i)
            do k=1,p
                call verify(t%mean_trimmed(k),expected(1,k),'matrix',i,'mean_trim')
                call verify(t%mean_winsorized(k),expected(2,k),'matrix',i,'mean_winsor')
                call verify(t%var_winsorized(k),expected(3,k),'matrix',i,'var_winsor')
                call verify(t%std_mean_trimmed(k),expected(4,k),'matrix',i,'std_trim')
                call verify(t%std_mean_winsorized(k),expected(5,k),'matrix',i,'std_winsor')
            end do
            deallocate(x,expected)
            nchecked=nchecked+1
        end do
        close(u)
    end subroutine test_matrix

    subroutine test_scale()
        type(robust_transform_results) :: res
        integer :: u,nc,i,n,c,kind,k
        real(dp) :: frac,cv,expected_center
        real(dp), allocatable :: x(:),expected(:)
        open(newunit=u,file='test/fixtures/robust_compare_scale.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,c,kind,frac,cv
            allocate(x(n),expected(n))
            read(u,*) x
            read(u,*) expected_center
            read(u,*) expected
            if(c==3) then
                res=scale_transform(x,transform=transformations(kind+1),trim_frac=frac,center_value=cv)
            else
                res=scale_transform(x,centers(c+1),transformations(kind+1),frac)
            end if
            call status_ok(res%status,'scale',i)
            call verify(res%center,expected_center,'scale',i,'center')
            do k=1,n
                call verify(res%values(k),expected(k),'scale',i,'transform')
            end do
            deallocate(x,expected)
            nchecked=nchecked+1
        end do
        close(u)
    end subroutine test_scale

    subroutine test_yuen()
        type(robust_test_results) :: t
        type(robust_interval_results) :: ci
        integer :: u,nc,i,n,m,a
        real(dp) :: frac,alpha,expected(7)
        real(dp), allocatable :: x(:),y(:)
        open(newunit=u,file='test/fixtures/robust_compare_yuen.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,m,frac,a,alpha
            allocate(x(n),y(m))
            read(u,*) x; read(u,*) y
            read(u,*) expected
            t=yuen_welch_test(x,y,frac,alternative=alternatives(a+1))
            ci=yuen_welch_interval(x,y,frac,alpha,alternatives(a+1))
            call status_ok(t%status,'yuen',i)
            call status_ok(ci%status,'yuen_ci',i)
            call verify(t%statistic,expected(1),'yuen',i,'statistic')
            call verify(t%pvalue,expected(2),'yuen',i,'pvalue')
            call verify(t%df,expected(3),'yuen',i,'df')
            call verify(t%estimate,expected(4),'yuen',i,'estimate')
            call verify(t%stderr,expected(5),'yuen',i,'stderr')
            call verify(ci%lower,expected(6),'yuen',i,'ci_low')
            call verify(ci%upper,expected(7),'yuen',i,'ci_upp')
            deallocate(x,y)
            nchecked=nchecked+1
        end do
        close(u)
    end subroutine test_yuen

    subroutine test_paired()
        type(robust_test_results) :: t
        integer :: u,nc,i,n,a
        real(dp) :: frac,val,expected(5)
        real(dp), allocatable :: x(:),y(:)
        open(newunit=u,file='test/fixtures/robust_compare_paired.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,frac,a,val
            allocate(x(n),y(n))
            read(u,*) x; read(u,*) y
            read(u,*) expected
            t=trimmed_paired_test(x,y,frac,val,alternatives(a+1))
            call status_ok(t%status,'paired',i)
            call verify(t%statistic,expected(1),'paired',i,'t')
            call verify(t%pvalue,expected(2),'paired',i,'p')
            call verify(t%df,expected(3),'paired',i,'df')
            call verify(t%estimate,expected(4),'paired',i,'mean')
            call verify(t%stderr,expected(5),'paired',i,'se')
            deallocate(x,y)
            nchecked=nchecked+1
        end do
        close(u)
    end subroutine test_paired

    subroutine test_invalid()
        type(trimmed_mean_results) :: s
        type(robust_test_results) :: t
        type(robust_interval_results) :: ci
        type(robust_transform_results) :: transformed
        real(dp) :: x(5),constant(10),nan
        x=[1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
        constant=2.0_dp
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        s=trimmed_mean_stats(x,0.5_dp)
        if(s%status==0) error stop 'FAIL fraction >=0.5'
        s=trimmed_mean_stats(x,0.4_dp)
        if(s%status==0) error stop 'FAIL insufficient retained observations'
        s=trimmed_mean_stats([1.0_dp,nan],0.0_dp)
        if(s%status==0) error stop 'FAIL nonfinite observations'
        t=trimmed_mean_test(constant,0.2_dp)
        if(t%status==0) error stop 'FAIL zero variance'
        t=trimmed_mean_test(x,0.1_dp,transform='bad')
        if(t%status==0) error stop 'FAIL invalid transform'
        t=trimmed_mean_test(x,0.1_dp,alternative='bad')
        if(t%status==0) error stop 'FAIL invalid alternative'
        t=yuen_welch_test(x,constant,0.2_dp,alternative='bad')
        if(t%status==0) error stop 'FAIL invalid Yuen alternative'
        t=trimmed_paired_test(x,constant,0.1_dp)
        if(t%status==0) error stop 'FAIL unequal paired lengths'
        ci=trimmed_mean_interval(x,0.2_dp,alpha=1.2_dp)
        if(ci%status==0) error stop 'FAIL invalid alpha'
        transformed=scale_transform(x,center='xyz')
        if(transformed%status==0) error stop 'FAIL invalid center'
        transformed=scale_transform(x,transform='cubed')
        if(transformed%status==0) error stop 'FAIL invalid scale transform'
        transformed=scale_transform(x,trim_frac=-0.1_dp)
        if(transformed%status==0) error stop 'FAIL invalid trim_frac'
    end subroutine test_invalid
end program test_robust_compare
