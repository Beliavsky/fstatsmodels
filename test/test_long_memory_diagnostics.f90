! SPDX-License-Identifier: MIT
program test_long_memory_diagnostics
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf, variance_ratio_test, &
        detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, dfa_results, &
        lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncase,ntail,i,checks
    real(dp) :: x,pl,pu,maxerr,tailerr
    character(len=512) :: path
    path='test/fixtures/long_memory_diagnostics_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase,ntail
    checks=0; maxerr=0.0_dp; tailerr=0.0_dp
    do i=1,ncase
        call dataset(u)
    end do
    do i=1,ntail
        read(u,*) x,pl,pu
        call prob(rs_limit_cdf(x),pl,'Kuiper CDF')
        call prob(rs_limit_sf(x),pu,'Kuiper SF')
    end do
    close(u)
    call edges()
    print *, 'PASS: ',ncase,' datasets, ',ntail,' distribution arguments, ',checks,' checks'
    print *, 'Maximum scaled discrepancy=',maxerr,', probability discrepancy=',tailerr
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'Case ',i,': ',label
            error stop 'Long-memory diagnostics test failed'
        end if
        checks=checks+1
    end subroutine check
    subroutine compare(a,b,label,relative)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        logical, intent(in), optional :: relative
        real(dp) :: e
        call check(size(a)==size(b),'shape')
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (present(relative)) then
            if (relative) e=maxval(abs(a-b)/max(tiny(1.0_dp),abs(b)))
        end if
        maxerr=max(maxerr,e)
        if (.not.(e<2.0e-10_dp)) then
            print *, 'Actual: ',a
            print *, 'Expected: ',b
            print *, 'Error: ',e
            call check(.false.,label)
        end if
        checks=checks+size(a)
    end subroutine compare
    subroutine prob(a,b,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        character(len=*), intent(in) :: label
        real(dp) :: e
        e=abs(a-b)/max(1.0e-300_dp,b)
        tailerr=max(tailerr,e)
        if (.not.(e<2.0e-8_dp)) then
            print *, 'Actual, expected, relative error: ',a,b,e
            call check(.false.,label)
        end if
        checks=checks+1
    end subroutine prob
    subroutine check_rs(r,expected)
        type(rescaled_range_results), intent(in) :: r
        real(dp), intent(in) :: expected(7)
        call check(r%status==lmd_success,'R/S success')
        call check(r%bandwidth==nint(expected(1)),'bandwidth')
        call compare([r%range_ratio,r%long_run_variance_ratio,r%statistic],expected(2:4),'R/S statistics')
        call prob(r%p_lower,expected(5),'R/S lower')
        call prob(r%p_upper,expected(6),'R/S upper')
        call prob(r%pvalue,expected(7),'R/S two-sided')
    end subroutine check_rs
    subroutine check_vr(v,expected)
        type(variance_ratio_results), intent(in) :: v
        real(dp), intent(in) :: expected(4)
        call check(v%status==lmd_success,'VR success')
        call compare([v%ratio,v%variance,v%statistic],expected(1:3),'VR statistics')
        call prob(v%pvalue,expected(4),'VR pvalue')
    end subroutine check_vr
    subroutine dataset(unit)
        integer, intent(in) :: unit
        integer :: n,q,lag,degree,two,k
        integer, allocatable :: scales(:),segments(:)
        real(dp), allocatable :: y(:),fl(:),lf(:)
        real(dp) :: r(7),a(7),v1(4),v2(4),beta(3)
        type(dfa_results) :: d
        read(unit,*) n,q,lag,degree,two,k
        allocate(scales(k),segments(k),y(n),fl(k),lf(k))
        read(unit,*) scales
        read(unit,*) y
        read(unit,*) r
        read(unit,*) a
        read(unit,*) v1
        read(unit,*) v2
        read(unit,*) segments
        read(unit,*) fl
        read(unit,*) lf
        read(unit,*) beta
        call check_rs(lo_rs_test(y,q),r)
        call check_rs(lo_rs_test(y),a)
        call check_vr(variance_ratio_test(y,lag),v1)
        call check_vr(variance_ratio_test(y,lag,.false.),v2)
        d=detrended_fluctuation_analysis(y,scales,degree,two==1)
        call check(d%status==lmd_success,'DFA success')
        call check(all(d%segments==segments),'DFA segment count')
        call compare(d%fluctuation,fl,'DFA fluctuation',.true.)
        call compare(d%log_fluctuation,lf,'DFA log fluctuation')
        call compare([d%exponent,d%intercept,d%r_squared],beta,'DFA fit')
    end subroutine dataset
    subroutine edges()
        type(rescaled_range_results) :: r,r0
        type(variance_ratio_results) :: v
        type(dfa_results) :: d,d0
        real(dp), allocatable :: a(:)
        real(dp) :: z(12),nan
        integer :: j
        z=[1.0_dp,0.0_dp,-1.0_dp,0.0_dp,2.0_dp,-1.0_dp,3.0_dp,0.0_dp,1.0_dp,-2.0_dp,3.0_dp,-1.0_dp]
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        r=rescaled_range(z); r0=lo_rs_test(z,0)
        call check(r%status==0.and.r%statistic==r0%statistic,'classical R/S')
        r=lo_rs_test(z,-1)
        call check(r%status==lmd_invalid,'negative bandwidth')
        r=lo_rs_test([1.0_dp,1.0_dp,1.0_dp])
        call check(r%status==lmd_degenerate,'constant data')
        r=lo_rs_test([1.0_dp,nan,2.0_dp])
        call check(r%status==lmd_invalid,'NaN data')
        call check(ieee_is_nan(rs_limit_cdf(nan)),'NaN CDF')
        v=variance_ratio_test(z,12)
        call check(v%status==lmd_invalid,'invalid lag')
        v=variance_ratio_test([0.0_dp,0.0_dp,0.0_dp],2)
        call check(v%status==lmd_degenerate,'constant variance ratio')
        d=detrended_fluctuation_analysis(z,[4,3])
        call check(d%status==lmd_invalid,'unsorted scales')
        d=detrended_fluctuation_analysis(z,[4,6],3)
        call check(d%status==lmd_invalid,'unsupported DFA order')
        d=detrended_fluctuation_analysis(z,[4,6],2)
        d0=detrended_fluctuation_analysis(10.0_dp*z+5.0_dp,[4,6],2)
        call check(d%status==0.and.d0%status==0,'DFA affine change')
        call compare([d%exponent], [d0%exponent],'DFA exponent invariance')
        call compare(d%fluctuation*10.0_dp,d0%fluctuation,'DFA scale invariance')
        d=detrended_fluctuation_analysis([(real(j,dp),j=1,100)],[5,10,20],2)
        call check(d%status==lmd_degenerate,'exact quadratic profile')
        allocate(a(100001)); a=[(sin(real(j,dp)*0.1_dp),j=1,size(a))]
        r=lo_rs_test(a,size(a)-1)
        call check(r%status==0,'linear-time R/S with large bandwidth')
        v=variance_ratio_test(a,1001)
        call check(v%status==lmd_budget,'VR work limit')
        v=variance_ratio_test(a,1001,.false.)
        call check(v%status==0,'homoskedastic VR linear work')
        d=detrended_fluctuation_analysis(a,[16,32,64,128,256,512,1024])
        call check(d%status==0,'long DFA')
    end subroutine edges
end program test_long_memory_diagnostics
