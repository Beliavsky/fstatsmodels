! SPDX-License-Identifier: MIT
program test_binomial_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : binomial_rejection_result, binomial_power_result, proportion_test_result, &
        binom_test_reject_interval, binom_tost_reject_interval, power_binom_tost, power_ztost_prop, binom_tost, binom_test
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ios,n,disc,compat,l,u,empty,ncase,fail,checks,nr,ne,nz
    character(len=1) :: family
    character(len=16) :: alt,dist
    character(len=512) :: fixture
    real(dp) :: low,upp,p,a,var,cl,cu,cc,power,kl,ku,zl,zu,maxerr,maxrel,errtol
    type(binomial_rejection_result) :: r
    type(binomial_power_result) :: b,b2
    type(proportion_test_result) :: t
    ncase=0; fail=0; checks=0; nr=0; ne=0; nz=0; maxerr=0.0_dp; maxrel=0.0_dp
    fixture='test/fixtures/binomial_power_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=unit,file=trim(fixture),status='old',action='read')
    do
        read(unit,*,iostat=ios) family,n,low,upp,p,a,alt,dist,var,disc,cl,cu,cc,compat,l,u,empty,power,kl,ku,zl,zu
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid binomial power reference fixture'
        ncase=ncase+1
        ! SciPy's large-n beta and CDF calculations are less accurate; use a
        ! looser relative tolerance only for 1e8 trials.
        errtol=3.0e-9_dp
        if (n>=100000000) errtol=3.0e-7_dp
        select case(family)
        case('R')
            nr=nr+1
            r=binom_test_reject_interval(low,n,a,alt,statsmodels_compat=compat==1)
            call check(r%status==0,'rejection status')
            call check(r%outside,'outside region')
            call check(r%lower==l .and. r%upper==u,'rejection limits')
            call check(r%empty .eqv. (empty==1),'empty rejection region')
            if (r%lower/=l .or. r%upper/=u) print *, ' got/expected: ',r%lower,r%upper,l,u
        case('E')
            ne=ne+1
            r=binom_tost_reject_interval(low,upp,n,a,statsmodels_compat=compat==1)
            b=power_binom_tost(low,upp,n,p,a,statsmodels_compat=compat==1)
            call check(r%status==0 .and. b%status==0,'exact TOST status')
            call check(.not.r%outside,'inside region')
            call check(r%lower==l .and. r%upper==u,'exact TOST rejection limits')
            call check(b%lower==l .and. b%upper==u,'exact power limits')
            call check(b%empty .eqv. (empty==1),'exact empty region')
            call compare(b%power,power,errtol,'exact power',relative=.true.)
            if (p>0.0_dp .and. p<1.0_dp) then
                call compare(b%z_low,zl,1.0e-9_dp,'exact z low')
                call compare(b%z_upp,zu,1.0e-9_dp,'exact z upper')
            else
                call check(ieee_is_nan(b%z_low) .and. ieee_is_nan(b%z_upp),'degenerate alternative z')
            end if
        case('Z')
            nz=nz+1
            if (var<0.0_dp) then
                b=power_ztost_prop(low,upp,n,p,a,dist,discrete=disc==1,continuity=cl, &
                    continuity_upper=cu,critval_continuity=cc,statsmodels_compat=compat==1)
            else
                b=power_ztost_prop(low,upp,n,p,a,dist,var,disc==1,cl,cc,cu,compat==1)
            end if
            call check(b%status==0,'z TOST status')
            call check(b%discrete .eqv. (disc==1),'z discrete')
            call check(b%dist==dist,'distribution')
            call check(b%empty .eqv. (empty==1),'z empty region')
            call check(b%lower==l .and. b%upper==u,'z count limits')
            call compare(b%k_low,kl,1.0e-10_dp,'z critical lower')
            call compare(b%k_upp,ku,1.0e-10_dp,'z critical upper')
            call compare(b%z_low,zl,1.0e-9_dp,'z standardized lower')
            call compare(b%z_upp,zu,1.0e-9_dp,'z standardized upper')
            call compare(b%power,power,errtol,'z power',relative=.true.)
            if (b%lower/=l .or. b%upper/=u) print *, ' got/expected: ',b%lower,b%upper,l,u
        case default
            error stop 'Unknown reference family'
        end select
    end do
    close(unit)
    call check(nr==1524 .and. ne==449 .and. nz==962,'fixture case counts')
    ! Defaults, exact equality, one-sided inactive tails and existing p-value API.
    r=binom_test_reject_interval(0.5_dp,4,alpha=0.0625_dp,alternative='smaller')
    call check(r%status==0 .and. r%lower==0 .and. r%upper==5,'inclusive lower-tail equality')
    r=binom_test_reject_interval(0.5_dp,4,alpha=0.0625_dp,alternative='smaller',statsmodels_compat=.true.)
    call check(r%lower==-1 .and. r%empty,'strict lower-tail compatibility')
    r=binom_test_reject_interval(0.5_dp,4,alpha=0.0625_dp,alternative='larger')
    call check(r%lower==-1 .and. r%upper==4,'inclusive upper-tail equality')
    b=power_binom_tost(0.3_dp,0.7_dp,100)
    b2=power_binom_tost(0.3_dp,0.7_dp,100,0.5_dp)
    call compare(b%power,b2%power,1.0e-14_dp,'default alternative midpoint')
    t=binom_tost(b%lower,100,0.3_dp,0.7_dp)
    call check(t%status==0 .and. t%pvalue<=0.05_dp,'existing TOST rejects at boundary')
    t=binom_tost(b%lower-1,100,0.3_dp,0.7_dp)
    call check(t%status==0 .and. t%pvalue>0.05_dp,'existing TOST accepts below boundary')
    t=binom_test(1,100,1.0e-20_dp,alternative='larger')
    call compare(t%pvalue,1.0e-18_dp,1.0e-13_dp,'tiny direct upper tail',relative=.true.)
    t=binom_test(100,100,0.1_dp,alternative='larger')
    call compare(t%pvalue,1.0e-100_dp,1.0e-12_dp,'tiny direct full-success tail',relative=.true.)
    ! Extreme alternative, singleton probability, and infeasible region.
    b=power_binom_tost(0.0_dp,1.0_dp,2,0.25_dp)
    call compare(b%power,0.375_dp,1.0e-14_dp,'singleton interval')
    b=power_binom_tost(0.49_dp,0.51_dp,5)
    call check(b%status==0 .and. b%empty .and. b%power==0.0_dp,'empty region power is zero')
    b=power_ztost_prop(0.0_dp,1.0_dp,10,0.0_dp,dist='binom')
    call check(b%status==0 .and. b%power==1.0_dp .and. ieee_is_nan(b%z_low),'binomial deterministic p=0')
    b=power_ztost_prop(0.0_dp,1.0_dp,10,1.0_dp,dist='binom')
    call check(b%status==0 .and. b%power==1.0_dp,'binomial deterministic p=1')
    ! Input checks include quiet NaN under invalid FP traps.
    r=binom_test_reject_interval(-0.1_dp,10)
    call check(r%status/=0,'invalid null probability')
    r=binom_test_reject_interval(0.5_dp,0)
    call check(r%status/=0,'invalid nobs')
    r=binom_test_reject_interval(0.5_dp,100000001)
    call check(r%status/=0,'nobs exceeds supported limit')
    r=binom_test_reject_interval(0.5_dp,10,alpha=1.0_dp)
    call check(r%status/=0,'invalid alpha')
    r=binom_test_reject_interval(0.5_dp,10,alternative='bad')
    call check(r%status/=0,'invalid alternative')
    r=binom_tost_reject_interval(0.5_dp,0.4_dp,10)
    call check(r%status/=0,'reversed equivalence limits')
    b=power_binom_tost(0.3_dp,0.7_dp,100,1.1_dp)
    call check(b%status/=0,'invalid alternative proportion')
    b=power_ztost_prop(0.3_dp,0.7_dp,100,0.5_dp,dist='bad')
    call check(b%status/=0,'invalid distribution')
    b=power_ztost_prop(0.3_dp,0.7_dp,100,0.5_dp,variance_prop=-0.1_dp)
    call check(b%status/=0,'invalid variance')
    b=power_ztost_prop(0.3_dp,0.7_dp,100,0.0_dp)
    call check(b%status/=0,'normal deterministic alternative not accepted')
    b=power_binom_tost(0.3_dp,0.7_dp,100,ieee_value(0.0_dp,ieee_quiet_nan))
    call check(b%status/=0,'nonfinite alternative probability')
    b=power_ztost_prop(0.3_dp,0.7_dp,100,0.5_dp,continuity=1.0e100_dp)
    call check(b%status/=0,'excessive continuity correction')
    print '(A,3(I0,1X))','Cases R E Z: ',nr,ne,nz
    print '(A,I0,A,I0,A,ES13.5,A,ES13.5)', 'Checks: ',checks,' failures: ',fail, &
        ' max scaled error: ',maxerr,' max relative power error: ',maxrel
    if (fail/=0) error stop 'BINOMIAL POWER verification failed'
    print *, 'BINOMIAL POWER verification PASSED'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (ok) return
        fail=fail+1
        if (fail<=35) print *, 'FAIL ',ncase,' ',label,' n=',n,' family=',family,' low,upp,p,a=',low,upp,p,a
    end subroutine check

    subroutine compare(got,ref,tol,label,relative)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: ref
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        logical, intent(in), optional :: relative
        real(dp) :: err,scale
        logical :: rel
        rel=.false.; if (present(relative)) rel=relative
        if (.not.ieee_is_finite(got)) then
            call check(.false.,label); return
        end if
        scale=max(1.0_dp,abs(ref))
        if (rel) scale=max(abs(ref),1.0e-280_dp)
        err=abs(got-ref)/scale
        maxerr=max(maxerr,abs(got-ref)/max(1.0_dp,abs(ref)))
        if (rel) maxrel=max(maxrel,err)
        call check(err<=tol,label)
        if (err>tol .and. fail<=35) print *, ' got/expected/error:',got,ref,err
    end subroutine compare
end program test_binomial_power
