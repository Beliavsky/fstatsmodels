! SPDX-License-Identifier: MIT
program test_dominguez_lobato
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
    use statsmodels_long_memory_diagnostics, only : dominguez_lobato_test, dominguez_lobato_results, &
        lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    type(dominguez_lobato_results) :: a, h
    real(dp), allocatable :: x(:), v(:), large(:)
    integer, allocatable :: rng_before(:), rng_after(:)
    real(dp) :: expected(6), err=0.0_dp, nan, inf
    integer :: io, nc, c, n, p, b, seed, method, j, nrng, checks=0, counts(3)=0
    character(len=512) :: path
    character(len=10), parameter :: methods(*)=[character(len=10)::'rademacher','mammen','normal']
    character(len=10), parameter :: algs(*)=[character(len=10)::'sorted','fenwick','dominance']
    path='test/fixtures/dominguez_lobato_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,b,seed,method
        allocate(x(n),v(b))
        read(io,*) x
        read(io,*) expected
        a=dominguez_lobato_test(x,p,b,seed,methods(method))
        call require(a%status==lmd_success,'status')
        call require(a%nobs==n.and.a%nused==n-p.and.a%lags==p,'dimensions')
        call require(a%nboot==b.and.a%seed==seed.and.a%wild==methods(method),'bootstrap options')
        call require(a%algorithm==algs(min(p,3)),'algorithm')
        counts(min(p,3))=counts(min(p,3))+1
        call near(a%cvm,expected(1),'CvM statistic')
        call near(a%ks,expected(2),'KS statistic')
        if (b>0) then
            call near(a%cvm_pvalue,expected(3),'CvM pvalue')
            call near(a%ks_pvalue,expected(4),'KS pvalue')
            call near(a%cvm_mcse,expected(5),'CvM MCSE')
            call near(a%ks_mcse,expected(6),'KS MCSE')
            read(io,*) v
            do j=1,b
                call near(a%bootstrap_cvm(j),v(j),'CvM bootstrap draw')
            end do
            read(io,*) v
            do j=1,b
                call near(a%bootstrap_ks(j),v(j),'KS bootstrap draw')
            end do
        else
            call require(ieee_is_nan(a%cvm_pvalue).and.ieee_is_nan(a%ks_pvalue),'no inference')
            call require(ieee_is_nan(a%cvm_mcse).and.ieee_is_nan(a%ks_mcse),'no MCSE')
            call require(.not.allocated(a%bootstrap_cvm).and..not.allocated(a%bootstrap_ks),'no draws')
        end if
        deallocate(x,v)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    x=[0.0_dp,1.0_dp,0.5_dp,-0.75_dp,1.25_dp,0.5_dp,2.0_dp,-1.0_dp]
    a=dominguez_lobato_test(x,lags=0)
    call require(a%status==lmd_invalid,'zero lags')
    a=dominguez_lobato_test(x,lags=size(x)-2)
    call require(a%status==lmd_invalid,'too many lags')
    a=dominguez_lobato_test(x,nboot=-1)
    call require(a%status==lmd_invalid,'negative nboot')
    a=dominguez_lobato_test(x,nboot=100001)
    call require(a%status==lmd_invalid,'too many draws')
    a=dominguez_lobato_test(x,seed=0)
    call require(a%status==lmd_invalid,'zero seed')
    a=dominguez_lobato_test(x,seed=2147483647)
    call require(a%status==lmd_invalid,'invalid upper seed')
    a=dominguez_lobato_test(x,wild='unknown')
    call require(a%status==lmd_invalid,'bad multiplier')
    a=dominguez_lobato_test([1.0_dp,0.0_dp,1.0_dp])
    call require(a%status==lmd_invalid,'short series')
    a=dominguez_lobato_test([1.0_dp,1.0_dp,1.0_dp,1.0_dp])
    call require(a%status==lmd_degenerate,'constant data')
    a=dominguez_lobato_test([0.0_dp,1.0_dp,1.0_dp,1.0_dp])
    call require(a%status==lmd_degenerate,'constant aligned response')
    a=dominguez_lobato_test([nan,1.0_dp,0.0_dp,1.0_dp])
    call require(a%status==lmd_invalid,'nonfinite predictor')
    a=dominguez_lobato_test([0.0_dp,1.0_dp,inf,1.0_dp])
    call require(a%status==lmd_invalid,'nonfinite response')
    call random_seed(size=nrng)
    allocate(rng_before(nrng),rng_after(nrng))
    call random_seed(get=rng_before)
    a=dominguez_lobato_test(x)
    h=dominguez_lobato_test(x)
    call random_seed(get=rng_after)
    call require(a%status==lmd_success.and.h%status==lmd_success,'defaults')
    call require(a%nboot==199.and.a%lags==1.and.a%wild=='mammen','default options')
    call require(all(rng_before==rng_after),'global RNG unchanged')
    call require(all(a%bootstrap_cvm==h%bootstrap_cvm).and.all(a%bootstrap_ks==h%bootstrap_ks),'reproducibility')
    do p=1,4
        a=dominguez_lobato_test(x,p)
        h=dominguez_lobato_test(1000.0_dp+8.0_dp*x,p)
        call near(a%cvm,h%cvm,'positive affine invariance CvM')
        call near(a%ks,h%ks,'positive affine invariance KS')
        call near(a%cvm_pvalue,h%cvm_pvalue,'positive affine invariance CvM pvalue')
        call near(a%ks_pvalue,h%ks_pvalue,'positive affine invariance KS pvalue')
    end do
    ! Monotonic series: all lag coordinates have the same ordering. Identical
    ! aligned response samples give identical orthants for p=1 and p=2.
    allocate(large(100002))
    large=[(real(j,dp),j=1,size(large))]
    a=dominguez_lobato_test(large(2:),lags=1,nboot=3,seed=71)
    h=dominguez_lobato_test(large,lags=2,nboot=3,seed=71)
    call require(a%status==lmd_success.and.h%status==lmd_success,'large sorted/Fenwick test')
    call near(a%cvm,h%cvm,'large CvM')
    call near(a%ks,h%ks,'large KS')
    do j=1,3
        call near(a%bootstrap_cvm(j),h%bootstrap_cvm(j),'large bootstrap CvM')
        call near(a%bootstrap_ks(j),h%bootstrap_ks(j),'large bootstrap KS')
    end do
    a=dominguez_lobato_test(large,lags=3,nboot=0)
    call require(a%status==lmd_budget,'dominance memory budget')
    a=dominguez_lobato_test(large,lags=2,nboot=100000)
    call require(a%status==lmd_budget,'Fenwick work budget')
    a=dominguez_lobato_test(large(:3000),lags=3,nboot=100000)
    call require(a%status==lmd_budget,'dominance work budget')
    a=dominguez_lobato_test(large,lags=1,nboot=100000)
    call require(a%status==lmd_budget,'sorted work budget')
    deallocate(large)
    print '(a,i0,a,3(i0,1x),a,i0,a,es12.4)', 'PASS: ',nc,' datasets; algorithm counts ',counts, &
        '; ',checks,' checks; max scaled error ',err
contains
    subroutine require(ok, message)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        checks=checks+1
        if (.not.ok) then
            print *, 'Failed: ',message,' case=',c
            error stop 1
        end if
    end subroutine require
    subroutine near(got, want, message)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: message
        real(dp) :: delta
        delta=abs(got-want)/max(1.0_dp,abs(want))
        if (.not.(delta<=2.0e-10_dp)) print *, 'got=',got,' expected=',want
        call require(delta<=2.0e-10_dp,message)
        err=max(err,delta)
    end subroutine near
end program test_dominguez_lobato
