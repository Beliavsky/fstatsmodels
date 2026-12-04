! SPDX-License-Identifier: MIT
program test_serial_dependence
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
    use statsmodels_long_memory_diagnostics, only : automatic_portmanteau_test, automatic_portmanteau_results, &
        generalized_spectral_test, generalized_spectral_results, lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    type(automatic_portmanteau_results) :: a
    type(generalized_spectral_results) :: g, h
    real(dp), allocatable :: x(:), v(:), large(:)
    integer, allocatable :: rng_before(:), rng_after(:)
    real(dp) :: q, bw, expected(4), spec(3), err=0.0_dp, nan, inf
    integer :: io, na, ng, c, n, d, robust, adjusted, b, seed, method, lag, aic, j, nrng, checks=0
    character(len=512) :: path
    character(len=10), parameter :: methods(*)=[character(len=10)::'rademacher','mammen','normal']
    path='test/fixtures/serial_dependence_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) na,ng
    do c=1,na
        read(io,*) n,d,robust,adjusted
        read(io,*) q
        allocate(x(n),v(d))
        read(io,*) x
        read(io,*) lag,aic
        read(io,*) expected
        a=automatic_portmanteau_test(x,d,robust==1,q,adjusted==1)
        call require(a%status==lmd_success,'AQ status')
        call require(a%nobs==n.and.a%max_lag==d.and.a%lag==lag,'AQ dimensions and selected lag')
        call require(a%aic.eqv.(aic==1),'AQ penalty type')
        call require(a%robust.eqv.(robust==1),'AQ robust flag')
        call require(a%adjusted.eqv.(adjusted==1),'AQ adjusted flag')
        call near(a%penalty,expected(1),'AQ penalty')
        call near(a%statistic,expected(2),'AQ statistic')
        call near(a%pvalue,expected(3),'AQ pvalue')
        call near(a%max_z,expected(4),'AQ max z')
        read(io,*) v
        do j=1,d
            call near(a%zstat(j),v(j),'AQ z')
        end do
        read(io,*) v
        do j=1,d
            call near(a%q_path(j),v(j),'AQ path')
        end do
        read(io,*) v
        do j=1,d
            call near(a%criterion(j),v(j),'AQ criterion')
        end do
        deallocate(x,v)
    end do
    do c=1,ng
        read(io,*) n,d,b,seed,method
        read(io,*) bw
        allocate(x(n),v(d))
        read(io,*) x
        read(io,*) spec
        read(io,*) v
        g=generalized_spectral_test(x,d,bw,b,seed,methods(method))
        call require(g%status==lmd_success,'GS status')
        call require(g%nobs==n.and.g%max_lag==d.and.g%nboot==b,'GS dimensions')
        call require(g%seed==seed.and.g%wild==methods(method),'GS RNG options')
        call near(g%statistic,spec(1),'GS statistic')
        do j=1,d
            call near(g%lag_contributions(j),v(j),'GS lag contribution')
        end do
        if (b>0) then
            call near(g%pvalue,spec(2),'GS pvalue')
            call near(g%mcse,spec(3),'GS MCSE')
            deallocate(v)
            allocate(v(b))
            read(io,*) v
            do j=1,b
                call near(g%bootstrap_statistics(j),v(j),'GS bootstrap statistic')
            end do
        else
            call require(ieee_is_nan(g%pvalue).and.ieee_is_nan(g%mcse),'GS no inference')
            call require(.not.allocated(g%bootstrap_statistics),'GS no draws')
        end if
        deallocate(x,v)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    x=[0.0_dp,1.0_dp,0.5_dp,-0.75_dp,1.2_dp,0.4_dp,2.0_dp,-1.0_dp]
    a=automatic_portmanteau_test(x)
    call require(a%status==lmd_success.and.a%max_lag==size(x)-1,'AQ defaults')
    a=automatic_portmanteau_test(x,max_lag=0)
    call require(a%status==lmd_invalid,'AQ invalid lag')
    a=automatic_portmanteau_test(x,max_lag=size(x))
    call require(a%status==lmd_invalid,'AQ invalid upper lag')
    a=automatic_portmanteau_test(x,q=nan)
    call require(a%status==lmd_invalid,'AQ NaN q')
    a=automatic_portmanteau_test(x,q=-1.0_dp)
    call require(a%status==lmd_invalid,'AQ negative q')
    a=automatic_portmanteau_test([1.0_dp,1.0_dp,1.0_dp])
    call require(a%status==lmd_degenerate,'AQ constant data')
    a=automatic_portmanteau_test([1.0_dp,0.0_dp,-1.0_dp,0.0_dp],max_lag=1)
    call require(a%status==lmd_degenerate,'AQ zero product variance')
    a=automatic_portmanteau_test([1.0_dp,nan,0.0_dp])
    call require(a%status==lmd_invalid,'AQ nonfinite data')
    allocate(large(20000))
    large=0.0_dp
    a=automatic_portmanteau_test(large,max_lag=15000)
    call require(a%status==lmd_budget,'AQ budget')
    g=generalized_spectral_test(x,max_lag=0)
    call require(g%status==lmd_invalid,'GS invalid lag')
    g=generalized_spectral_test(x,bandwidth=0.0_dp)
    call require(g%status==lmd_invalid,'GS invalid bandwidth')
    g=generalized_spectral_test(x,bandwidth=inf)
    call require(g%status==lmd_invalid,'GS infinite bandwidth')
    g=generalized_spectral_test(x,nboot=-1)
    call require(g%status==lmd_invalid,'GS invalid draw count')
    g=generalized_spectral_test(x,seed=0)
    call require(g%status==lmd_invalid,'GS invalid seed')
    g=generalized_spectral_test(x,wild='bad')
    call require(g%status==lmd_invalid,'GS invalid multipliers')
    g=generalized_spectral_test([0.0_dp,1.0_dp])
    call require(g%status==lmd_invalid,'GS short series')
    g=generalized_spectral_test([1.0_dp,1.0_dp,1.0_dp])
    call require(g%status==lmd_degenerate,'GS constant data')
    g=generalized_spectral_test([1.0_dp,inf,0.0_dp])
    call require(g%status==lmd_invalid,'GS nonfinite data')
    g=generalized_spectral_test(large,nboot=0)
    call require(g%status==lmd_budget,'GS memory budget')
    g=generalized_spectral_test(large(:1000),nboot=100000)
    call require(g%status==lmd_budget,'GS work budget')
    deallocate(large)
    call random_seed(size=nrng)
    allocate(rng_before(nrng),rng_after(nrng))
    call random_seed(get=rng_before)
    g=generalized_spectral_test(x)
    h=generalized_spectral_test(x)
    call random_seed(get=rng_after)
    call require(g%status==lmd_success.and.h%status==lmd_success,'GS defaults')
    call require(g%nboot==199.and.g%max_lag==size(x)-1.and.g%wild=='mammen','GS default options')
    call require(all(rng_before==rng_after),'GS preserves global RNG')
    call require(all(g%bootstrap_statistics==h%bootstrap_statistics),'GS reproducibility')
    h=generalized_spectral_test(1000.0_dp-8.0_dp*x)
    call near(h%statistic,g%statistic,'GS affine invariance')
    call near(h%pvalue,g%pvalue,'GS affine invariance pvalue')
    h=generalized_spectral_test(x,bandwidth=1.0e100_dp,nboot=3)
    call require(h%status==lmd_success.and.h%statistic>0.0_dp,'GS extremely wide kernel')
    h=generalized_spectral_test(x,bandwidth=tiny(1.0_dp),nboot=3)
    call require(h%status==lmd_success.and.h%statistic>0.0_dp,'GS extremely narrow kernel')
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',na,' AQ, ',ng,' spectral cases; ',checks,' checks; max scaled error ',err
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
        if (.not.(delta<=2.0e-11_dp)) print *, 'got=',got,' expected=',want
        call require(delta<=2.0e-11_dp,message)
        err=max(err,delta)
    end subroutine near
end program test_serial_dependence
