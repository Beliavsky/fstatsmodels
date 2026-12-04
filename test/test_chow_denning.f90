! SPDX-License-Identifier: MIT
program test_chow_denning
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_long_memory_diagnostics, only: chow_denning_test, chow_denning_results, maximum_modulus_sf, &
        variance_ratio_test, variance_ratio_results, lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    type(chow_denning_results) :: r,s
    type(variance_ratio_results) :: single
    real(dp), allocatable :: x(:),peaks(:),big(:)
    integer, allocatable :: lags(:),rng_before(:),rng_after(:)
    real(dp) :: expected(7),joint(3),err=0.0_dp,tail,nan
    integer :: io,ncases,c,n,k,b,seed,method,ir,valid,i,nchecks=0,nrng
    character(len=512) :: path
    character(len=10), parameter :: methods(*)=[character(len=10)::'rademacher','mammen','normal']
    path='test/fixtures/chow_denning_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) ncases
    do c=1,ncases
        read(io,*) n,k,ir,b,seed,method,valid
        allocate(x(n),lags(k),peaks(b))
        read(io,*) x
        read(io,*) lags
        read(io,*) joint
        r=chow_denning_test(x,lags,robust=ir==1,nboot=b,seed=seed,wild=methods(method))
        call require(r%status==lmd_success,'joint status')
        call require(all(r%lags==lags),'horizon order')
        call require(r%nvalid==valid.and.r%nfailed==b-valid,'valid bootstrap count')
        call require(r%worst_lag==lags(maxloc(abs(r%zstat),dim=1)),'worst lag')
        call near(r%statistic,joint(1),'joint statistic')
        call near(r%pvalue,joint(2),'joint asymptotic p')
        if (b>0) then
            call near(r%bootstrap_pvalue,joint(3),'joint bootstrap p')
            call near(r%bootstrap_mcse,sqrt(joint(3)*(1-joint(3))/real(valid+1,dp)),'mcse')
        else
            call require(ieee_is_nan(r%bootstrap_pvalue),'no bootstrap p')
            call require(.not.allocated(r%bootstrap_max),'no bootstrap allocation')
        end if
        do i=1,k
            read(io,*) expected
            call near(r%ratio(i),expected(1),'ratio')
            call near(r%variance(i),expected(2),'variance')
            call near(r%zstat(i),expected(3),'zstat')
            call near(r%individual_pvalue(i),expected(4),'individual p')
            call near(r%adjusted_pvalue(i),expected(5),'adjusted p')
            call require(r%adjusted_pvalue(i)>=r%individual_pvalue(i),'asymptotic adjustment')
            single=variance_ratio_test(x,lags(i),robust=ir==1)
            call require(single%status==lmd_success,'single status')
            call near(r%zstat(i),single%statistic,'single compatibility')
            if (b>0) then
                call near(r%bootstrap_individual_pvalue(i),expected(6),'bootstrap individual')
                call near(r%bootstrap_adjusted_pvalue(i),expected(7),'bootstrap adjusted')
                call require(r%bootstrap_adjusted_pvalue(i)>=r%bootstrap_individual_pvalue(i),'bootstrap adjustment')
            end if
        end do
        if (b>0) then
            read(io,*) peaks
            do i=1,b
                if (peaks(i)<0.0_dp) then
                    call require(ieee_is_nan(r%bootstrap_max(i)),'failed draw NaN')
                else
                    call near(r%bootstrap_max(i),peaks(i),'bootstrap maximum')
                end if
            end do
        end if
        deallocate(x,lags,peaks)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    x=[1.0_dp,4.0_dp,2.0_dp,7.0_dp,-2.0_dp,3.0_dp]
    r=chow_denning_test(x,[2,3],nboot=101,seed=69)
    call random_seed(size=nrng)
    allocate(rng_before(nrng),rng_after(nrng))
    call random_seed(get=rng_before)
    s=chow_denning_test(x,[3,2],nboot=101,seed=69)
    call random_seed(get=rng_after)
    call require(all(rng_before==rng_after),'global RNG unchanged')
    call require(r%status==lmd_success.and.s%status==lmd_success,'repeat status')
    call require(all(r%bootstrap_max==s%bootstrap_max),'seed and horizon permutation invariance')
    call near(r%pvalue,s%pvalue,'permuted joint p')
    r=chow_denning_test(x,[2]); single=variance_ratio_test(x,2)
    call near(r%pvalue,single%pvalue,'single horizon p')
    call near(maximum_modulus_sf(0.0_dp,10),1.0_dp,'zero tail')
    call near(maximum_modulus_sf(-1.0_dp,10),1.0_dp,'negative argument')
    call near(maximum_modulus_sf(ieee_value(0.0_dp,ieee_positive_inf),10),0.0_dp,'infinite argument')
    call require(ieee_is_nan(maximum_modulus_sf(nan,1)),'NaN argument')
    call require(ieee_is_nan(maximum_modulus_sf(1.0_dp,0)),'invalid k')
    tail=erfc(25.0_dp/sqrt(2.0_dp))
    call require(tail>0.0_dp,'representable tiny tail')
    call near(maximum_modulus_sf(25.0_dp,100)/tail,100.0_dp,'stable extreme tail')
    r=chow_denning_test(x,[2,2]); call require(r%status==lmd_invalid,'duplicate lag')
    r=chow_denning_test(x,[1]); call require(r%status==lmd_invalid,'lag too short')
    r=chow_denning_test(x,[6]); call require(r%status==lmd_invalid,'lag too long')
    r=chow_denning_test(x,[integer::]); call require(r%status==lmd_invalid,'empty lags')
    r=chow_denning_test(x,[2],wild='other'); call require(r%status==lmd_invalid,'invalid multiplier')
    r=chow_denning_test(x,[2],seed=0); call require(r%status==lmd_invalid,'zero seed')
    r=chow_denning_test(x,[2],seed=2147483647); call require(r%status==lmd_invalid,'modulus seed')
    r=chow_denning_test(x,[2],nboot=-1); call require(r%status==lmd_invalid,'negative reps')
    r=chow_denning_test(x,[2],nboot=100001); call require(r%status==lmd_invalid,'too many reps')
    r=chow_denning_test([1.0_dp,1.0_dp,1.0_dp],[2]); call require(r%status==lmd_degenerate,'constant returns')
    x(1)=nan; r=chow_denning_test(x,[2]); call require(r%status==lmd_invalid,'NaN returns')
    allocate(big(5000)); big=1.0_dp
    r=chow_denning_test(big,[2,4999],nboot=1000); call require(r%status==lmd_budget,'work guard')
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' datasets, ',nchecks,' checks; max scaled error ',err
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        nchecks=nchecks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',label
            error stop 1
        end if
    end subroutine require
    subroutine near(got,want,label)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: label
        real(dp) :: e
        e=abs(got-want)/max(1.0_dp,abs(want))
        if (.not.(e<=2.0e-10_dp)) print *, 'got, expected, scaled error: ',got,want,e
        call require(e<=2.0e-10_dp,label)
        err=max(err,e)
    end subroutine near
end program test_chow_denning
