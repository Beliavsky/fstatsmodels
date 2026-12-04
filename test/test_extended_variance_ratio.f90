! SPDX-License-Identifier: MIT
program test_extended_variance_ratio
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_long_memory_diagnostics, only : wright_variance_ratio_test, wright_vr_results, &
        automatic_variance_ratio_test, automatic_vr_results, quadratic_spectral_kernel, &
        lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    type(wright_vr_results) :: r,s
    type(automatic_vr_results) :: a,b
    real(dp), allocatable :: x(:),peaks(:),ordered(:),big(:)
    integer, allocatable :: lags(:),rng_before(:),rng_after(:)
    real(dp) :: joint(3),expected(4),avr(6),opts(2),draw(2),err=0.0_dp,nan,inf,loc,tmp
    integer :: io,nw,na,c,n,k,method,nsim,seed,iexact,ties,ndraw,i,j,nb,ifft,nvalid,nrng,nchecks=0
    character(len=512) :: path
    character(len=2), parameter :: wmethods(*)=['r1','r2','s1','s2']
    character(len=10), parameter :: amethods(*)=[character(len=10)::'rademacher','mammen','normal']
    path='test/fixtures/extended_variance_ratio_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nw,na
    do c=1,nw
        read(io,*) n,k,method,nsim,seed,iexact,ties,ndraw
        allocate(x(n),lags(k),peaks(ndraw))
        read(io,*) joint; read(io,*) x; read(io,*) lags
        loc=joint(1)
        if (method==3) then
            r=wright_variance_ratio_test(x,lags,wmethods(method),nsim=nsim,seed=seed,exact=iexact==1,location=loc)
        else
            r=wright_variance_ratio_test(x,lags,wmethods(method),nsim=nsim,seed=seed,exact=iexact==1)
        end if
        call require(r%status==lmd_success,'Wright status')
        call require(r%method==wmethods(method).and.r%nties==ties,'method/ties')
        call require(all(r%lags==lags).and.r%nsim==ndraw,'lags/draw count')
        call near(r%statistic,joint(2),'joint statistic')
        call require(r%worst_lag==lags(maxloc(abs(r%zstat),dim=1)),'worst lag')
        if (ndraw>0) then
            call near(r%pvalue,joint(3),'joint pvalue')
            if (iexact==1) then
                call near(r%mcse,0.0_dp,'exact mcse')
            else
                call near(r%mcse,sqrt(joint(3)*(1.0_dp-joint(3))/real(ndraw+1,dp)),'MCSE')
            end if
        else
            call require(ieee_is_nan(r%pvalue).and.ieee_is_nan(r%mcse),'no simulation pvalue')
            call require(.not.allocated(r%null_max),'no simulation allocation')
        end if
        do i=1,k
            read(io,*) expected
            call near(r%ratio(i),expected(1),'Wright ratio')
            call near(r%zstat(i),expected(2),'Wright z')
            if (ndraw>0) then
                call near(r%pvalues(i),expected(3),'Wright individual p')
                call near(r%adjusted_pvalues(i),expected(4),'Wright adjusted p')
                call require(r%adjusted_pvalues(i)>=r%pvalues(i),'Wright multiplicity')
            else
                call require(ieee_is_nan(r%pvalues(i)).and.ieee_is_nan(r%adjusted_pvalues(i)), 'no individual p')
            end if
        end do
        if (ndraw>0) then
            read(io,*) peaks
            ordered=r%null_max
            if (iexact==1) then
                ! Small reference enumerations; compare sorted empirical distributions.
                do i=2,ndraw
                    tmp=ordered(i); j=i-1
                    do while(j>=1)
                        if (ordered(j)<=tmp) exit
                        ordered(j+1)=ordered(j); j=j-1
                    end do
                    ordered(j+1)=tmp
                end do
            end if
            do i=1,ndraw
                call near(ordered(i),peaks(i),'Wright null maximum')
            end do
        end if
        deallocate(x,lags,peaks)
    end do
    do c=nw+1,nw+na
        read(io,*) n,nb,seed,method,ifft,nvalid
        allocate(x(n))
        read(io,*) opts; read(io,*) x; read(io,*) avr
        if (opts(1)==0.0_dp) then
            a=automatic_variance_ratio_test(x,nboot=nb,seed=seed,wild=amethods(method),fft=ifft==1)
        else
            a=automatic_variance_ratio_test(x,bandwidth=opts(1),nboot=nb,seed=seed,wild=amethods(method),fft=ifft==1)
        end if
        call require(a%status==lmd_success,'AVR status')
        call require(a%automatic.eqv.(opts(1)==0.0_dp),'AVR automatic flag')
        call require(a%fft.eqv.(ifft==1),'AVR FFT flag')
        call near(a%bandwidth,avr(1),'AVR bandwidth')
        call near(a%ratio,avr(2),'AVR ratio')
        call near(a%statistic,avr(3),'AVR statistic')
        call near(a%pilot_ar1,avr(4),'AVR pilot')
        call near(a%ratio_minus_one,avr(5),'AVR ratio minus one')
        call near(a%pvalue,avr(6),'AVR asymptotic p')
        call require(a%nvalid==nvalid.and.a%nfailed==nb-nvalid,'AVR valid draws')
        if (nb>0) then
            call near(a%bootstrap_pvalue,opts(2),'AVR bootstrap p')
            call near(a%bootstrap_mcse,sqrt(opts(2)*(1.0_dp-opts(2))/real(nvalid+1,dp)),'AVR MCSE')
            do i=1,nb
                read(io,*) draw
                if (draw(1)<0.0_dp) then
                    call require(ieee_is_nan(a%bootstrap_statistics(i)).and.ieee_is_nan(a%bootstrap_bandwidths(i)), &
                        'AVR failed draw')
                else
                    call near(a%bootstrap_bandwidths(i),draw(1),'AVR draw bandwidth')
                    call near(a%bootstrap_statistics(i),draw(2),'AVR draw statistic')
                end if
            end do
        else
            call require(ieee_is_nan(a%bootstrap_pvalue).and..not.allocated(a%bootstrap_statistics),'AVR no bootstrap')
        end if
        ! Verify direct versus FFT paths independently of fixture selection.
        b=automatic_variance_ratio_test(x,bandwidth=a%bandwidth,fft=ifft==0)
        call require(b%status==lmd_success,'AVR alternative FFT status')
        call near(b%ratio,a%ratio,'AVR direct FFT agreement')
        call near(b%statistic,a%statistic,'AVR direct FFT statistic')
        deallocate(x)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan); inf=ieee_value(0.0_dp,ieee_positive_inf)
    x=[-2.0_dp,3.0_dp,-1.0_dp,5.0_dp,-4.0_dp,7.0_dp]
    call random_seed(size=nrng); allocate(rng_before(nrng),rng_after(nrng))
    call random_seed(get=rng_before)
    r=wright_variance_ratio_test(x,[2,3],method='r2',nsim=201,seed=11)
    s=wright_variance_ratio_test(x,[3,2],method='r2',nsim=201,seed=11)
    call require(r%status==lmd_success.and.s%status==lmd_success,'Wright repeat status')
    call require(all(r%null_max==s%null_max),'Wright seeded horizon order invariance')
    call near(r%pvalue,s%pvalue,'Wright joint p invariance')
    s=wright_variance_ratio_test(3.0_dp*x+42.0_dp,[2,3],method='r2',nsim=201,seed=11)
    call require(all(r%null_max==s%null_max),'Wright monotone transform invariance')
    r=wright_variance_ratio_test(x,[2],method='s1',exact=.true.)
    s=wright_variance_ratio_test(-x,[2],method='s1',exact=.true.)
    call near(r%pvalue,s%pvalue,'sign reversal invariance')
    a=automatic_variance_ratio_test(x,nboot=201,seed=11,wild='normal')
    b=automatic_variance_ratio_test(3.0_dp*x+42.0_dp,nboot=201,seed=11,wild='normal')
    call require(a%status==lmd_success.and.b%status==lmd_success,'AVR repeat status')
    call near(a%statistic,b%statistic,'AVR scale and location invariance')
    call near(a%bootstrap_pvalue,b%bootstrap_pvalue,'AVR bootstrap invariance')
    call random_seed(get=rng_after)
    call require(all(rng_before==rng_after),'global RNG preserved')
    call near(quadratic_spectral_kernel(0.0_dp),1.0_dp,'QS zero')
    call near(quadratic_spectral_kernel(1.0e-10_dp),1.0_dp,'QS tiny')
    call near(quadratic_spectral_kernel(0.5_dp),quadratic_spectral_kernel(-0.5_dp),'QS even')
    call near(quadratic_spectral_kernel(inf),0.0_dp,'QS infinity')
    call require(ieee_is_nan(quadratic_spectral_kernel(nan)),'QS NaN')
    r=wright_variance_ratio_test(x,[2,2]); call require(r%status==lmd_invalid,'duplicate lag')
    r=wright_variance_ratio_test(x,[1]); call require(r%status==lmd_invalid,'short lag')
    r=wright_variance_ratio_test(x,[6]); call require(r%status==lmd_invalid,'long lag')
    r=wright_variance_ratio_test(x,[integer::]); call require(r%status==lmd_invalid,'empty lags')
    r=wright_variance_ratio_test(x,[2],method='other'); call require(r%status==lmd_invalid,'invalid method')
    r=wright_variance_ratio_test(x,[2],location=1.0_dp); call require(r%status==lmd_invalid,'rank location')
    r=wright_variance_ratio_test(x,[2],method='s1',location=nan); call require(r%status==lmd_invalid,'NaN location')
    r=wright_variance_ratio_test(x,[2],method='s1',location=x(1)); call require(r%status==lmd_invalid,'sign atom')
    r=wright_variance_ratio_test(x,[2],seed=0); call require(r%status==lmd_invalid,'seed zero')
    r=wright_variance_ratio_test(x,[2],nsim=-1); call require(r%status==lmd_invalid,'negative draws')
    r=wright_variance_ratio_test(x,[2],nsim=100001); call require(r%status==lmd_invalid,'too many draws')
    r=wright_variance_ratio_test([1.0_dp,1.0_dp,1.0_dp],[2]); call require(r%status==lmd_degenerate,'rank constant')
    r=wright_variance_ratio_test([1.0_dp,1.0_dp,1.0_dp],[2],method='s1',exact=.true.)
    call require(r%status==lmd_success,'constant positive signs testable')
    r=wright_variance_ratio_test([1.0_dp,1.0_dp,1.0_dp],[2],method='s2')
    call require(r%status==lmd_degenerate,'estimated location constant')
    a=automatic_variance_ratio_test(x,bandwidth=0.0_dp); call require(a%status==lmd_invalid,'zero bandwidth')
    a=automatic_variance_ratio_test(x,bandwidth=7.0_dp); call require(a%status==lmd_invalid,'large bandwidth')
    a=automatic_variance_ratio_test(x,bandwidth=inf); call require(a%status==lmd_invalid,'infinite bandwidth')
    a=automatic_variance_ratio_test(x,nboot=-1); call require(a%status==lmd_invalid,'negative bootstrap count')
    a=automatic_variance_ratio_test(x,nboot=100001); call require(a%status==lmd_invalid,'too many bootstrap draws')
    a=automatic_variance_ratio_test(x,wild='other'); call require(a%status==lmd_invalid,'invalid multiplier')
    a=automatic_variance_ratio_test(x,seed=2147483647); call require(a%status==lmd_invalid,'invalid seed')
    a=automatic_variance_ratio_test([1.0_dp,1.0_dp,1.0_dp]); call require(a%status==lmd_degenerate,'AVR constant')
    x(1)=nan
    r=wright_variance_ratio_test(x,[2]); call require(r%status==lmd_invalid,'Wright NaN')
    a=automatic_variance_ratio_test(x); call require(a%status==lmd_invalid,'AVR NaN')
    allocate(big(5000)); big=1.0_dp
    r=wright_variance_ratio_test(big,[2],exact=.true.); call require(r%status==lmd_budget,'rank exact budget')
    r=wright_variance_ratio_test(big,[2],method='s1',exact=.true.); call require(r%status==lmd_budget,'sign exact budget')
    r=wright_variance_ratio_test(big,[2],nsim=100000); call require(r%status==lmd_budget,'simulation budget')
    a=automatic_variance_ratio_test(big,nboot=1000,fft=.false.); call require(a%status==lmd_budget,'direct work guard')
    a=automatic_variance_ratio_test(big,nboot=1000,fft=.true.); call require(a%status==lmd_budget,'FFT work guard')
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nw,' Wright + ',na,' AVR datasets, ',nchecks, &
        ' checks; max scaled error ',err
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
end program test_extended_variance_ratio
