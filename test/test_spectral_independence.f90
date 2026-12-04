! SPDX-License-Identifier: MIT
program test_spectral_independence
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_long_memory_diagnostics, only: spectral_independence_test, spectral_independence_results, &
        lmd_success, lmd_invalid, lmd_budget, lmd_degenerate, lmd_numerical
    implicit none
    type(spectral_independence_results) :: a,bfit
    real(dp), allocatable :: x(:,:), omega(:,:,:), lag(:), lagp(:), draws(:), big(:,:)
    real(dp) :: bw, expected(3), err=0.0_dp, nan, relerr, e(8,2), p0, w(1,2,1)
    integer :: io,nc,c,n,p,d,b,mode,f,seed,ps,supplied,i,j,k,checks=0,total_draws=0
    character(len=512) :: path
    path='test/fixtures/spectral_independence_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,d,b,mode,f,seed,ps,supplied
        allocate(x(n,p),omega(p,2,f),lag(d),lagp(d),draws(b))
        read(io,*) bw
        read(io,*) x
        if (mode==1) read(io,*) omega
        read(io,*) expected
        read(io,*) lag
        read(io,*) lagp
        if (b>0) read(io,*) draws
        if (mode==0) then
            a=spectral_independence_test(x,d,bw,b,seed)
        else if (supplied==1) then
            a=spectral_independence_test(x,d,bw,b,seed,method='projection',frequencies=omega)
        else
            a=spectral_independence_test(x,d,bw,b,seed,method='projection',nfreq=f,projection_seed=ps)
        end if
        call require(a%status==lmd_success,'status')
        call require(a%nobs==n.and.a%nvar==p.and.a%max_lag==d.and.a%nfreq==f,'dimensions')
        call require(a%nactive==count(maxval(x,dim=1)/=minval(x,dim=1)),'active columns')
        call near(a%statistic,expected(1),'statistic')
        if (expected(1)>1.0e-30_dp) then
            call require(abs(a%statistic/expected(1)-1.0_dp)<2.0e-6_dp,'relative statistic')
        end if
        if (b>0) then
            call near(a%pvalue,expected(2),'pvalue')
            call near(a%mcse,expected(3),'mcse')
        else
            call require(ieee_is_nan(a%pvalue).and.ieee_is_nan(a%mcse),'no inference')
            call require(all(ieee_is_nan(a%lag_pvalue)),'no lag inference')
        end if
        do i=1,d
            call near(a%lag_contributions(i),lag(i),'lag statistic')
            if (b>0) call near(a%lag_pvalue(i),lagp(i),'lag pvalue')
        end do
        do i=1,b
            call near(a%permutation_statistics(i),draws(i),'permutation draw')
        end do
        total_draws=total_draws+b
        if (mode==1) then
            do k=1,f
                do j=1,2
                    do i=1,p
                        call near(a%frequencies(i,j,k),omega(i,j,k),'frequency')
                    end do
                end do
            end do
        end if
        deallocate(x,omega,lag,lagp,draws)
    end do
    close(io)
    c=nc+1
    ! Replay, shifts and changes of units, and zero-frequency degeneracy.
    do i=1,8
        e(i,1)=sin(real(i,dp)); e(i,2)=cos(real(i,dp)**2)
    end do
    a=spectral_independence_test(e,max_lag=3,nperm=17)
    bfit=spectral_independence_test(100.0_dp-3.0_dp*e,max_lag=3,nperm=17)
    call require(a%status==lmd_success.and.bfit%status==lmd_success,'scale invariance status')
    call near(a%statistic,bfit%statistic,'scale invariance')
    call near(a%pvalue,bfit%pvalue,'scale invariance pvalue')
    a=spectral_independence_test(e,max_lag=2,nperm=17,method='projection',nfreq=9)
    bfit=spectral_independence_test(e,max_lag=2,nperm=17,method='projection',frequencies=a%frequencies)
    call require(a%status==lmd_success.and.bfit%status==lmd_success,'replay status')
    call require(a%statistic==bfit%statistic.and.all(a%permutation_statistics==bfit%permutation_statistics),'replay')
    w=0.0_dp
    a=spectral_independence_test(e(:,:1),max_lag=2,nperm=7,method='projection',frequencies=w)
    call require(a%status==lmd_success.and.a%statistic==0.0_dp.and.a%pvalue==1.0_dp,'zero frequency')
    ! Exact statistic is positive for a deterministic nonlinear series.
    a=spectral_independence_test(e,max_lag=2,nperm=0)
    call require(a%status==lmd_success.and.a%statistic>0.0_dp,'exact nonzero')
    bfit=spectral_independence_test(e,max_lag=2,nperm=0,method='projection',nfreq=40000)
    call require(bfit%status==lmd_success,'many projections')
    relerr=abs(bfit%statistic/a%statistic-1.0_dp)
    call require(relerr<0.04_dp,'projection convergence')
    ! Whole-row permutation for an alternating-magnitude dependent series
    ! with nearly zero lag-one sample autocorrelation.
    allocate(big(200,1))
    do i=1,200
        big(i,1)=real(1+mod(i-1,2),dp)*merge(1.0_dp,-1.0_dp,mod(i-1,4)<2)
    end do
    call require(abs(dot_product(big(:199,1),big(2:,1))/sum(big(:,1)**2))<0.01_dp,'near-zero lag-one correlation')
    a=spectral_independence_test(big,max_lag=1,nperm=99)
    call require(a%status==lmd_success.and.a%pvalue<=0.02_dp,'nonlinear serial dependence')
    deallocate(big)
    ! Closed-form m=2 Gaussian lag statistic, no dependence on centering offsets.
    allocate(big(3,1)); big(:,1)=[-1.0_dp,0.0_dp,1.0_dp]
    a=spectral_independence_test(big,max_lag=2,nperm=0)
    p0=(1.0_dp-exp(-0.75_dp))**2/(2.0_dp*acos(-1.0_dp)**2)
    call near(a%statistic,p0,'two-pair closed form')
    call near(a%lag_contributions(2),0.0_dp,'one-pair zero')
    deallocate(big)
    allocate(big(100000,2))
    do i=1,100000
        big(i,1)=sin(0.2_dp*i); big(i,2)=cos(0.13_dp*i)
    end do
    a=spectral_independence_test(big,max_lag=2,nperm=0,method='projection',nfreq=8)
    call require(a%status==lmd_success.and.a%statistic>0.0_dp,'large projection')
    a=spectral_independence_test(big,max_lag=2,nperm=0)
    call require(a%status==lmd_budget,'exact memory budget')
    deallocate(big)
    allocate(big(500,64))
    do j=1,64
        do i=1,500
            big(i,j)=sin(0.013_dp*i*j)+cos(0.017_dp*i*(j+1))
        end do
    end do
    a=spectral_independence_test(big,max_lag=3,bandwidth=8.0_dp,nperm=9,method='projection',nfreq=16)
    call require(a%status==lmd_success.and.a%statistic>0.0_dp,'64-dimensional permutation')
    deallocate(big)
    a=spectral_independence_test(e,max_lag=8); call require(a%status==lmd_invalid,'invalid lag')
    a=spectral_independence_test(e,bandwidth=0.0_dp); call require(a%status==lmd_invalid,'invalid bandwidth')
    a=spectral_independence_test(e,nperm=-1); call require(a%status==lmd_invalid,'invalid nperm')
    a=spectral_independence_test(e,seed=0); call require(a%status==lmd_invalid,'invalid seed')
    a=spectral_independence_test(e,method='oops'); call require(a%status==lmd_invalid,'invalid method')
    a=spectral_independence_test(e,nfreq=3); call require(a%status==lmd_invalid,'exact frequency')
    a=spectral_independence_test(e,method='projection',nfreq=0); call require(a%status==lmd_invalid,'invalid nfreq')
    a=spectral_independence_test(e,method='projection',frequencies=w)
    call require(a%status==lmd_invalid,'invalid frequency shape')
    a=spectral_independence_test(0.0_dp*e); call require(a%status==lmd_degenerate,'constant columns')
    nan=ieee_value(0.0_dp,ieee_quiet_nan); e(1,1)=nan
    a=spectral_independence_test(e); call require(a%status==lmd_invalid,'nonfinite input')
    print '(a,i0,a,i0,a,i0,a,es12.4,a,f9.5)', 'PASS: ',nc,' reference datasets, ',total_draws, &
        ' permutation draws, ',checks,' checks; max scaled discrepancy ',err,', projection relerr ',relerr
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',label
            error stop 1
        end if
    end subroutine require
    subroutine near(actual,ref,label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        real(dp) :: delta
        delta=abs(actual-ref)/max(1.0_dp,abs(ref))
        err=max(err,delta)
        if (.not.(delta<=3.0e-11_dp)) print *, 'actual, ref: ',actual,ref
        call require(delta<=3.0e-11_dp,label)
    end subroutine near
end program test_spectral_independence
