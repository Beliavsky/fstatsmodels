! SPDX-License-Identifier: MIT
program test_multivariate_spectral
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_long_memory_diagnostics, only : multivariate_spectral_test, multivariate_spectral_results, &
        generalized_spectral_test, generalized_spectral_results, lmd_success, lmd_invalid, lmd_degenerate, lmd_budget
    implicit none
    type(multivariate_spectral_results) :: a, bfit
    type(generalized_spectral_results) :: old
    real(dp), allocatable :: x(:,:), omega(:,:), lag(:), draws(:), big(:,:)
    real(dp) :: bw, expected(3), err=0.0_dp, nan, discrepancy
    integer :: io, nc, c, n, p, d, b, seed, wild, method, f, ps, supplied, i, j, checks=0, total_draws=0
    character(len=512) :: path
    character(len=10), parameter :: methods(*)=[character(len=10)::'rademacher','mammen','normal']
    path='test/fixtures/multivariate_spectral_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,d,b,seed,wild,method,f,ps,supplied
        allocate(x(n,p),omega(p,f),lag(d),draws(b))
        read(io,*) bw
        read(io,*) x
        if (method==1) read(io,*) omega
        read(io,*) expected
        read(io,*) lag
        if (b>0) read(io,*) draws
        if (method==0) then
            a=multivariate_spectral_test(x,d,bw,b,seed,methods(wild))
        else if (supplied==1) then
            a=multivariate_spectral_test(x,d,bw,b,seed,methods(wild),method='projection',frequencies=omega)
        else
            a=multivariate_spectral_test(x,d,bw,b,seed,methods(wild),method='projection',nfreq=f,projection_seed=ps)
        end if
        call require(a%status==lmd_success,'status')
        call require(a%nobs==n.and.a%nvar==p.and.a%max_lag==d.and.a%nfreq==f,'dimensions')
        call require(a%nactive==count(maxval(x,dim=1)/=minval(x,dim=1)),'active columns')
        call near(a%statistic,expected(1),'statistic')
        if (bw>=1.0e5_dp.and.expected(1)>1.0e-20_dp) then
            call require(abs(a%statistic/expected(1)-1.0_dp)<2.0e-6_dp,'wide-kernel relative accuracy')
        end if
        if (b>0) then
            call near(a%pvalue,expected(2),'pvalue')
            call near(a%mcse,expected(3),'mcse')
        else
            call require(ieee_is_nan(a%pvalue).and.ieee_is_nan(a%mcse),'no inference')
        end if
        do i=1,d
            call near(a%lag_contributions(i),lag(i),'lag')
        end do
        do i=1,b
            call near(a%bootstrap_statistics(i),draws(i),'draw')
        end do
        total_draws=total_draws+b
        if (method==1) then
            do j=1,f
                do i=1,p
                    call near(a%frequencies(i,j),omega(i,j),'frequency')
                end do
            end do
        else if (p==1) then
            old=generalized_spectral_test(x(:,1),d,bw,b,seed,methods(wild))
            call require(old%status==lmd_success,'scalar reference status')
            call near(a%statistic,old%statistic,'scalar equivalence')
            do i=1,b
                call near(a%bootstrap_statistics(i),old%bootstrap_statistics(i),'scalar draw equivalence')
            end do
        end if
        deallocate(x,omega,lag,draws)
    end do
    close(io)
    ! Large projection case: no quadratic data or kernel matrix.
    allocate(big(100000,2))
    do i=1,size(big,1)
        big(i,1)=sin(0.2_dp*i); big(i,2)=cos(0.13_dp*i)
    end do
    a=multivariate_spectral_test(big,max_lag=2,nboot=0,method='projection',nfreq=8)
    call require(a%status==lmd_success.and.a%statistic>0.0_dp,'large projection')
    bfit=multivariate_spectral_test(big,max_lag=2,nboot=0)
    call require(bfit%status==lmd_budget,'large exact budget')
    deallocate(big)
    ! A genuinely multivariate projection bootstrap, with p much larger
    ! than in the dense reference cases.
    allocate(big(500,64))
    do j=1,64
        do i=1,500
            big(i,j)=sin(0.013_dp*i*j)+cos(0.017_dp*i*(j+1))
        end do
    end do
    a=multivariate_spectral_test(big,max_lag=3,bandwidth=8.0_dp,nboot=9,method='projection',nfreq=16)
    call require(a%status==lmd_success.and.a%nactive==64,'64-column projection bootstrap')
    call require(a%pvalue>=0.1_dp.and.a%pvalue<=1.0_dp,'64-column pvalue')
    bfit=multivariate_spectral_test(big,max_lag=3,bandwidth=8.0_dp,nboot=9, &
        method='projection',frequencies=a%frequencies)
    call require(bfit%status==lmd_success,'64-column frequency replay')
    call require(all(a%bootstrap_statistics==bfit%bootstrap_statistics),'identical frequency replay')
    deallocate(big)
    allocate(x(80,2))
    do i=1,80
        x(i,1)=sin(0.25_dp*i); x(i,2)=cos(0.31_dp*i)
    end do
    a=multivariate_spectral_test(x,max_lag=3,nboot=0)
    bfit=multivariate_spectral_test(x,max_lag=3,nboot=0,method='projection',nfreq=20000)
    call require(bfit%status==lmd_success,'projection convergence status')
    discrepancy=abs(bfit%statistic-a%statistic)/a%statistic
    call require(discrepancy<0.04_dp,'projection convergence')
    print '(a,es13.5)', '20,000 frequency relative approximation error: ', discrepancy
    bfit=multivariate_spectral_test(x,max_lag=3,nboot=0,method='projection',frequencies=bfit%frequencies)
    call require(bfit%status==lmd_success,'frequency replay')
    call require(abs(bfit%statistic/a%statistic-1.0_dp)<0.04_dp,'frequency replay statistic')
    a=multivariate_spectral_test(x,max_lag=0); call require(a%status==lmd_invalid,'lag invalid')
    a=multivariate_spectral_test(x,nboot=-1); call require(a%status==lmd_invalid,'bootstrap invalid')
    a=multivariate_spectral_test(x,method='bad'); call require(a%status==lmd_invalid,'method invalid')
    a=multivariate_spectral_test(x,method='projection',nfreq=0); call require(a%status==lmd_invalid,'freq invalid')
    a=multivariate_spectral_test(x,bandwidth=0.0_dp); call require(a%status==lmd_invalid,'bandwidth invalid')
    x=4.0_dp
    a=multivariate_spectral_test(x); call require(a%status==lmd_degenerate,'constant series')
    nan=ieee_value(0.0_dp,ieee_quiet_nan); x(1,1)=nan
    a=multivariate_spectral_test(x); call require(a%status==lmd_invalid,'nonfinite input')
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',nc,' cases, ',total_draws,' draws, ',checks,' checks; max error ',err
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
    subroutine near(actual,target,label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: target
        character(len=*), intent(in) :: label
        real(dp) :: delta
        delta=abs(actual-target)/max(abs(target),1.0_dp)
        err=max(err,delta)
        if (delta>2.0e-11_dp.or.ieee_is_nan(delta)) print *, 'actual/target ',actual,target
        call require(delta<=2.0e-11_dp,label)
    end subroutine near
end program test_multivariate_spectral
