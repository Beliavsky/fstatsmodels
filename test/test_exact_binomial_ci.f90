! SPDX-License-Identifier: MIT
program test_exact_binomial_ci
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : proportion_confint, binom_test, proportion_interval_result, proportion_test_result
    implicit none
    type(proportion_interval_result) :: ci, reflected, intervals(0:20)
    type(proportion_test_result) :: t
    integer :: io, ios, c, n, jl, ju, ni, np, jumps, checks, fails, k, ia, ip
    real(dp) :: a, l, u, p, maxbound, maxp, tol, coverage, mass, nan
    real(dp), parameter :: levels(4) = [0.05_dp,0.2_dp,0.8_dp,0.99_dp]
    character(len=1) :: family
    ni=0; np=0; jumps=0; checks=0; fails=0; maxbound=0.0_dp; maxp=0.0_dp
    open(newunit=io,file='test/fixtures/exact_binomial_ci_reference.txt',status='old',action='read')
    do
        read(io,*,iostat=ios) family,c,n,a,l,u,jl,ju
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid exact-binomial fixture'
        if (family=='I') then
            ni=ni+1; jumps=jumps+jl+ju
            ci=proportion_confint(c,n,a,'binom_test')
            call check(ci%status==0,'interval status')
            call check(ci%lower>=0.0_dp.and.ci%upper<=1.0_dp,'parameter space')
            call check(ci%lower<=real(c,dp)/n.and.ci%upper>=real(c,dp)/n,'contains estimate')
            maxbound=max(maxbound,abs(ci%lower-l),abs(ci%upper-u))
            call check(abs(ci%lower-l)<=2.0e-10_dp,'lower bound')
            call check(abs(ci%upper-u)<=2.0e-10_dp,'upper bound')
            if (l>0.0_dp.and.l<1.0e-12_dp) call check(abs(ci%lower/l-1.0_dp)<1.0e-8_dp,'tiny lower')
            if (u>0.0_dp.and.u<1.0e-12_dp) call check(abs(ci%upper/u-1.0_dp)<1.0e-8_dp,'tiny upper')
            reflected=proportion_confint(n-c,n,a,'binom_test')
            call check(abs(ci%lower+reflected%upper-1.0_dp)<4.0e-15_dp,'reflection lower')
            call check(abs(ci%upper+reflected%lower-1.0_dp)<4.0e-15_dp,'reflection upper')
            if (c==0) call check(ci%lower==0.0_dp,'zero boundary')
            if (c==n) call check(ci%upper==1.0_dp,'one boundary')
        else if (family=='P') then
            np=np+1
            t=binom_test(c,n,a)
            call check(t%status==0,'test status')
            maxp=max(maxp,abs(t%pvalue-l))
            tol=3.0e-8_dp
            call check(abs(t%pvalue-l)<tol,'p-value absolute')
            if (l>1.0e-250_dp) call check(abs(t%pvalue/l-1.0_dp)<1.0e-5_dp,'p-value relative')
        else
            error stop 'Unknown exact-binomial fixture type'
        end if
    end do
    close(io)
    ! Directly verify coverage and containment of the inverted acceptance set.
    do n=1,20
        do ia=1,size(levels)
            a=levels(ia)
            do c=0,n
                intervals(c)=proportion_confint(c,n,a,'binom_test')
            end do
            do ip=0,100
                p=real(ip,dp)/100.0_dp
                coverage=0.0_dp
                do c=0,n
                    mass=1.0_dp
                    do k=1,c
                        mass=mass*real(n-k+1,dp)/k
                    end do
                    mass=mass*p**c*(1.0_dp-p)**(n-c)
                    t=binom_test(c,n,p)
                    ci=intervals(c)
                    if (t%pvalue>a+1e-12_dp) &
                        call check(p>=ci%lower-1e-13_dp.and.p<=ci%upper+1e-13_dp,'acceptance containment')
                    if (p>=ci%lower.and.p<=ci%upper) coverage=coverage+mass
                end do
                call check(coverage>=1.0_dp-a-1e-12_dp,'exact coverage')
            end do
        end do
    end do
    ! A disconnected accepted island beyond statsmodels' first-root endpoint.
    ci=proportion_confint(1,30,method='binom_test')
    t=binom_test(1,30,0.176_dp)
    call check(t%pvalue>0.05_dp.and.ci%upper>0.176_dp,'disconnected accepted island')
    t=binom_test(1,30,0.17_dp)
    call check(t%pvalue<0.05_dp.and.ci%upper>0.17_dp,'hull includes gap')
    ci=proportion_confint(50000000,100000000,method='binom_test')
    call check(ci%status==0.and.abs(ci%lower-0.499902_dp)<2e-7_dp,'large n lower')
    call check(abs(ci%lower+ci%upper-1.0_dp)<4e-15_dp,'large n symmetry')
    n=huge(n)
    ci=proportion_confint(1,n,method='binom_test')
    call check(ci%status==0.and.ci%lower>0.0_dp.and.ci%upper<1e-8_dp,'maximum integer n')
    ci=proportion_confint(1,100,alpha=1e-200_dp,method='binom_test')
    call check(abs(ci%lower/1e-202_dp-1.0_dp)<1e-9_dp,'tiny alpha')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    ci=proportion_confint(-1,10,method='binom_test'); call check(ci%status/=0,'invalid count')
    ci=proportion_confint(1,0,method='binom_test'); call check(ci%status/=0,'invalid n')
    ci=proportion_confint(1,10,alpha=nan,method='binom_test'); call check(ci%status/=0,'invalid alpha')
    ci=proportion_confint(1,10,alpha=1.0_dp,method='binom_test'); call check(ci%status/=0,'alpha one')
    print *, 'Exact intervals:',ni,' jump endpoints:',jumps,' p-value cases:',np
    print *, 'Checks:',checks,' failures:',fails,' max endpoint discrepancy:',maxbound,' max p-value discrepancy:',maxp
    if (fails/=0) error stop 'Exact binomial interval verification failed'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fails=fails+1
            if (fails<=20) print *, 'FAIL ',label,c,n,a,l,u,ci%lower,ci%upper
        end if
    end subroutine
end program test_exact_binomial_ci
