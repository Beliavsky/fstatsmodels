! SPDX-License-Identifier: MIT
program test_hp_one_sided
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels, only : hpfilter, filter_results
    use statsmodels_tsa, only : hp_tsa=>hpfilter
    implicit none
    type(filter_results) :: r, prefix, two_sided
    real(dp), allocatable :: x(:),c(:),t(:)
    real(dp) :: lambda,scale,maxerr,err,refmax,nan,inf,empty(0),maxsmall
    integer :: io, nc, ic,n,i,j,checks,fail,prefix_checks
    checks=0; fail=0; maxerr=0.0_dp; maxsmall=0.0_dp; prefix_checks=0
    open(newunit=io,file='test/fixtures/hp_one_sided_reference.txt',status='old',action='read')
    read(io,*) nc
    do ic=1,nc
        read(io,*) n,lambda,scale
        allocate(x(n),c(n),t(n))
        read(io,*) x
        read(io,*) c
        read(io,*) t
        r=hpfilter(x,lambda,one_sided=.true.)
        call check(r%status==0,'status')
        if (r%status/=0) then
            print *, trim(r%message)
            deallocate(x,c,t)
            cycle
        end if
        call check(r%first_index==1 .and. r%last_index==n,'indices')
        call check(all(r%cycle(:min(2,n))==0.0_dp),'initial cycle exactly zero')
        call check(all(r%trend(:min(2,n))==x(:min(2,n))),'initial trend exact')
        call check(all(ieee_is_finite(r%cycle)) .and. all(ieee_is_finite(r%trend)),'finite outputs')
        do i=1,n
            call compare(r%trend(i)/scale,t(i),'trend')
            call compare(r%cycle(i)/scale,c(i),'cycle')
            call compare(r%trend(i)/scale+r%cycle(i)/scale,x(i)/scale,'reconstruction')
        end do
        if (lambda<1e-5_dp .and. n>=3) then
            refmax=maxval(abs(c))
            if (refmax>0.0_dp) then
                err=maxval(abs(r%cycle/scale-c))/refmax
                maxsmall=max(maxsmall,err)
                call check(err<2e-12_dp,'tiny lambda relative cycle')
            end if
        end if
        ! Prefix fit must agree bit-for-bit; future scale may be very different.
        do j=1,n
            prefix=hpfilter(x(:j),lambda,one_sided=.true.)
            call check(prefix%status==0,'prefix status')
            call check(all(prefix%trend==r%trend(:j)) .and. all(prefix%cycle==r%cycle(:j)),'causality')
            if (j>=3 .and. lambda>=1e-8_dp .and. lambda<=129600.0_dp .and. scale==1.0_dp) then
                two_sided=hpfilter(x(:j),lambda)
                call check(two_sided%status==0,'batch prefix status')
                call check(abs(two_sided%trend(j)-r%trend(j))<=4e-9_dp*(1.0_dp+abs(r%trend(j))), &
                    'two-sided endpoint identity')
                prefix_checks=prefix_checks+1
            end if
        end do
        prefix=hp_tsa(x,lambda,one_sided=.true.)
        call check(prefix%status==0 .and. all(prefix%trend==r%trend),'TSA reexport')
        deallocate(x,c,t)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    r=hpfilter(empty,one_sided=.true.); call check(r%status/=0,'empty')
    r=hpfilter([1.0_dp,nan],one_sided=.true.); call check(r%status/=0,'NaN input')
    r=hpfilter([inf],one_sided=.true.); call check(r%status/=0,'infinite input')
    r=hpfilter([1.0_dp],lamb=nan,one_sided=.true.); call check(r%status/=0,'NaN lambda')
    r=hpfilter([1.0_dp],lamb=inf,one_sided=.true.); call check(r%status/=0,'infinite lambda')
    r=hpfilter([1.0_dp],lamb=0.0_dp,one_sided=.true.); call check(r%status/=0,'zero lambda')
    r=hpfilter([1.0_dp],lamb=-1.0_dp,one_sided=.true.); call check(r%status/=0,'negative lambda')
    r=hpfilter([1.0_dp,2.0_dp],lamb=0.0_dp); call check(r%status==0,'legacy zero lambda')
    r=hpfilter([1.0_dp,2.0_dp,3.0_dp],one_sided=.false.)
    prefix=hpfilter([1.0_dp,2.0_dp,3.0_dp]); call check(all(r%trend==prefix%trend),'default compatibility')
    r=hpfilter([-huge(1.0_dp),huge(1.0_dp),huge(1.0_dp)],one_sided=.true.)
    call check(r%status/=0,'unrepresentable output')
    ! Long affine series, no repeated prefix fits required by the new algorithm.
    n=1000000
    allocate(x(n))
    do i=1,n
        x(i)=real(i,dp)*0.125_dp
    end do
    r=hpfilter(x,one_sided=.true.)
    call check(r%status==0,'large series status')
    call check(maxval(abs(r%cycle))<1e-8_dp,'large affine cycle')
    call check(maxval(abs(r%trend-x))<1e-8_dp,'large affine trend')
    print *, 'HP series=',nc,' checks=',checks,' batch prefix checks=',prefix_checks
    print *, 'Max scaled error=',maxerr,' max tiny lambda relative error=',maxsmall
    if (fail/=0) then
        print *, 'Failures=',fail
        error stop 'One-sided HP tests failed'
    end if
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            if (fail<=20) print *, 'FAIL case',ic,trim(label),lambda,scale
        end if
    end subroutine check

    subroutine compare(got,ref,label)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        err=abs(got-ref)/(1.0_dp+abs(ref))
        maxerr=max(maxerr,err)
        call check(ieee_is_finite(got) .and. err<3e-12_dp,label)
    end subroutine compare
end program test_hp_one_sided
