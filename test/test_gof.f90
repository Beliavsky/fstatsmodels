! SPDX-License-Identifier: MIT
program test_gof
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_gof, only : gof_test_results, lilliefors, kstest_fit, &
        kstest_normal, kstest_exponential, normal_ad, anderson_statistic_normal
    implicit none
    integer, parameter :: dp=real64
    character(len=*), parameter :: dir='test/fixtures/'
    integer :: u, ios, ncases, icase, n, dist, method, st, counted
    real(dp), allocatable :: x(:)
    real(dp) :: expected(4), actual(4), ad_ref(2), max_ks, max_ad, max_known
    real(dp) :: got, mean_value, std_value, diff, v0
    type(gof_test_results) :: out, alt

    max_ks=0.0_dp
    open(newunit=u,file=dir//'gof_lilliefors_statsmodels_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing Lilliefors reference fixture'
    read(u,*,iostat=ios) ncases
    if (ios/=0) error stop 'Missing Lilliefors fixture count'
    do icase=1,ncases
        read(u,*,iostat=ios) n,dist,method
        if (ios/=0) error stop 'Bad Lilliefors case header'
        allocate(x(n))
        read(u,*,iostat=ios) x
        if (ios/=0) error stop 'Bad Lilliefors sample'
        read(u,*,iostat=ios) expected
        if (ios/=0) error stop 'Bad Lilliefors reference values'
        if (dist==0) then
            if (method==0) then
                out=lilliefors(x,'norm')
                if (mod(icase,11)==0) alt=kstest_fit(x)
            else
                out=lilliefors(x,'norm','approx')
                if (mod(icase,11)==0) alt=kstest_normal(x,'approx')
            end if
        else
            if (method==0) then
                out=lilliefors(x,'exp')
                if (mod(icase,11)==0) alt=kstest_exponential(x)
            else
                out=lilliefors(x,'exp','approx')
                if (mod(icase,11)==0) alt=kstest_exponential(x,'approx')
            end if
            if (out%pvalue_method/='table') error stop 'Exponential approx not converted to table'
        end if
        if (out%status/=0) then
            print *, icase, trim(out%message)
            error stop 'Lilliefors case unexpectedly invalid'
        end if
        actual=[out%statistic,out%pvalue,out%d_plus,out%d_minus]
        diff=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        max_ks=max(max_ks,diff)
        if (diff>3.0e-11_dp) then
            print *, 'LILLIEFORS MISMATCH',icase,'n',n,'dist',dist,'method',method,'difference',diff
            print *, 'Fortran',actual
            print *, 'statsmodels',expected
            error stop 'Lilliefors reference mismatch'
        end if
        if (mod(icase,11)==0) then
            if (alt%status/=0) error stop 'Lilliefors alias returned error'
            if (abs(alt%statistic-out%statistic)>1.0e-14_dp .or. &
                abs(alt%pvalue-out%pvalue)>1.0e-14_dp) error stop 'Lilliefors alias disagrees'
        end if
        deallocate(x)
    end do
    close(u)
    print *, 'Lilliefors reference cases',ncases,'max scaled error',max_ks

    max_ad=0.0_dp
    open(newunit=u,file=dir//'gof_normal_ad_statsmodels_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing normal Anderson-Darling fixture'
    read(u,*) ncases
    do icase=1,ncases
        read(u,*,iostat=ios) n
        if (ios/=0) error stop 'Bad normal AD header'
        allocate(x(n))
        read(u,*,iostat=ios) x
        if (ios/=0) error stop 'Bad normal AD input'
        read(u,*,iostat=ios) ad_ref
        if (ios/=0) error stop 'Bad normal AD reference'
        out=normal_ad(x)
        if (out%status/=0) then
            print *, icase,trim(out%message)
            error stop 'Unexpected normal AD failure'
        end if
        diff=maxval(abs([out%statistic,out%pvalue]-ad_ref)/(1.0_dp+abs(ad_ref)))
        max_ad=max(max_ad,diff)
        if (diff>2.0e-10_dp) then
            print *, 'ANDERSON-DARLING MISMATCH',icase,n,diff
            print *, 'Fortran',out%statistic,out%pvalue,'statsmodels',ad_ref
            error stop 'normal AD reference mismatch'
        end if
        if (mod(icase,11)==0) then
            got=anderson_statistic_normal(x,status=st)
            if (st/=0 .or. abs(got-out%statistic)>1.0e-14_dp) &
                error stop 'AD statistic function disagrees with normal_ad'
        end if
        deallocate(x)
    end do
    close(u)
    print *, 'Normal Anderson-Darling reference cases',ncases,'max scaled error',max_ad

    max_known=0.0_dp
    open(newunit=u,file=dir//'gof_anderson_known_normal_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing known-normal AD fixture'
    read(u,*) ncases
    do icase=1,ncases
        read(u,*,iostat=ios) n,mean_value,std_value
        if (ios/=0) error stop 'Bad known-normal AD header'
        allocate(x(n))
        read(u,*,iostat=ios) x
        if (ios/=0) error stop 'Bad known-normal AD input'
        read(u,*,iostat=ios) v0
        if (ios/=0) error stop 'Bad known-normal AD reference'
        got=anderson_statistic_normal(x,mean_value,std_value,st)
        if (st/=0) error stop 'Unexpected known-normal AD error'
        diff=abs(got-v0)/(1.0_dp+abs(v0))
        max_known=max(max_known,diff)
        if (diff>2.0e-10_dp) then
            print *, 'KNOWN-NORMAL AD MISMATCH',icase,n,diff,got,v0
            error stop 'Known-normal AD reference mismatch'
        end if
        deallocate(x)
    end do
    close(u)
    print *, 'Known-normal Anderson-Darling reference cases',ncases,'max scaled error',max_known

    counted=0
    out=lilliefors([1.0_dp,2.0_dp,3.0_dp])
    if (out%status==0) error stop 'Lilliefors accepted n<4 normal'
    counted=counted+1
    out=kstest_exponential([1.0_dp,2.0_dp])
    if (out%status==0) error stop 'Lilliefors accepted n<3 exponential'
    counted=counted+1
    out=lilliefors([1.0_dp,2.0_dp,3.0_dp,4.0_dp],'wrong')
    if (out%status==0) error stop 'Lilliefors accepted invalid distribution'
    counted=counted+1
    out=lilliefors([1.0_dp,2.0_dp,3.0_dp,4.0_dp],pvalmethod='wrong')
    if (out%status==0) error stop 'Lilliefors accepted invalid pvalue method'
    counted=counted+1
    out=lilliefors([1.0_dp,1.0_dp,1.0_dp,1.0_dp])
    if (out%status/=2) error stop 'Lilliefors accepted constant normal data'
    counted=counted+1
    out=lilliefors([-1.0_dp,-2.0_dp,-3.0_dp],'exp')
    if (out%status/=2) error stop 'Lilliefors accepted nonpositive exp mean'
    counted=counted+1
    out=normal_ad([1.0_dp,1.0_dp,1.0_dp,1.0_dp])
    if (out%status/=2) error stop 'Normal AD accepted constant data'
    counted=counted+1
    got=anderson_statistic_normal([1.0_dp,2.0_dp,3.0_dp],0.0_dp,0.0_dp,st)
    if (st==0) error stop 'Known-normal AD accepted zero SD'
    counted=counted+1
    got=anderson_statistic_normal([1.0_dp,2.0_dp,3.0_dp],0.0_dp,status=st)
    if (st==0) error stop 'Known-normal AD accepted missing sigma'
    counted=counted+1
    got=anderson_statistic_normal([1.0_dp,2.0_dp],status=st)
    if (st==0) error stop 'Known-normal AD accepted too few values'
    counted=counted+1
    out=normal_ad([0.0_dp, 1.0_dp, ieee_value(0.0_dp,ieee_quiet_nan), 2.0_dp])
    if (out%status==0) error stop 'Normal AD accepted NaN'
    counted=counted+1
    out=kstest_normal([0.0_dp, 1.0_dp, ieee_value(0.0_dp,ieee_quiet_nan), 2.0_dp])
    if (out%status==0) error stop 'Lilliefors accepted NaN'
    counted=counted+1
    out=normal_ad([0.01_dp,0.02_dp,0.03_dp,0.05_dp,0.09_dp,0.15_dp])
    alt=normal_ad([100.01_dp,100.02_dp,100.03_dp,100.05_dp,100.09_dp,100.15_dp])
    if (abs(out%statistic-alt%statistic)>1.0e-10_dp) error stop 'AD location invariance failed'
    counted=counted+1
    out=kstest_normal([0.01_dp,0.02_dp,0.03_dp,0.05_dp,0.09_dp,0.15_dp])
    alt=kstest_normal([100.01_dp,100.02_dp,100.03_dp,100.05_dp,100.09_dp,100.15_dp])
    if (abs(out%statistic-alt%statistic)>1.0e-10_dp) error stop 'KS location invariance failed'
    counted=counted+1
    print *, 'Validation and invariance checks',counted,'PASSED'
    print *, 'ALL goodness-of-fit checks PASSED'
end program test_gof
