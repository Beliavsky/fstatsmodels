! SPDX-License-Identifier: MIT
! Independent Python statsmodels 0.14.6 regression fixtures for weightstats.
program test_weightstats
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_weightstats
    implicit none
    integer, parameter :: dp=real64
    integer :: count_cases
    real(dp) :: max_scaled_error
    count_cases=0
    max_scaled_error=0.0_dp
    call test_descriptive()
    call test_one_sample()
    call test_two_sample()
    call test_paired()
    call test_covariance()
    call test_invalid()
    print '(a,i0,a,es12.4)', 'WEIGHTSTATS PASSED: ', count_cases, &
        ' Python reference cases; max scaled difference=', max_scaled_error
contains
    subroutine compare(actual,expected,section,index,field)
        real(dp), intent(in) :: actual,expected !! Numeric value and independent reference
        character(len=*), intent(in) :: section,field !! Test kind and named output
        integer, intent(in) :: index !! Case identifier
        real(dp) :: err
        if (abs(expected)>1.0e299_dp) then
            if (ieee_is_finite(actual)) then
                print *, 'Expected infinity:', section,index,field,actual,expected
                error stop 1
            end if
            if ((actual<0.0_dp) .neqv. (expected<0.0_dp)) error stop 'Wrong infinity sign'
            return
        end if
        if (.not.ieee_is_finite(actual)) then
            print *, 'Nonfinite:', section,index,field
            error stop 1
        end if
        err=abs(actual-expected)/(1.0_dp+abs(expected))
        max_scaled_error=max(err,max_scaled_error)
        if (err>2.0e-8_dp) then
            print *, 'Mismatch:', section,index,field,actual,expected,err
            error stop 1
        end if
    end subroutine

    subroutine ok(status,section,index)
        integer, intent(in) :: status,index
        character(len=*), intent(in) :: section
        if (status/=0) then
            print *, 'Failure:',section,index,' status=',status
            error stop 1
        end if
    end subroutine

    subroutine test_descriptive()
        type(weighted_stats_result) :: d
        type(weighted_quantile_result) :: q
        real(dp) :: ddof,expected(6),qref(7)
        real(dp), parameter :: probs(7)=[0.0_dp,0.1_dp,0.25_dp,0.5_dp,0.75_dp,0.9_dp,1.0_dp]
        real(dp), allocatable :: x(:),w(:)
        integer :: u,nc,i,n,j
        open(newunit=u,file='test/fixtures/weightstats_descriptive.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,ddof
            allocate(x(n),w(n))
            read(u,*) x; read(u,*) w; read(u,*) expected; read(u,*) qref
            d=descrstatsw(x,w,ddof)
            call ok(d%status,'descriptive',i)
            call compare(d%nobs,expected(1),'descriptive',i,'nobs')
            call compare(d%mean,expected(2),'descriptive',i,'mean')
            call compare(d%variance,expected(3),'descriptive',i,'variance')
            call compare(d%std,expected(4),'descriptive',i,'std')
            call compare(d%std_mean,expected(5),'descriptive',i,'std_mean')
            call compare(d%sumsquares,expected(6),'descriptive',i,'sumsquares')
            q=weighted_quantile(x,w,probs)
            call ok(q%status,'quantile',i)
            do j=1,7
                call compare(q%quantiles(j),qref(j),'quantile',i,'quantile')
            end do
            count_cases=count_cases+1
            deallocate(x,w)
        end do
        close(u)
    end subroutine

    subroutine test_one_sample()
        type(weighted_test_result) :: t
        type(weighted_interval_result) :: ci
        type(weighted_tost_result) :: tost
        character(len=12) :: alt
        character(len=12), parameter :: alternatives(3)=[character(len=12) :: 'two-sided','larger','smaller']
        real(dp) :: val,alpha,low,upp,expected(12)
        real(dp), allocatable :: x(:),w(:)
        integer :: u,nc,i,n,kalt,it
        open(newunit=u,file='test/fixtures/weightstats_one_sample.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,kalt,it,val,alpha,low,upp
            allocate(x(n),w(n))
            read(u,*) x; read(u,*) w; read(u,*) expected
            alt=alternatives(kalt+1)
            t=weighted_mean_test(x,w,val,alt,it==1)
            ci=weighted_mean_interval(x,w,alpha,alt,it==1)
            tost=weighted_mean_tost(x,low,upp,w,it==1)
            call ok(t%status,'one_sample_test',i)
            call ok(ci%status,'one_sample_ci',i)
            call ok(tost%status,'one_sample_tost',i)
            call compare(t%statistic,expected(1),'one_sample',i,'stat')
            call compare(t%pvalue,expected(2),'one_sample',i,'p')
            call compare(t%df,expected(3),'one_sample',i,'df')
            call compare(t%difference,expected(4),'one_sample',i,'mean')
            call compare(t%stderr,expected(5),'one_sample',i,'se')
            call compare(ci%lower,expected(6),'one_sample',i,'ci_low')
            call compare(ci%upper,expected(7),'one_sample',i,'ci_upp')
            call compare(tost%pvalue,expected(8),'one_sample',i,'tost_p')
            call compare(tost%statistic_low,expected(9),'one_sample',i,'tost_low_stat')
            call compare(tost%statistic_upp,expected(10),'one_sample',i,'tost_upp_stat')
            call compare(tost%pvalue_low,expected(11),'one_sample',i,'tost_low_p')
            call compare(tost%pvalue_upp,expected(12),'one_sample',i,'tost_upp_p')
            count_cases=count_cases+1
            deallocate(x,w)
        end do
        close(u)
    end subroutine

    subroutine test_two_sample()
        type(weighted_test_result) :: t
        type(weighted_interval_result) :: ci
        type(weighted_tost_result) :: tost
        character(len=12), parameter :: alternatives(3)=[character(len=12) :: 'two-sided','larger','smaller']
        character(len=12), parameter :: usevars(2)=[character(len=12) :: 'pooled','unequal']
        real(dp) :: val,alpha,low,upp,expected(12)
        real(dp), allocatable :: x1(:),x2(:),w1(:),w2(:)
        integer :: u,nc,i,n1,n2,kalt,kv,it
        open(newunit=u,file='test/fixtures/weightstats_two_sample.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n1,n2,kalt,kv,it,val,alpha,low,upp
            allocate(x1(n1),x2(n2),w1(n1),w2(n2))
            read(u,*) x1; read(u,*) w1; read(u,*) x2; read(u,*) w2
            read(u,*) expected
            t=weighted_compare(x1,x2,w1,w2,alternatives(kalt+1),usevars(kv+1),val,it==1)
            ci=weighted_compare_interval(x1,x2,w1,w2,alpha,alternatives(kalt+1),usevars(kv+1),it==1)
            tost=weighted_compare_tost(x1,x2,low,upp,w1,w2,usevars(kv+1),it==1)
            call ok(t%status,'two_sample_test',i)
            call ok(ci%status,'two_sample_ci',i)
            call ok(tost%status,'two_sample_tost',i)
            call compare(t%statistic,expected(1),'two_sample',i,'stat')
            call compare(t%pvalue,expected(2),'two_sample',i,'p')
            call compare(t%df,expected(3),'two_sample',i,'df')
            call compare(t%difference,expected(4),'two_sample',i,'diff')
            call compare(t%stderr,expected(5),'two_sample',i,'se')
            call compare(ci%lower,expected(6),'two_sample',i,'ci_low')
            call compare(ci%upper,expected(7),'two_sample',i,'ci_upp')
            call compare(tost%pvalue,expected(8),'two_sample',i,'tost_p')
            call compare(tost%statistic_low,expected(9),'two_sample',i,'tost_low_stat')
            call compare(tost%statistic_upp,expected(10),'two_sample',i,'tost_upp_stat')
            call compare(tost%pvalue_low,expected(11),'two_sample',i,'tost_low_p')
            call compare(tost%pvalue_upp,expected(12),'two_sample',i,'tost_upp_p')
            count_cases=count_cases+1
            deallocate(x1,x2,w1,w2)
        end do
        close(u)
    end subroutine

    subroutine test_paired()
        type(weighted_tost_result) :: tost
        real(dp) :: low,upp,expected(6)
        real(dp), allocatable :: x1(:),x2(:),w(:)
        integer :: u,nc,i,n
        open(newunit=u,file='test/fixtures/weightstats_paired.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,low,upp
            allocate(x1(n),x2(n),w(n))
            read(u,*) x1; read(u,*) x2; read(u,*) w
            read(u,*) expected
            tost=weighted_paired_tost(x1,x2,low,upp,w)
            call ok(tost%status,'paired',i)
            call compare(tost%pvalue,expected(1),'paired',i,'p')
            call compare(tost%statistic_low,expected(2),'paired',i,'statlow')
            call compare(tost%statistic_upp,expected(3),'paired',i,'statup')
            call compare(tost%pvalue_low,expected(4),'paired',i,'plow')
            call compare(tost%pvalue_upp,expected(5),'paired',i,'pup')
            call compare(tost%df,expected(6),'paired',i,'df')
            count_cases=count_cases+1
            deallocate(x1,x2,w)
        end do
        close(u)
    end subroutine

    subroutine test_covariance()
        type(weighted_cov_result) :: d
        real(dp) :: ddof
        real(dp), allocatable :: x(:,:),w(:),means(:),cov(:,:),corr(:,:)
        integer :: u,nc,i,n,p,j,k
        open(newunit=u,file='test/fixtures/weightstats_covariance.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,p,ddof
            allocate(x(n,p),w(n),means(p),cov(p,p),corr(p,p))
            read(u,*) x; read(u,*) w; read(u,*) means; read(u,*) cov; read(u,*) corr
            d=descrstatsw_matrix(x,w,ddof)
            call ok(d%status,'covariance',i)
            do j=1,p
                call compare(d%means(j),means(j),'matrix',i,'mean')
                do k=1,p
                    call compare(d%covariance(k,j),cov(k,j),'matrix',i,'cov')
                    call compare(d%correlation(k,j),corr(k,j),'matrix',i,'corr')
                end do
            end do
            count_cases=count_cases+1
            deallocate(x,w,means,cov,corr)
        end do
        close(u)
    end subroutine

    subroutine test_invalid()
        type(weighted_stats_result) :: d
        type(weighted_cov_result) :: m
        type(weighted_test_result) :: t
        type(weighted_interval_result) :: ci
        type(weighted_tost_result) :: tost
        type(weighted_quantile_result) :: q
        d=descrstatsw([1.0_dp,2.0_dp],[1.0_dp])
        if (d%status==0) error stop 'Mismatched case weights must fail'
        d=descrstatsw([1.0_dp,2.0_dp],[0.0_dp,0.0_dp])
        if (d%status==0) error stop 'All-zero case weights must fail'
        d=descrstatsw([1.0_dp,2.0_dp],[1.0_dp,-1.0_dp])
        if (d%status==0) error stop 'Negative weights must fail'
        t=weighted_mean_test([1.0_dp,1.0_dp,1.0_dp])
        if (t%status==0) error stop 'Constant observations should fail inference'
        t=weighted_mean_test([1.0_dp,2.0_dp,3.0_dp],alternative='unknown')
        if (t%status==0) error stop 'Unknown alternative must fail'
        t=weighted_compare([1.0_dp,2.0_dp],[1.0_dp,3.0_dp],usevar='invalid')
        if (t%status==0) error stop 'Unknown variance option must fail'
        ci=weighted_mean_interval([1.0_dp,2.0_dp,3.0_dp],alpha=0.0_dp)
        if (ci%status==0) error stop 'Invalid alpha must fail'
        tost=weighted_mean_tost([1.0_dp,2.0_dp,3.0_dp],1.0_dp,-1.0_dp)
        if (tost%status==0) error stop 'Inverted equivalence margins must fail'
        tost=weighted_paired_tost([1.0_dp,2.0_dp],[1.0_dp],-1.0_dp,1.0_dp)
        if (tost%status==0) error stop 'Mismatched pairs must fail'
        m=descrstatsw_matrix(reshape([1.0_dp,2.0_dp,2.0_dp,3.0_dp],[2,2]),[1.0_dp])
        if (m%status==0) error stop 'Matrix weights mismatch must fail'
        q=weighted_quantile([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],[-0.1_dp])
        if (q%status==0) error stop 'Out-of-range quantile must fail'
    end subroutine
end program test_weightstats
