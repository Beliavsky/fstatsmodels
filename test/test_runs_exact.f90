! SPDX-License-Identifier: MIT
program test_runs_exact
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : runs_distribution, total_runs_prob, runs_prob, success_runs_prob, &
        longest_run_results, longest_run_probability, longest_run_cdf, longest_run_sf, &
        exact_runs_test_results, runstest_exact, exact_runs_success, exact_runs_invalid, exact_runs_budget
    implicit none
    integer, parameter :: dp=real64
    type(runs_distribution) :: law, law2
    type(exact_runs_test_results) :: fit, fit2
    type(longest_run_results) :: tail
    integer :: u, nt, nb, ic, n0, n1, n, k, nr, j, r, checks, tests
    real(dp) :: p, ref(6), vals(6), t(6), q(4), max_abs,max_log,max_rel
    real(dp) :: moments(2), expected, variance
    integer, allocatable :: ranks(:)
    character(len=512) :: path
    path='test/fixtures/runs_exact_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nt,nb
    checks=0; tests=0; max_abs=0.0_dp; max_log=0.0_dp; max_rel=0.0_dp
    do ic=1,nt
        read(u,*) n0,n1,nr
        law=total_runs_prob(n0,n1)
        if (law%status/=exact_runs_success) error stop 'Total distribution status'
        law2=total_runs_prob(n1,n0)
        allocate(ranks(law%lower:law%upper))
        ranks=[(r,r=law%lower,law%upper)]
        call compare(sum(law%pmf(ranks)),1.0_dp)
        if (any(abs(law%pmf(ranks)-law2%pmf(ranks))>1.0e-14_dp)) error stop 'Group exchange invariance'
        if (n0>0.and.n1>0) then
            expected=1.0_dp+2.0_dp*real(n0,dp)*real(n1,dp)/(real(n0,dp)+real(n1,dp))
            variance=(expected-1.0_dp)*(expected-2.0_dp)/(real(n0,dp)+real(n1,dp)-1.0_dp)
            moments(1)=sum(law%pmf(ranks)*real(ranks,dp))
            moments(2)=sum(law%pmf(ranks)*(real(ranks,dp)-expected)**2)
            call compare(moments(1),expected)
            call compare(moments(2),variance)
        end if
        deallocate(ranks)
        do j=1,nr
            read(u,*) r,ref
            call check_row(law,r,ref)
            if (n0>0.and.n1>0.and.r>=law%lower.and.r<=law%upper) then
                read(u,*) t
                fit=runstest_exact(n0,n1,r)
                if (fit%status/=exact_runs_success) error stop 'Exact test status'
                call compare(fit%p_less,t(1)); call compare(fit%p_greater,t(2))
                call compare(fit%pvalue,t(3)); call compare_log(fit%logpvalue,t(5))
                fit=runstest_exact(n0,n1,r,two_sided='doubled')
                call compare(fit%pvalue,t(4)); call compare_log(fit%logpvalue,t(6))
                fit=runstest_exact(n0,n1,r,alternative='less')
                call compare(fit%pvalue,t(1))
                fit=runstest_exact(n0,n1,r,alternative='greater')
                call compare(fit%pvalue,t(2))
                tests=tests+1
            end if
        end do
    end do
    do ic=1,nb
        read(u,*) n,k,p,nr
        law=runs_prob(n,k,p)
        if (law%status/=exact_runs_success) then
            print *,n,k,p,trim(law%message)
            error stop 'Bernoulli distribution status'
        end if
        allocate(ranks(law%lower:law%upper))
        ranks=[(r,r=law%lower,law%upper)]
        call compare(sum(law%pmf(ranks)),1.0_dp)
        if(k<=n) then
            expected=p**k*(1.0_dp+real(n-k,dp)*(1.0_dp-p))
        else
            expected=0.0_dp
        end if
        call compare(sum(real(ranks,dp)*law%pmf(ranks)),expected)
        deallocate(ranks)
        do j=1,nr
            read(u,*) r,ref
            call check_row(law,r,ref)
        end do
        read(u,*) q
        tail=longest_run_probability(n,k,p)
        if (tail%status/=exact_runs_success) error stop 'Longest-run status'
        call compare(tail%prob_less,q(1)); call compare(tail%prob_at_least,q(2))
        call compare_log(tail%log_prob_less,q(3)); call compare_log(tail%log_prob_at_least,q(4))
        call compare(longest_run_cdf(n,k-1,p),q(1)); call compare(longest_run_sf(n,k-1,p),q(2))
    end do
    close(u)
    ! Binary sequence, one-sided test, and degenerate cases.
    fit=runstest_exact([0,0,1,1,0,1,1,0])
    if(fit%status/=0.or.fit%n_runs/=5.or.fit%n0/=4.or.fit%n1/=4) error stop 'Binary input'
    law=total_runs_prob(4,4)
    fit2=runstest_exact(4,4,5)
    call compare(fit%pvalue,fit2%pvalue)
    fit=runstest_exact([1]); if(fit%status/=exact_runs_invalid) error stop 'Degenerate sample'
    fit=runstest_exact([1,2]); if(fit%status/=exact_runs_invalid) error stop 'Nonbinary input'
    fit=runstest_exact(3,4,1); if(fit%status/=exact_runs_invalid) error stop 'Impossible observed runs'
    fit=runstest_exact(3,4,3,alternative='other'); if(fit%status/=exact_runs_invalid) error stop 'Alternative'
    law=total_runs_prob(-1,3)
    if(law%status/=exact_runs_invalid.or..not.ieee_is_nan(law%pmf(1))) error stop 'Negative counts'
    law=total_runs_prob(2000000,2000000); if(law%status/=exact_runs_budget) error stop 'Total support budget'
    law=success_runs_prob(100000,2,0.5_dp); if(law%status/=exact_runs_budget) error stop 'Count work budget'
    tail=longest_run_probability(100000,500,0.5_dp)
    if(tail%status/=exact_runs_budget) error stop 'Longest work budget'
    tail=longest_run_probability(2147483647,1,1.0e-300_dp)
    call compare_log(tail%log_prob_at_least,log(real(2147483647,dp))+log(1.0e-300_dp))
    if(tail%prob_at_least<=0.0_dp) error stop 'Rare success underflow'
    tail=longest_run_probability(10000,10000,0.01_dp)
    call compare_log(tail%log_prob_at_least,10000.0_dp*log(0.01_dp))
    if(tail%prob_at_least/=0.0_dp) error stop 'Expected ordinary underflow'
    ! A large conditional distribution is evaluated without computing huge binomial coefficients.
    law=total_runs_prob(100000,125000)
    if(law%status/=0) error stop 'Large total distribution'
    allocate(ranks(law%lower:law%upper))
    ranks=[(r,r=law%lower,law%upper)]
    call compare(sum(law%pmf(ranks)),1.0_dp)
    expected=1.0_dp+2.0_dp*100000.0_dp*125000.0_dp/225000.0_dp
    call compare(sum(law%pmf(ranks)*real(ranks,dp)),expected)
    deallocate(ranks)
    print '(a,i0,a,i0,a,i0,a,i0,a)', 'PASS: ',nt,' total distributions; ',nb, &
        ' Bernoulli/longest-run distributions; ',tests,' exact-test reference rows; ',checks,' numeric checks'
    print '(a,es15.6)', 'Maximum scaled absolute probability/moment discrepancy: ',max_abs
    print '(a,es15.6)', 'Maximum scaled log discrepancy: ',max_log
    print '(a,es15.6)', 'Maximum relative ordinary probability discrepancy: ',max_rel
contains
    subroutine check_row(dist,x,ref)
        type(runs_distribution), intent(in) :: dist
        integer, intent(in) :: x
        real(dp), intent(in) :: ref(6)
        real(dp) :: values(6)
        integer :: i
        values=[dist%pmf(x),dist%cdf(x),dist%sf(x),dist%logpmf(x),dist%logcdf(x),dist%logsf(x)]
        do i=1,3
            call compare(values(i),ref(i))
        end do
        do i=4,6
            call compare_log(values(i),ref(i))
        end do
        call compare(values(2)+values(3),1.0_dp)
    end subroutine check_row
    subroutine compare(x,y)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        real(dp) :: e,rel
        checks=checks+1
        e=abs(x-y)/max(1.0_dp,abs(y))
        max_abs=max(max_abs,e)
        if (.not.ieee_is_finite(x).or.e>4.0e-11_dp) then
            print *, 'case,row:',ic,j,' values:',x,y,' error:',e
            error stop 'Probability or moment discrepancy'
        end if
        if (y>1.0e-290_dp.and.y<1.0_dp) then
            rel=abs(x-y)/y
            max_rel=max(max_rel,rel)
            if(rel>2.0e-9_dp) then
                print *, 'case,row:',ic,j,' values:',x,y,' relative error:',rel
                error stop 'Relative tail discrepancy'
            end if
        end if
    end subroutine compare
    subroutine compare_log(x,y)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        real(dp) :: e
        checks=checks+1
        if(y< -1.0e299_dp) then
            if(ieee_is_finite(x).or.ieee_is_nan(x).or.x>=0.0_dp) error stop 'Expected negative infinity'
            return
        end if
        e=abs(x-y)/max(1.0_dp,abs(y))
        max_log=max(max_log,e)
        if (.not.ieee_is_finite(x).or.e>4.0e-11_dp) then
            print *, 'case,row:',ic,j,' log values:',x,y,' error:',e
            error stop 'Log probability discrepancy'
        end if
    end subroutine compare_log
end program test_runs_exact
