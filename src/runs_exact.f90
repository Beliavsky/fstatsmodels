! SPDX-License-Identifier: MIT
! Exact conditional runs laws and Bernoulli run-count distributions.
! Independent implementation of the mathematical models in statsmodels
! sandbox.stats.runs (RunsProb and TotalRunsProb), using positive recurrences.
module statsmodels_runs_exact
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_negative_inf, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: max_support=2000001
    integer(int64), parameter :: max_cells=2000000_int64, max_work=30000000_int64
    real(dp), parameter :: logtwo=0.6931471805599453094172321214581766_dp
    integer, parameter, public :: exact_runs_success=0, exact_runs_invalid=1, exact_runs_budget=2

    public :: runs_distribution, exact_runs_test_results, longest_run_results
    public :: total_runs_prob, runs_prob, success_runs_prob, longest_run_probability, longest_run_cdf, longest_run_sf
    public :: runstest_exact

    type :: runs_distribution
        integer :: status=exact_runs_invalid
        character(len=160) :: message='Not initialized'
        integer :: lower=0, upper=-1
        real(dp), allocatable, private :: log_mass(:), log_lower(:), log_upper(:)
    contains
        procedure :: pmf => runs_pmf
        procedure :: pdf => runs_pmf
        procedure :: logpmf => runs_logpmf
        procedure :: cdf => runs_cdf
        procedure :: logcdf => runs_logcdf
        procedure :: sf => runs_sf
        procedure :: logsf => runs_logsf
    end type runs_distribution

    type :: exact_runs_test_results
        integer :: status=exact_runs_invalid
        character(len=160) :: message='Not tested'
        integer :: n0=0, n1=0, n_runs=0
        real(dp) :: statistic=0.0_dp, expected_runs=0.0_dp, variance_runs=0.0_dp
        real(dp) :: pvalue=1.0_dp, logpvalue=0.0_dp, p_less=1.0_dp, p_greater=1.0_dp
        character(len=16) :: alternative='two-sided', two_sided='probability'
    end type exact_runs_test_results

    type :: longest_run_results
        integer :: status=exact_runs_invalid
        character(len=160) :: message='Not calculated'
        real(dp) :: prob_less=0.0_dp, prob_at_least=0.0_dp
        real(dp) :: log_prob_less=0.0_dp, log_prob_at_least=0.0_dp
    end type longest_run_results

    interface runstest_exact
        module procedure runstest_exact_binary, runstest_exact_counts
    end interface
    interface runs_prob
        module procedure success_runs_prob
    end interface
contains
    pure real(dp) function minus_inf() result(v)
        v=ieee_value(0.0_dp,ieee_negative_inf)
    end function minus_inf

    pure real(dp) function nan_value() result(v)
        v=ieee_value(0.0_dp,ieee_quiet_nan)
    end function nan_value

    pure elemental real(dp) function log_one_plus(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: u
        u=1.0_dp+x
        if (u==1.0_dp) then
            v=x
        else if (u==0.0_dp) then
            v=minus_inf()
        else
            v=log(u)*(x/(u-1.0_dp))
        end if
    end function log_one_plus

    pure elemental real(dp) function log_complement(a) result(v)
        real(dp), intent(in) :: a
        if (a>=0.0_dp) then
            v=minus_inf()
        else if (abs(a)<epsilon(1.0_dp)) then
            v=log(-a)
        else if (a < -logtwo) then
            v=log_one_plus(-exp(a))
        else
            v=log(-2.0_dp*exp(0.5_dp*a)*sinh(0.5_dp*a))
        end if
    end function log_complement

    pure elemental real(dp) function log_add(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp) :: h,l
        h=max(a,b)
        l=min(a,b)
        if (.not.ieee_is_finite(h)) then
            v=h
        else
            v=h+log_one_plus(exp(l-h))
        end if
    end function log_add

    pure real(dp) function log_sum(x) result(v)
        real(dp), intent(in) :: x(:)
        real(dp) :: h,rest
        integer :: im
        im=maxloc(x,dim=1)
        h=x(im)
        if (.not.ieee_is_finite(h)) then
            v=h
        else
            rest=sum(exp(x(:im-1)-h))+sum(exp(x(im+1:)-h))
            v=h+log_one_plus(rest)
        end if
    end function log_sum

    subroutine finish_distribution(out,w,lower)
        type(runs_distribution), intent(inout) :: out
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: lower
        real(dp) :: norm, a, b, h
        integer :: j, hi, im
        hi=lower+size(w)-1
        out%lower=lower
        out%upper=hi
        allocate(out%log_mass(lower:hi),out%log_lower(lower:hi),out%log_upper(lower:hi))
        im=maxloc(w,dim=1)
        h=w(im)
        norm=log_one_plus(sum(exp(w(:im-1)-h))+sum(exp(w(im+1:)-h)))
        out%log_mass=min(0.0_dp,(w-h)-norm)
        a=minus_inf()
        do j=lower,hi
            a=log_add(a,out%log_mass(j))
            out%log_lower(j)=min(0.0_dp,a)
        end do
        b=minus_inf()
        do j=hi,lower,-1
            out%log_upper(j)=min(0.0_dp,b)
            b=log_add(b,out%log_mass(j))
        end do
        ! Recover the larger tail from the smaller one, preserving tiny tails.
        do j=lower,hi
            if (out%log_lower(j)<out%log_upper(j)) then
                out%log_upper(j)=log_complement(out%log_lower(j))
            else
                out%log_lower(j)=log_complement(out%log_upper(j))
            end if
        end do
        out%status=exact_runs_success
        out%message='OK'
    end subroutine finish_distribution

    pure elemental real(dp) function runs_logpmf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=nan_value()
        if (self%status/=exact_runs_success) return
        v=minus_inf()
        if (r>=self%lower.and.r<=self%upper) v=self%log_mass(r)
    end function runs_logpmf

    pure elemental real(dp) function runs_pmf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=exp(self%logpmf(r))
    end function runs_pmf

    pure elemental real(dp) function runs_logcdf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=nan_value()
        if (self%status/=exact_runs_success) return
        if (r<self%lower) then
            v=minus_inf()
        else if (r>=self%upper) then
            v=0.0_dp
        else
            v=self%log_lower(r)
        end if
    end function runs_logcdf

    pure elemental real(dp) function runs_cdf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=exp(self%logcdf(r))
    end function runs_cdf

    pure elemental real(dp) function runs_logsf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=nan_value()
        if (self%status/=exact_runs_success) return
        if (r<self%lower) then
            v=0.0_dp
        else if (r>=self%upper) then
            v=minus_inf()
        else
            v=self%log_upper(r)
        end if
    end function runs_logsf

    pure elemental real(dp) function runs_sf(self,r) result(v)
        class(runs_distribution), intent(in) :: self
        integer, intent(in) :: r
        v=exp(self%logsf(r))
    end function runs_sf

    function total_runs_prob(n0,n1) result(out)
        !! Uniform random arrangements of n0 zeros and n1 ones.
        integer, intent(in) :: n0
        integer, intent(in) :: n1
        type(runs_distribution) :: out
        integer :: m,hi,k,mode
        integer(int64) :: hi64
        real(dp) :: a,b,ratio
        real(dp), allocatable :: w(:)
        out%message='Counts must be nonnegative'
        if (n0<0.or.n1<0) return
        if (min(n0,n1)==0) then
            call finish_distribution(out,[0.0_dp],merge(0,1,n0==0.and.n1==0))
            return
        end if
        m=min(n0,n1)
        hi64=2_int64*m+merge(0_int64,1_int64,n0==n1)
        if (hi64>max_support) then
            out%status=exact_runs_budget
            out%message='Total-runs support exceeds allocation budget'
            return
        end if
        hi=int(hi64)
        allocate(w(2:hi))
        w=minus_inf()
        a=real(n0,dp)
        b=real(n1,dp)
        ! The even-run weights are unimodal; anchor the recurrence near their mode.
        mode=max(1,min(m,ceiling(a*b/(a+b))))
        w(2*mode)=0.0_dp
        do k=mode,m-1
            ratio=((a-k)/k)*((b-k)/k)
            w(2*k+2)=w(2*k)+log(ratio)
        end do
        do k=mode-1,1,-1
            ratio=((a-k)/k)*((b-k)/k)
            w(2*k)=w(2*k+2)-log(ratio)
        end do
        do k=1,(hi-1)/2
            w(2*k+1)=w(2*k)+log((a+b-2.0_dp*k)/(2.0_dp*k))
        end do
        call finish_distribution(out,w,2)
    end function total_runs_prob

    function runstest_exact_binary(binary,alternative,two_sided) result(out)
        integer, intent(in) :: binary(:)
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: two_sided
        type(exact_runs_test_results) :: out
        integer :: n,r,n1
        n=size(binary)
        out%message='A nonempty binary (0/1) sample is required'
        if (n==0) return
        if (any(binary/=0.and.binary/=1)) return
        n1=count(binary==1)
        r=1+count(binary(2:n)/=binary(1:n-1))
        out=runstest_exact_counts(n-n1,n1,r,alternative,two_sided)
    end function runstest_exact_binary

    function runstest_exact_counts(n0,n1,n_runs,alternative,two_sided) result(out)
        integer, intent(in) :: n0
        integer, intent(in) :: n1
        integer, intent(in) :: n_runs
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: two_sided
        type(exact_runs_test_results) :: out
        type(runs_distribution) :: law
        real(dp) :: n,a,b,c,lo,hi,lobs,tol,lprob
        integer :: j
        out%n0=n0
        out%n1=n1
        out%n_runs=n_runs
        out%statistic=real(n_runs,dp)
        out%message='Alternative must be two-sided, less or greater; two_sided must be probability or doubled'
        if (present(alternative)) then
            select case(alternative)
            case('two-sided','less','greater')
                out%alternative=alternative
            case default
                return
            end select
        end if
        if (present(two_sided)) then
            select case(two_sided)
            case('probability','doubled')
                out%two_sided=two_sided
            case default
                return
            end select
        end if
        out%message='Both categories must occur for an exact runs test'
        if (n0<=0.or.n1<=0) return
        law=total_runs_prob(n0,n1)
        if (law%status/=exact_runs_success) then
            out%status=law%status
            out%message=law%message
            return
        end if
        out%message='Observed number of runs is outside the conditional support'
        if (n_runs<law%lower.or.n_runs>law%upper) return
        a=real(n0,dp)
        b=real(n1,dp)
        n=a+b
        c=2.0_dp*(a/n)*b
        out%expected_runs=1.0_dp+c
        out%variance_runs=c*(c-1.0_dp)/(n-1.0_dp)
        lo=law%logcdf(n_runs)
        hi=law%logsf(n_runs-1)
        out%p_less=exp(lo)
        out%p_greater=exp(hi)
        select case(out%alternative)
        case('less')
            lprob=lo
        case('greater')
            lprob=hi
        case default
            if (out%two_sided=='doubled') then
                lprob=min(0.0_dp,logtwo+min(lo,hi))
            else
                lobs=law%logpmf(n_runs)
                tol=128.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(lobs))
                lprob=minus_inf()
                do j=law%lower,law%upper
                    if (law%logpmf(j)<=lobs+tol) lprob=log_add(lprob,law%logpmf(j))
                end do
                lprob=min(0.0_dp,lprob)
            end if
        end select
        out%logpvalue=lprob
        out%pvalue=exp(lprob)
        out%status=exact_runs_success
        out%message='OK'
    end function runstest_exact_counts

    function longest_run_probability(n,k,p) result(out)
        !! P(L<k), P(L>=k), where L is the longest success streak (zero for n=0).
        integer, intent(in) :: n
        integer, intent(in) :: k
        real(dp), intent(in) :: p
        type(longest_run_results) :: out
        real(dp), allocatable :: state(:)
        real(dp) :: lp,lq,hit,safe,reset
        integer :: t,h
        out%message='n must be nonnegative; k positive; p finite in [0,1]'
        if (n<0.or.k<1.or..not.ieee_is_finite(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (k>n.or.p==0.0_dp) then
            safe=0.0_dp
            hit=minus_inf()
        else if (p==1.0_dp) then
            safe=minus_inf()
            hit=0.0_dp
        else
            lp=log(p)
            lq=log_one_plus(-p)
            if (k==1) then
                safe=real(n,dp)*lq
                hit=log_complement(safe)
            else if (k==n) then
                hit=real(k,dp)*lp
                safe=log_complement(hit)
            else if (int(n,int64)*int(k,int64)>max_work) then
                out%status=exact_runs_budget
                out%message='Longest-run recurrence exceeds work budget'
                return
            else
                allocate(state(0:k-1))
                state=minus_inf()
                state(0)=0.0_dp
                hit=minus_inf()
                do t=1,n
                    h=min(t-1,k-1)
                    reset=lq+log_sum(state(0:h))
                    if (t>=k) hit=log_add(hit,lp+state(k-1))
                    h=min(t,k-1)
                    state(1:h)=lp+state(0:h-1)
                    state(0)=reset
                end do
                safe=log_sum(state)
                ! The smaller accumulated probability is well-conditioned.
                if (safe<hit) then
                    hit=log_complement(safe)
                else
                    safe=log_complement(hit)
                end if
            end if
        end if
        out%log_prob_less=safe
        out%log_prob_at_least=hit
        out%prob_less=exp(safe)
        out%prob_at_least=exp(hit)
        out%status=exact_runs_success
        out%message='OK'
    end function longest_run_probability

    real(dp) function longest_run_cdf(n,r,p) result(v)
        integer, intent(in) :: n
        integer, intent(in) :: r
        real(dp), intent(in) :: p
        type(longest_run_results) :: out
        v=nan_value()
        if (n<0.or..not.ieee_is_finite(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (r<0) then
            v=0.0_dp
        else if (r>=n) then
            v=1.0_dp
        else
            out=longest_run_probability(n,r+1,p)
            if (out%status==exact_runs_success) v=out%prob_less
        end if
    end function longest_run_cdf

    real(dp) function longest_run_sf(n,r,p) result(v)
        integer, intent(in) :: n
        integer, intent(in) :: r
        real(dp), intent(in) :: p
        type(longest_run_results) :: out
        v=nan_value()
        if (n<0.or..not.ieee_is_finite(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (r<0) then
            v=1.0_dp
        else if (r>=n) then
            v=0.0_dp
        else
            out=longest_run_probability(n,r+1,p)
            if (out%status==exact_runs_success) v=out%prob_at_least
        end if
    end function longest_run_sf

    function success_runs_prob(n,k,p) result(out)
        !! Distribution of number of maximal success runs of length >= k.
        integer, intent(in) :: n
        integer, intent(in) :: k
        real(dp), intent(in) :: p
        type(runs_distribution) :: out
        type(longest_run_results) :: tail
        real(dp), allocatable :: old(:,:),new(:,:),w(:)
        real(dp) :: lp,lq,v
        integer :: m,t,j,h,prev_m,next_m
        integer(int64) :: cells
        out%message='n must be nonnegative; k positive; p finite in [0,1]'
        if (n<0.or.k<1.or..not.ieee_is_finite(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (k>n.or.p==0.0_dp) then
            call finish_distribution(out,[0.0_dp],0)
            return
        else if (p==1.0_dp) then
            call finish_distribution(out,[0.0_dp],1)
            return
        end if
        m=int((int(n,int64)+1_int64)/(int(k,int64)+1_int64))
        if (m==1) then
            tail=longest_run_probability(n,k,p)
            if (tail%status/=exact_runs_success) then
                out%status=tail%status
                out%message=tail%message
                return
            end if
            call finish_distribution(out,[tail%log_prob_less,tail%log_prob_at_least],0)
            return
        end if
        cells=(int(k,int64)+1_int64)*(int(m,int64)+1_int64)
        if (cells>max_cells.or.cells>max_work/int(n,int64)) then
            out%status=exact_runs_budget
            out%message='Success-run recurrence exceeds memory or work budget'
            return
        end if
        allocate(old(0:k,0:m),new(0:k,0:m),w(0:m))
        old=minus_inf()
        old(0,0)=0.0_dp
        lp=log(p)
        lq=log_one_plus(-p)
        do t=1,n
            h=min(k,t-1)
            prev_m=min(m,int(int(t,int64)/(int(k,int64)+1_int64)))
            next_m=min(m,int((int(t,int64)+1_int64)/(int(k,int64)+1_int64)))
            new=minus_inf()
            do j=0,next_m
                if (j<=prev_m) then
                    new(0,j)=lq+log_sum(old(0:h,j))
                    if (k>1) new(1:k-1,j)=lp+old(0:k-2,j)
                end if
                v=old(k,j)
                if (j>0) v=log_add(v,old(k-1,j-1))
                new(k,j)=lp+v
            end do
            old=new
        end do
        do j=0,m
            w(j)=log_sum(old(:,j))
        end do
        call finish_distribution(out,w,0)
    end function success_runs_prob
end module statsmodels_runs_exact
