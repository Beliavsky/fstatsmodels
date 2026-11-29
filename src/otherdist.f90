! SPDX-License-Identifier: MIT
! Independent implementation inspired by statsmodels.sandbox.distributions.otherdist.
! A continuous component is an order_statistic_distribution with n=k=1
! (or any other continuous order-statistic law).
module statsmodels_otherdist
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use scifort_math, only : quiet_nan, negative_infinity, positive_infinity, log1p_safe, expm1_safe
    use statsmodels_order_statistics, only : order_statistic_distribution
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: mixture_success=0, mixture_invalid=1, mixture_cutoff=2, mixture_budget=3
    public :: parametric_mixture_distribution, clipped_continuous_distribution
    public :: mixture_pmf_callback, mixture_component_builder
    type :: parametric_mixture_distribution
        private
        type(order_statistic_distribution), allocatable :: components(:)
        real(dp), allocatable :: log_weights(:), cumulative(:)
        integer, allocatable :: labels(:)
        real(dp) :: lower=0.0_dp, upper=0.0_dp, retained=0.0_dp, omitted=0.0_dp
        logical :: ready=.false.
    contains
        procedure :: init => mixture_init
        procedure :: init_discrete => mixture_init_discrete
        procedure :: mixing_mass
        procedure :: weights => mixture_weights
        procedure :: support => mixture_support
        procedure :: logpdf => mixture_logpdf
        procedure :: pdf => mixture_pdf
        procedure :: logtails => mixture_logtails
        procedure :: logcdf => mixture_logcdf
        procedure :: logsf => mixture_logsf
        procedure :: cdf => mixture_cdf
        procedure :: sf => mixture_sf
        procedure :: ppf => mixture_ppf
        procedure :: isf => mixture_isf
        procedure :: rvs => mixture_rvs
    end type
    type :: clipped_continuous_distribution
        private
        type(order_statistic_distribution) :: base
        real(dp) :: cliplo=0.0_dp, cliphi=0.0_dp, lower=0.0_dp, upper=0.0_dp
        logical :: ready=.false.
    contains
        procedure :: init => clipped_init
        procedure :: support => clipped_support
        procedure :: logpdf => clipped_logpdf
        procedure :: pdf => clipped_pdf
        procedure :: logpmf => clipped_logpmf
        procedure :: pmf => clipped_pmf
        procedure :: logtails => clipped_logtails
        procedure :: logcdf => clipped_logcdf
        procedure :: logsf => clipped_logsf
        procedure :: cdf => clipped_cdf
        procedure :: sf => clipped_sf
        procedure :: ppf => clipped_ppf
        procedure :: isf => clipped_isf
        procedure :: rvs => clipped_rvs
    end type
    abstract interface
        function mixture_pmf_callback(k) result(p)
            import dp
            integer, intent(in) :: k
            real(dp) :: p
        end function
        subroutine mixture_component_builder(k,component,status)
            import order_statistic_distribution
            integer, intent(in) :: k
            type(order_statistic_distribution), intent(out) :: component
            integer, intent(out) :: status
        end subroutine
    end interface
contains
    pure function logadd(a,b) result(v)
        real(dp), intent(in) :: a,b
        real(dp) :: v,m
        v = quiet_nan(0.0_dp)
        if (ieee_is_nan(a).or.ieee_is_nan(b)) return
        m = max(a,b)
        if (.not.ieee_is_finite(m)) then
            v = m
        else
            v = m+log1p_safe(exp(min(a,b)-m))
        end if
    end function

    pure function logcomplement(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v
        if (x < -log(2.0_dp)) then
            v = log1p_safe(-exp(x))
        else if (x < 0.0_dp) then
            v = log(-expm1_safe(x))
        else if (x == 0.0_dp) then
            v = negative_infinity(0.0_dp)
        else
            v = quiet_nan(0.0_dp)
        end if
    end function

    pure function sum_positive(x) result(s)
        real(dp), intent(in) :: x(:)
        real(dp) :: s,c,y,t
        integer :: i
        s = 0.0_dp
        c = 0.0_dp
        do i=1,size(x)
            y = x(i)-c
            t = s+y
            c = (t-s)-y
            s = t
        end do
    end function

    subroutine mixture_init(self,components,weights,status,truncated,max_omitted,labels)
        class(parametric_mixture_distribution), intent(out) :: self
        type(order_statistic_distribution), intent(in) :: components(:)
        real(dp), intent(in) :: weights(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: truncated
        real(dp), intent(in), optional :: max_omitted
        integer, intent(in), optional :: labels(:)
        real(dp) :: wmax,scaled_sum,scale_log,cutoff,lo,hi,s,c,y,t,ratio
        logical :: partial
        integer :: n,i,j,istat
        status = mixture_invalid
        if (size(weights) /= size(components).or.size(weights)==0) return
        if (present(labels)) then
            if (size(labels) /= size(weights)) return
        end if
        if (.not.all(ieee_is_finite(weights)).or.any(weights<0.0_dp)) return
        wmax = maxval(weights)
        if (wmax == 0.0_dp) return
        partial = .false.
        if (present(truncated)) partial = truncated
        cutoff = 1.0e-3_dp
        if (present(max_omitted)) cutoff = max_omitted
        if (.not.ieee_is_finite(cutoff)) return
        if (cutoff<0.0_dp.or.cutoff>=1.0_dp) return
        if (partial.and.wmax>1.0_dp) return
        scaled_sum = sum_positive(weights/wmax)
        self%retained = 1.0_dp
        if (partial) then
            self%retained = wmax*scaled_sum
            if (self%retained>1.0_dp+64.0_dp*epsilon(1.0_dp)) return
            self%retained = min(1.0_dp,self%retained)
            self%omitted = 1.0_dp-self%retained
            if (self%omitted>cutoff+64.0_dp*epsilon(1.0_dp)) then
                status = mixture_cutoff
                return
            end if
        end if
        n = count(weights>0.0_dp)
        allocate(self%components(n),self%log_weights(n),self%cumulative(n),self%labels(n),stat=istat)
        if (istat/=0) then
            status = mixture_budget
            return
        end if
        self%lower = positive_infinity(0.0_dp)
        self%upper = negative_infinity(0.0_dp)
        scale_log = log(scaled_sum)
        j = 0
        s = 0.0_dp
        c = 0.0_dp
        do i=1,size(weights)
            if (weights(i)==0.0_dp) cycle
            call components(i)%support(lo,hi)
            if (ieee_is_nan(lo).or.ieee_is_nan(hi)) return
            if (lo>=hi) return
            j = j+1
            self%components(j) = components(i)
            ratio = weights(i)/wmax
            ! Keep the log of weights whose normalized value underflows.
            if (ratio>=tiny(1.0_dp)) then
                self%log_weights(j) = log(ratio)-scale_log
            else
                self%log_weights(j) = log(weights(i))-log(wmax)-scale_log
            end if
            y = exp(self%log_weights(j))-c
            t = s+y
            c = (t-s)-y
            s = t
            self%cumulative(j) = min(1.0_dp,s)
            self%labels(j) = i
            if (present(labels)) self%labels(j) = labels(i)
            self%lower = min(self%lower,lo)
            self%upper = max(self%upper,hi)
        end do
        self%cumulative(n) = 1.0_dp
        self%ready = .true.
        status = mixture_success
    end subroutine

    subroutine mixture_init_discrete(self,first,last,pmf,build,status,max_omitted,max_components)
        class(parametric_mixture_distribution), intent(out) :: self
        integer, intent(in) :: first,last
        procedure(mixture_pmf_callback) :: pmf
        procedure(mixture_component_builder) :: build
        integer, intent(out) :: status
        real(dp), intent(in), optional :: max_omitted
        integer, intent(in), optional :: max_components
        type(order_statistic_distribution), allocatable :: components(:)
        real(dp), allocatable :: probs(:)
        integer, allocatable :: labels(:)
        integer(int64) :: count64
        integer :: i,n,budget,istat
        status = mixture_invalid
        count64 = int(last,int64)-int(first,int64)+1_int64
        if (count64<1) return
        budget = 100000
        if (present(max_components)) budget = max_components
        if (budget<1) return
        if (count64>int(budget,int64)) then
            status = mixture_budget
            return
        end if
        n = int(count64)
        allocate(components(n),probs(n),labels(n),stat=istat)
        if (istat/=0) then
            status = mixture_budget
            return
        end if
        do i=1,n
            labels(i) = int(int(first,int64)+int(i-1,int64))
            probs(i) = pmf(labels(i))
            if (.not.ieee_is_finite(probs(i))) return
            if (probs(i)<0.0_dp.or.probs(i)>1.0_dp) return
            if (probs(i)==0.0_dp) cycle
            call build(labels(i),components(i),istat)
            if (istat/=0) return
        end do
        call self%init(components,probs,status,truncated=.true.,max_omitted=max_omitted,labels=labels)
    end subroutine

    subroutine mixing_mass(self,retained,omitted)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(out) :: retained,omitted
        retained = self%retained
        omitted = self%omitted
    end subroutine

    subroutine mixture_weights(self,weights,labels)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), allocatable, intent(out) :: weights(:)
        integer, allocatable, intent(out), optional :: labels(:)
        if (self%ready) then
            weights = exp(self%log_weights)
            if (present(labels)) labels = self%labels
        else
            allocate(weights(0))
            if (present(labels)) allocate(labels(0))
        end if
    end subroutine

    subroutine mixture_support(self,lower,upper)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(out) :: lower,upper
        lower = quiet_nan(0.0_dp)
        upper = lower
        if (.not.self%ready) return
        lower = self%lower
        upper = self%upper
    end subroutine

    function mixture_logpdf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        integer :: i
        v = quiet_nan(x)
        if (.not.self%ready.or.ieee_is_nan(x)) return
        v = negative_infinity(0.0_dp)
        do i=1,size(self%components)
            v = logadd(v,self%log_weights(i)+self%components(i)%logpdf(x))
        end do
    end function

    subroutine mixture_logtails(self,x,lc,ls)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc,ls
        real(dp) :: a,b
        integer :: i
        lc = quiet_nan(x)
        ls = lc
        if (.not.self%ready.or.ieee_is_nan(x)) return
        if (x<=self%lower) then
            lc = negative_infinity(0.0_dp)
            ls = 0.0_dp
        else if (x>=self%upper) then
            lc = 0.0_dp
            ls = negative_infinity(0.0_dp)
        else
            lc = negative_infinity(0.0_dp)
            ls = lc
            do i=1,size(self%components)
                call self%components(i)%logtails(x,a,b)
                lc = logadd(lc,self%log_weights(i)+a)
                ls = logadd(ls,self%log_weights(i)+b)
            end do
            if (ieee_is_nan(lc).or.ieee_is_nan(ls)) then
                lc = quiet_nan(x)
                ls = lc
            else if (lc<=ls) then
                ls = logcomplement(lc)
            else
                lc = logcomplement(ls)
            end if
        end if
    end subroutine

    subroutine mixture_compare(self,x,target,upper,above,ok)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x,target
        logical, intent(in) :: upper
        logical, intent(out) :: above,ok
        real(dp) :: lc,ls
        call self%logtails(x,lc,ls)
        ok = .not.ieee_is_nan(lc).and..not.ieee_is_nan(ls)
        above = .false.
        if (.not.ok) return
        if (upper) then
            above = ls<=target
        else
            above = lc>=target
        end if
    end subroutine

    function mixture_quantile(self,p,upper) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        logical, intent(in) :: upper
        real(dp) :: v,target,lo,hi,m,bound,step
        logical :: use_upper,above,ok
        integer :: i
        v = quiet_nan(p)
        if (.not.self%ready.or.ieee_is_nan(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (p==0.0_dp.or.p==1.0_dp) then
            v = self%lower
            if ((p==1.0_dp).neqv.upper) v = self%upper
            return
        end if
        use_upper = upper
        target = log(p)
        if (p>0.5_dp) then
            use_upper = .not.upper
            target = log1p_safe(-p)
        end if
        bound = huge(1.0_dp)
        lo = max(self%lower,-bound)
        hi = min(self%upper,bound)
        ! Expand from the origin (or nearest finite support endpoint).
        ! Avoid overflow on the entire representable real64 range.
        m = min(hi,max(lo,0.0_dp))
        call mixture_compare(self,m,target,use_upper,above,ok)
        if (.not.ok) return
        step = max(1.0_dp,abs(m)*epsilon(1.0_dp))
        if (above) then
            hi = m
            do i=1,1100
                if (hi < -bound+step) then
                    m = lo
                else
                    m = max(lo,hi-step)
                end if
                call mixture_compare(self,m,target,use_upper,above,ok)
                if (.not.ok) return
                if (.not.above) exit
                hi = m
                if (hi==lo) then
                    v = self%lower
                    return
                end if
                step = 2.0_dp*min(bound/2.0_dp,step)
            end do
            lo = m
        else
            lo = m
            do i=1,1100
                if (lo > bound-step) then
                    m = hi
                else
                    m = min(hi,lo+step)
                end if
                call mixture_compare(self,m,target,use_upper,above,ok)
                if (.not.ok) return
                if (above) exit
                lo = m
                if (lo==hi) then
                    v = self%upper
                    return
                end if
                step = 2.0_dp*min(bound/2.0_dp,step)
            end do
            hi = m
        end if
        do i=1,2200
            if (lo<0.0_dp.and.hi>0.0_dp) then
                m = lo/2.0_dp+hi/2.0_dp
            else
                m = lo+(hi-lo)/2.0_dp
            end if
            if (m<=lo.or.m>=hi) exit
            call mixture_compare(self,m,target,use_upper,above,ok)
            if (.not.ok) return
            if (above) then
                hi = m
            else
                lo = m
            end if
        end do
        v = hi
    end function

    function mixture_ppf(self,p) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp) :: v
        v = mixture_quantile(self,p,.false.)
    end function

    function mixture_isf(self,q) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: q
        real(dp) :: v
        v = mixture_quantile(self,q,.true.)
    end function

    subroutine mixture_rvs(self,x,labels)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(out) :: x(:)
        integer, intent(out), optional :: labels(:)
        real(dp) :: u
        integer :: i,l,h,m
        x = quiet_nan(0.0_dp)
        if (present(labels)) then
            labels = 0
            if (size(labels)/=size(x)) return
        end if
        if (.not.self%ready) return
        do i=1,size(x)
            call random_number(u)
            l = 1
            h = size(self%cumulative)
            do while (l<h)
                m = l+(h-l)/2
                if (u<self%cumulative(m)) then
                    h = m
                else
                    l = m+1
                end if
            end do
            call self%components(l)%rvs(x(i:i))
            if (present(labels)) labels(i) = self%labels(l)
        end do
    end subroutine

    subroutine clipped_init(self,base,status,clip_lower,clip_upper)
        class(clipped_continuous_distribution), intent(out) :: self
        type(order_statistic_distribution), intent(in) :: base
        integer, intent(out) :: status
        real(dp), intent(in), optional :: clip_lower,clip_upper
        real(dp) :: lo,hi
        status = mixture_invalid
        call base%support(lo,hi)
        if (ieee_is_nan(lo).or.ieee_is_nan(hi)) return
        self%cliplo = negative_infinity(0.0_dp)
        self%cliphi = positive_infinity(0.0_dp)
        if (present(clip_lower)) self%cliplo = clip_lower
        if (present(clip_upper)) self%cliphi = clip_upper
        if (ieee_is_nan(self%cliplo).or.ieee_is_nan(self%cliphi)) return
        if (self%cliplo>self%cliphi) return
        if (self%cliplo==positive_infinity(0.0_dp).or.self%cliphi==negative_infinity(0.0_dp)) return
        self%base = base
        self%lower = min(self%cliphi,max(self%cliplo,lo))
        self%upper = min(self%cliphi,max(self%cliplo,hi))
        self%ready = .true.
        status = mixture_success
    end subroutine

    subroutine clipped_support(self,lower,upper)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(out) :: lower,upper
        lower = quiet_nan(0.0_dp)
        upper = lower
        if (.not.self%ready) return
        lower = self%lower
        upper = self%upper
    end subroutine

    function clipped_logpdf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = quiet_nan(x)
        if (.not.self%ready.or.ieee_is_nan(x)) return
        v = negative_infinity(0.0_dp)
        if (x<=self%cliplo.or.x>=self%cliphi.or.self%lower==self%upper) return
        v = self%base%logpdf(x)
    end function

    function clipped_logpmf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = quiet_nan(x)
        if (.not.self%ready.or.ieee_is_nan(x)) return
        v = negative_infinity(0.0_dp)
        if (.not.ieee_is_finite(x)) return
        if (self%lower==self%upper) then
            if (x==self%lower) v = 0.0_dp
        else if (x==self%cliplo) then
            v = self%base%logcdf(x)
        else if (x==self%cliphi) then
            v = self%base%logsf(x)
        end if
    end function

    subroutine clipped_logtails(self,x,lc,ls)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc,ls
        lc = quiet_nan(x)
        ls = lc
        if (.not.self%ready.or.ieee_is_nan(x)) return
        if (x<self%lower) then
            lc = negative_infinity(0.0_dp)
            ls = 0.0_dp
        else if (x>=self%upper) then
            lc = 0.0_dp
            ls = negative_infinity(0.0_dp)
        else
            call self%base%logtails(x,lc,ls)
        end if
    end subroutine

    function clipped_quantile(self,p,upper) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        logical, intent(in) :: upper
        real(dp) :: v,target,lc,ls
        logical :: use_upper
        v = quiet_nan(p)
        if (.not.self%ready.or.ieee_is_nan(p)) return
        if (p<0.0_dp.or.p>1.0_dp) return
        if (self%lower==self%upper.or.p==0.0_dp.or.p==1.0_dp) then
            v = self%lower
            if ((p==1.0_dp).neqv.upper) v = self%upper
            return
        end if
        use_upper = upper
        target = log(p)
        if (p>0.5_dp) then
            use_upper = .not.upper
            target = log1p_safe(-p)
        end if
        call self%base%logtails(self%lower,lc,ls)
        if (ieee_is_nan(lc).or.ieee_is_nan(ls)) return
        if ((use_upper.and.ls<=target).or.(.not.use_upper.and.lc>=target)) then
            v = self%lower
            return
        end if
        call self%base%logtails(self%upper,lc,ls)
        if (ieee_is_nan(lc).or.ieee_is_nan(ls)) return
        if ((use_upper.and.ls>target).or.(.not.use_upper.and.lc<target)) then
            v = self%upper
            return
        end if
        if (upper) then
            v = self%base%isf(p)
        else
            v = self%base%ppf(p)
        end if
        if (.not.ieee_is_nan(v)) v = min(self%upper,max(self%lower,v))
    end function

    function clipped_ppf(self,p) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        real(dp) :: v
        v = clipped_quantile(self,p,.false.)
    end function

    function clipped_isf(self,q) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: q
        real(dp) :: v
        v = clipped_quantile(self,q,.true.)
    end function

    subroutine clipped_rvs(self,x)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(out) :: x(:)
        integer :: i
        x = quiet_nan(0.0_dp)
        if (.not.self%ready) return
        if (self%lower==self%upper) then
            x = self%lower
            return
        end if
        call self%base%rvs(x)
        do i=1,size(x)
            if (.not.ieee_is_nan(x(i))) x(i) = min(self%upper,max(self%lower,x(i)))
        end do
    end subroutine

    function mixture_logcdf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,other
        call self%logtails(x,v,other)
    end function

    function mixture_logsf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,other
        call self%logtails(x,other,v)
    end function

    function mixture_pdf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logpdf(x))
    end function

    function mixture_cdf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logcdf(x))
    end function

    function mixture_sf(self,x) result(v)
        class(parametric_mixture_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logsf(x))
    end function

    function clipped_logcdf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,other
        call self%logtails(x,v,other)
    end function

    function clipped_logsf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v,other
        call self%logtails(x,other,v)
    end function

    function clipped_pdf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logpdf(x))
    end function

    function clipped_cdf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logcdf(x))
    end function

    function clipped_sf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logsf(x))
    end function

    function clipped_pmf(self,x) result(v)
        class(clipped_continuous_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: v
        v = exp(self%logpmf(x))
    end function
end module statsmodels_otherdist
