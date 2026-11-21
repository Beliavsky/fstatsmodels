! SPDX-License-Identifier: MIT
! Generic discretization of continuous distributions (statsmodels DiscretizedCount).
! In particular, the mass at k is S(k+offset)-S(k+1+offset),
! and F_discrete(k) = F_continuous(k+1+offset), as in statsmodels 0.14.6.
module statsmodels_discretized_count
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, &
        ieee_negative_inf, ieee_positive_inf
    use scifort_incomplete_gamma, only : gammainc, gammaincc
    use statsmodels_discrete_distributions, only : count_distribution_results
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt_two=1.41421356237309504880168872420969808_dp
    integer, parameter :: default_max_count=1000000

    ! The shape array can have any size.  A user-defined base distribution
    ! interprets the shape and scale parameters in its own callback.
    abstract interface
        function continuous_probability_function(x, shape, scale) result(probability)
            import dp
            real(dp), intent(in) :: x          !! continuous evaluation point
            real(dp), intent(in) :: shape(:)   !! underlying distribution parameters
            real(dp), intent(in) :: scale      !! positive continuous scale
            real(dp) :: probability
        end function continuous_probability_function
    end interface

    type :: discretized_count_model
        real(dp), allocatable :: shape(:)   !! underlying distribution shape parameters
        real(dp) :: scale=1.0_dp            !! positive scale of continuous distribution
        real(dp) :: d_offset=0.0_dp         !! offset applied at interval endpoints
        integer :: max_count=default_max_count !! upper limit for integer quantiles
        integer :: status=1                !! zero after successful construction
        character(len=160) :: message='Not initialized'
        character(len=16) :: family=''      !! built-in family or 'callback'
        procedure(continuous_probability_function), pointer, nopass :: base_cdf=>null()
        procedure(continuous_probability_function), pointer, nopass :: base_sf=>null()
    contains
        procedure :: evaluate => discretized_count_evaluate
        procedure :: ppf => discretized_count_ppf
        procedure :: isf => discretized_count_isf
        procedure :: rvs => discretized_count_rvs
    end type discretized_count_model

    type :: discretized_count_quantile_results
        real(dp), allocatable :: values(:) !! integer quantiles, or +/-Inf at endpoints
        integer :: status=1                !! zero when all requested quantiles succeeded
        character(len=160) :: message='Not evaluated'
    end type discretized_count_quantile_results

    interface discretized_count
        module procedure discretized_count_family
        module procedure discretized_count_callbacks
    end interface discretized_count

    public :: continuous_probability_function, discretized_count_model
    public :: discretized_count_quantile_results, discretized_count
    public :: discretized_count_family, discretized_count_callbacks

contains

    function discretized_count_family(family, shape, scale, d_offset, max_count) result(model)
        character(len=*), intent(in) :: family !! 'gamma', 'weibull', 'lognorm', 'expon'
        real(dp), intent(in), optional :: shape(:)  !! one positive parameter except for 'expon'
        real(dp), intent(in), optional :: scale     !! positive scale (default 1)
        real(dp), intent(in), optional :: d_offset  !! interval offset (default 0)
        integer, intent(in), optional :: max_count  !! max count searched during quantiles
        type(discretized_count_model) :: model
        character(len=:), allocatable :: name
        name=lowercase(trim(adjustl(family)))
        model%message='Unsupported continuous distribution family'
        select case(name)
        case('gamma','weibull','weibull_min','lognorm','lognormal')
            if (.not.present(shape)) then
                model%message='The continuous family requires one shape parameter'
                return
            end if
            if (size(shape)/=1) then
                model%message='The continuous family requires exactly one shape parameter'
                return
            end if
            model%shape=shape
            if (any(.not.ieee_is_finite(shape)) .or. any(shape<=0.0_dp)) then
                model%message='Shape parameter must be finite and positive'
                return
            end if
        case('expon','exponential')
            if (present(shape)) then
                if (size(shape)/=0) then
                    model%message='Exponential distribution has no shape parameter'
                    return
                end if
            end if
            allocate(model%shape(0))
        case default
            return
        end select
        model%family=name
        call set_common_options(model,scale,d_offset,max_count)
    end function discretized_count_family

    function discretized_count_callbacks(cdf_fn, sf_fn, shape, scale, d_offset, max_count) result(model)
        procedure(continuous_probability_function) :: cdf_fn !! continuous CDF callback
        procedure(continuous_probability_function) :: sf_fn  !! continuous SF callback
        real(dp), intent(in), optional :: shape(:)  !! callback-defined shape parameters
        real(dp), intent(in), optional :: scale     !! positive base scale (default 1)
        real(dp), intent(in), optional :: d_offset  !! interval offset (default 0)
        integer, intent(in), optional :: max_count  !! upper quantile search limit
        type(discretized_count_model) :: model
        model%family='callback'
        if (present(shape)) then
            model%shape=shape
            if (any(.not.ieee_is_finite(shape))) then
                model%message='Callback shape parameters must be finite'
                return
            end if
        else
            allocate(model%shape(0))
        end if
        model%base_cdf=>cdf_fn
        model%base_sf=>sf_fn
        call set_common_options(model,scale,d_offset,max_count)
    end function discretized_count_callbacks

    subroutine set_common_options(model,scale,d_offset,max_count)
        type(discretized_count_model), intent(inout) :: model !! distribution to initialize
        real(dp), intent(in), optional :: scale     !! positive continuous scale
        real(dp), intent(in), optional :: d_offset  !! interval offset
        integer, intent(in), optional :: max_count  !! max integer quantile
        model%status=1
        model%message='Scale and offset must be finite; scale must be positive'
        if (present(scale)) model%scale=scale
        if (present(d_offset)) model%d_offset=d_offset
        if (.not.ieee_is_finite(model%scale) .or. .not.ieee_is_finite(model%d_offset)) return
        if (model%scale<=0.0_dp) return
        model%message='Maximum quantile count must be positive'
        if (present(max_count)) model%max_count=max_count
        if (model%max_count<1) return
        model%status=0
        model%message='OK'
    end subroutine set_common_options

    function discretized_count_evaluate(self, counts) result(res)
        class(discretized_count_model), intent(in) :: self !! initialized count distribution
        integer, intent(in) :: counts(:) !! count values to evaluate
        type(count_distribution_results) :: res
        real(dp) :: left, right, p1, p2, cp, sp, mass
        integer :: i
        res%message='DiscretizedCount was not initialized'
        if (self%status/=0) return
        res%message='At least one count is required'
        if (size(counts)==0) return
        allocate(res%pmf(size(counts)),res%logpmf(size(counts)), &
                 res%cdf(size(counts)),res%sf(size(counts)))
        res%message='Continuous CDF or survival returned an invalid probability'
        do i=1,size(counts)
            if (counts(i)<0) then
                res%pmf(i)=0.0_dp
                res%logpmf(i)=ieee_value(0.0_dp,ieee_negative_inf)
                res%cdf(i)=0.0_dp
                res%sf(i)=1.0_dp
                cycle
            end if
            left=real(counts(i),dp)+self%d_offset
            right=left+1.0_dp
            p1=base_probability(self,left,.true.)
            p2=base_probability(self,right,.true.)
            cp=base_probability(self,right,.false.)
            if (.not.ieee_is_finite(p1) .or. .not.ieee_is_finite(p2) .or. &
                .not.ieee_is_finite(cp)) return
            if (min(p1,p2,cp)<-1.0e-12_dp .or. max(p1,p2,cp)>1.0_dp+1.0e-12_dp) return
            if (p2>p1+1.0e-12_dp) then
                res%message='The continuous survival function is not nonincreasing'
                return
            end if
            mass=max(0.0_dp,p1-p2)
            res%pmf(i)=mass
            if (mass>0.0_dp) then
                res%logpmf(i)=log(mass)
            else
                res%logpmf(i)=ieee_value(0.0_dp,ieee_negative_inf)
            end if
            res%cdf(i)=min(1.0_dp,max(0.0_dp,cp))
            sp=base_probability(self,right,.true.)
            if (.not.ieee_is_finite(sp)) return
            res%sf(i)=min(1.0_dp,max(0.0_dp,sp))
        end do
        res%status=0
        res%message='OK'
    end function discretized_count_evaluate

    function discretized_count_ppf(self, probabilities) result(out)
        class(discretized_count_model), intent(in) :: self !! initialized count distribution
        real(dp), intent(in) :: probabilities(:) !! desired CDF levels in [0,1]
        type(discretized_count_quantile_results) :: out
        out=compute_quantiles(self,probabilities,.false.)
    end function discretized_count_ppf

    function discretized_count_isf(self, probabilities) result(out)
        class(discretized_count_model), intent(in) :: self !! initialized count distribution
        real(dp), intent(in) :: probabilities(:) !! desired survival levels in [0,1]
        type(discretized_count_quantile_results) :: out
        out=compute_quantiles(self,probabilities,.true.)
    end function discretized_count_isf

    function compute_quantiles(self, probabilities, survival) result(out)
        class(discretized_count_model), intent(in) :: self !! count distribution
        real(dp), intent(in) :: probabilities(:) !! probability levels
        logical, intent(in) :: survival !! true to invert SF, false to invert CDF
        type(discretized_count_quantile_results) :: out
        integer :: i, lo, hi, mid
        real(dp) :: p, value
        out%message='DiscretizedCount was not initialized'
        if (self%status/=0) return
        out%message='At least one probability must be requested'
        if (size(probabilities)==0) return
        out%message='All probability levels must be finite and between zero and one'
        if (.not.all(ieee_is_finite(probabilities))) return
        if (any(probabilities<0.0_dp) .or. any(probabilities>1.0_dp)) return
        allocate(out%values(size(probabilities)))
        do i=1,size(probabilities)
            p=probabilities(i)
            if ((.not.survival .and. p==0.0_dp) .or. (survival .and. p==1.0_dp)) then
                out%values(i)=-1.0_dp
                cycle
            else if ((.not.survival .and. p==1.0_dp) .or. (survival .and. p==0.0_dp)) then
                out%values(i)=ieee_value(0.0_dp,ieee_positive_inf)
                cycle
            end if
            ! Binary-search the integer count domain; unlike direct continuous
            ! quantile rounding this also works for arbitrary CDF/SF callbacks.
            lo=0
            hi=1
            do
                value=quantile_probability(self,hi,survival)
                out%message='The underlying CDF/SF returned an invalid value'
                if (.not.ieee_is_finite(value)) return
                if (quantile_reached(value,p,survival)) exit
                if (hi>=self%max_count) then
                    out%message='Quantile exceeds the configured max_count'
                    return
                end if
                if (hi>self%max_count/2) then
                    hi=self%max_count
                else
                    hi=2*hi
                end if
            end do
            do while (lo<hi)
                mid=lo+(hi-lo)/2
                value=quantile_probability(self,mid,survival)
                out%message='The underlying CDF/SF returned an invalid value'
                if (.not.ieee_is_finite(value)) return
                if (quantile_reached(value,p,survival)) then
                    hi=mid
                else
                    lo=mid+1
                end if
            end do
            out%values(i)=real(lo,dp)
        end do
        out%status=0
        out%message='OK'
    end function compute_quantiles

    logical function quantile_reached(value,probability,survival)
        real(dp), intent(in) :: value       !! observed CDF or SF
        real(dp), intent(in) :: probability !! sought probability
        logical, intent(in) :: survival    !! invert survival instead of CDF
        if (survival) then
            quantile_reached=value<=probability
        else
            quantile_reached=value>=probability
        end if
    end function quantile_reached

    function quantile_probability(self,count,survival) result(value)
        class(discretized_count_model), intent(in) :: self !! count distribution
        integer, intent(in) :: count       !! nonnegative count
        logical, intent(in) :: survival    !! whether to calculate survival
        real(dp) :: value
        value=base_probability(self,real(count,dp)+1.0_dp+self%d_offset,survival)
    end function quantile_probability

    function discretized_count_rvs(self,n) result(out)
        class(discretized_count_model), intent(in) :: self !! distribution to sample
        integer, intent(in) :: n          !! number of pseudorandom counts
        type(discretized_count_quantile_results) :: out
        real(dp), allocatable :: uniforms(:)
        out%message='Number of simulated observations must be positive'
        if (n<=0) return
        allocate(uniforms(n))
        call random_number(uniforms)
        uniforms=max(tiny(0.0_dp),uniforms)
        out=self%ppf(uniforms)
    end function discretized_count_rvs

    function base_probability(self,x,survival) result(value)
        class(discretized_count_model), intent(in) :: self !! continuous base parameters
        real(dp), intent(in) :: x          !! real continuous evaluation point
        logical, intent(in) :: survival    !! true for survival, false for CDF
        real(dp) :: value, cdf, sf, z
        if (self%family=='callback') then
            if (survival) then
                value=self%base_sf(x,self%shape,self%scale)
            else
                value=self%base_cdf(x,self%shape,self%scale)
            end if
            return
        end if
        if (x<=0.0_dp) then
            if (survival) then
                value=1.0_dp
            else
                value=0.0_dp
            end if
            return
        end if
        select case(trim(self%family))
        case('gamma')
            cdf=gammainc(self%shape(1),x/self%scale)
            sf=gammaincc(self%shape(1),x/self%scale)
        case('weibull','weibull_min')
            z=(x/self%scale)**self%shape(1)
            sf=exp(-z)
            cdf=1.0_dp-sf
        case('lognorm','lognormal')
            z=log(x/self%scale)/(self%shape(1)*sqrt_two)
            cdf=0.5_dp*erfc(-z)
            sf=0.5_dp*erfc(z)
        case('expon','exponential')
            sf=exp(-x/self%scale)
            cdf=1.0_dp-sf
        case default
            value=ieee_value(0.0_dp,ieee_negative_inf)
            return
        end select
        if (survival) then
            value=sf
        else
            value=cdf
        end if
    end function base_probability

    function lowercase(value) result(lower)
        character(len=*), intent(in) :: value !! name to convert to lower case
        character(len=len(value)) :: lower
        integer :: i, ch
        lower=value
        do i=1,len(value)
            ch=iachar(value(i:i))
            if (ch>=iachar('A') .and. ch<=iachar('Z')) lower(i:i)=achar(ch+32)
        end do
    end function lowercase

end module statsmodels_discretized_count
