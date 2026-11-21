! SPDX-License-Identifier: MIT
! Distribution functions in the spirit of statsmodels.distributions.discrete.
! These are stand-alone count distributions, not fitted regression models.
module statsmodels_discrete_distributions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_negative_inf
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: max_grid = 100000

    public :: count_distribution_results
    public :: genpoisson_p, truncatedpoisson, truncatednegbin
    public :: zipoisson, zigenpoisson, zinegbin

    type :: count_distribution_results
        real(dp), allocatable :: pmf(:)     !! P(Y = count(i)), same shape as requested counts
        real(dp), allocatable :: logpmf(:)  !! log probability, -Inf for impossible events
        real(dp), allocatable :: cdf(:)     !! P(Y <= count(i))
        real(dp), allocatable :: sf(:)      !! P(Y > count(i))
        integer :: status = 1              !! 0 on success, nonzero on invalid parameters
        character(len=160) :: message = 'Not evaluated'
    end type count_distribution_results

contains

    function genpoisson_p(counts, mu, alpha, p) result(res)
        integer, intent(in) :: counts(:)  !! points at which the generalized-Poisson distribution is evaluated
        real(dp), intent(in) :: mu       !! underlying positive mean parameter
        real(dp), intent(in) :: alpha    !! generalized-Poisson dispersion, permitted if 1+alpha*mu**(p-1)>0
        real(dp), intent(in) :: p        !! positive power parameter, usually 1 or 2
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'gp', alpha, p, 0.0_dp, -1)
    end function genpoisson_p

    function truncatedpoisson(counts, mu, truncation) result(res)
        integer, intent(in) :: counts(:) !! evaluation points
        real(dp), intent(in) :: mu       !! positive Poisson mean
        integer, intent(in) :: truncation !! integer lower truncation: retain Y > truncation, -1 means no truncation
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'tp', 0.0_dp, 2.0_dp, 0.0_dp, truncation)
    end function truncatedpoisson

    function truncatednegbin(counts, mu, alpha, p, truncation) result(res)
        integer, intent(in) :: counts(:) !! evaluation points
        real(dp), intent(in) :: mu       !! underlying positive negative-binomial mean
        real(dp), intent(in) :: alpha    !! positive dispersion coefficient
        real(dp), intent(in) :: p        !! NB variance power; variance is mu+alpha*mu**p
        integer, intent(in) :: truncation !! retain Y > truncation, -1 means no truncation
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'tn', alpha, p, 0.0_dp, truncation)
    end function truncatednegbin

    function zipoisson(counts, mu, w) result(res)
        integer, intent(in) :: counts(:) !! evaluation points
        real(dp), intent(in) :: mu       !! Poisson mean
        real(dp), intent(in) :: w        !! structural-zero probability in [0,1]
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'zp', 0.0_dp, 2.0_dp, w, -1)
    end function zipoisson

    function zigenpoisson(counts, mu, alpha, p, w) result(res)
        integer, intent(in) :: counts(:) !! evaluation points
        real(dp), intent(in) :: mu       !! generalized-Poisson mean parameter
        real(dp), intent(in) :: alpha    !! generalized-Poisson dispersion
        real(dp), intent(in) :: p        !! positive dispersion power
        real(dp), intent(in) :: w        !! structural-zero probability in [0,1]
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'zg', alpha, p, w, -1)
    end function zigenpoisson

    function zinegbin(counts, mu, alpha, p, w) result(res)
        integer, intent(in) :: counts(:) !! evaluation points
        real(dp), intent(in) :: mu       !! negative-binomial mean
        real(dp), intent(in) :: alpha    !! positive NB dispersion
        real(dp), intent(in) :: p        !! positive variance power
        real(dp), intent(in) :: w        !! structural-zero probability in [0,1]
        type(count_distribution_results) :: res
        res = evaluate_distribution(counts, mu, 'zn', alpha, p, w, -1)
    end function zinegbin

    function evaluate_distribution(counts, mu, family, alpha, power, inflation, truncation) result(res)
        integer, intent(in) :: counts(:)  !! requested evaluation points
        real(dp), intent(in) :: mu       !! positive count mean
        character(len=*), intent(in) :: family !! gp, tp, tn, zp, zg, zn
        real(dp), intent(in) :: alpha    !! dispersion coefficient
        real(dp), intent(in) :: power    !! variance power
        real(dp), intent(in) :: inflation !! structural zero mass
        integer, intent(in) :: truncation !! integer lower truncation
        type(count_distribution_results) :: res
        real(dp), allocatable :: base(:), cumulative(:), logbase(:)
        real(dp) :: tail, mass, accum, logtail, null_prob
        integer :: upper, i, k, j, cutoff
        logical :: is_truncated, is_inflated, is_nb, is_generalized

        res%message = 'Invalid discrete-distribution arguments'
        if (size(counts)==0) then
            res%message = 'At least one evaluation point is required'
            return
        end if
        if (.not.ieee_is_finite(mu) .or. .not.ieee_is_finite(alpha) .or. &
            .not.ieee_is_finite(power) .or. .not.ieee_is_finite(inflation)) then
            res%message = 'Parameters must be finite'
            return
        end if
        if (mu<=0.0_dp .or. power<=0.0_dp) then
            res%message = 'mu and p must be positive'
            return
        end if
        if (inflation<0.0_dp .or. inflation>1.0_dp) then
            res%message = 'Zero inflation w must lie between 0 and 1'
            return
        end if
        is_truncated = family=='tp' .or. family=='tn'
        is_inflated = family=='zp' .or. family=='zg' .or. family=='zn'
        is_nb = family=='tn' .or. family=='zn'
        is_generalized = family=='gp' .or. family=='zg'
        if (.not.(is_truncated .or. is_inflated .or. family=='gp')) then
            res%message = 'Unknown count distribution'
            return
        end if
        if (is_nb .and. alpha<=0.0_dp) then
            res%message = 'Negative-binomial alpha must be positive'
            return
        end if
        if (is_generalized) then
            if (1.0_dp+alpha*mu**(power-1.0_dp)<=0.0_dp) then
                res%message = 'Generalized-Poisson dispersion gives an invalid scale'
                return
            end if
        end if
        if (is_truncated .and. truncation < -1) then
            res%message = 'Truncation must be at least -1'
            return
        end if
        upper = max(0,maxval(counts))
        if (is_truncated) upper=max(upper,truncation+1)
        if (upper>max_grid) then
            res%message = 'Maximum requested count or truncation exceeds grid limit'
            return
        end if
        allocate(base(0:upper),logbase(0:upper),cumulative(0:upper))
        do i=0,upper
            if (is_nb) then
                logbase(i) = nb_logpmf(i,mu,alpha,power)
            else if (is_generalized) then
                logbase(i) = generalized_logpmf(i,mu,alpha,power)
            else
                logbase(i) = real(i,dp)*log(mu)-mu-log_gamma(real(i+1,dp))
            end if
            if (ieee_is_finite(logbase(i))) then
                base(i)=exp(logbase(i))
            else
                base(i)=0.0_dp
            end if
        end do
        accum=0.0_dp
        do i=0,upper
            accum=accum+base(i)
            cumulative(i)=min(1.0_dp,accum)
        end do
        tail=1.0_dp
        logtail=0.0_dp
        cutoff=-1
        if (is_truncated) then
            cutoff=truncation
            if (cutoff>=0) tail=max(0.0_dp,1.0_dp-cumulative(cutoff))
            if (tail<=0.0_dp) then
                res%message='Truncation leaves no numerically resolvable probability mass'
                return
            end if
            logtail=log(tail)
        end if
        null_prob=0.0_dp
        if (is_inflated) null_prob=inflation+(1.0_dp-inflation)*base(0)

        allocate(res%pmf(size(counts)),res%logpmf(size(counts)), &
                 res%cdf(size(counts)),res%sf(size(counts)))
        do j=1,size(counts)
            k=counts(j)
            mass=0.0_dp
            if (k<0 .or. (is_truncated .and. k<=cutoff)) then
                res%logpmf(j)=ieee_value(0.0_dp,ieee_negative_inf)
                res%cdf(j)=0.0_dp
            else
                if (is_truncated) then
                    res%logpmf(j)=logbase(k)-logtail
                    mass=base(k)/tail
                    if (cutoff<0) then
                        res%cdf(j)=cumulative(k)
                    else
                        ! Sum the retained mass directly to avoid cancellation for small tails.
                        res%cdf(j)=min(1.0_dp, sum(base(cutoff+1:k))/tail)
                    end if
                else if (is_inflated) then
                    if (k==0) then
                        mass=null_prob
                        res%logpmf(j)=safe_log(mass)
                    else
                        mass=(1.0_dp-inflation)*base(k)
                        res%logpmf(j)=safe_log(1.0_dp-inflation)+logbase(k)
                    end if
                    res%cdf(j)=inflation+(1.0_dp-inflation)*cumulative(k)
                else
                    mass=base(k)
                    res%logpmf(j)=logbase(k)
                    res%cdf(j)=cumulative(k)
                end if
            end if
            res%pmf(j)=min(1.0_dp,max(0.0_dp,mass))
            res%cdf(j)=min(1.0_dp,max(0.0_dp,res%cdf(j)))
            res%sf(j)=1.0_dp-res%cdf(j)
        end do
        res%status=0
        res%message='OK'
    end function evaluate_distribution

    pure function generalized_logpmf(k,mu,alpha,power) result(val)
        integer, intent(in) :: k             !! count (nonnegative)
        real(dp), intent(in) :: mu            !! positive mean parameter
        real(dp), intent(in) :: alpha         !! generalized-Poisson dispersion
        real(dp), intent(in) :: power         !! positive power
        real(dp) :: val
        real(dp) :: a1, a2
        a1=1.0_dp+alpha*mu**(power-1.0_dp)
        a2=mu+(a1-1.0_dp)*real(k,dp)
        if (a2<=0.0_dp) then
            val=ieee_value(0.0_dp,ieee_negative_inf)
        else
            val=log(mu)+real(k-1,dp)*log(a2)-real(k,dp)*log(a1) &
                -log_gamma(real(k+1,dp))-a2/a1
        end if
    end function generalized_logpmf

    pure function nb_logpmf(k,mu,alpha,power) result(val)
        integer, intent(in) :: k             !! nonnegative count
        real(dp), intent(in) :: mu            !! positive mean
        real(dp), intent(in) :: alpha         !! positive dispersion
        real(dp), intent(in) :: power         !! positive variance power
        real(dp) :: val
        real(dp) :: r, prob
        r=mu**(2.0_dp-power)/alpha
        prob=r/(r+mu)
        val=log_gamma(real(k,dp)+r)-log_gamma(r)-log_gamma(real(k+1,dp)) &
            +r*log(prob)+real(k,dp)*log(1.0_dp-prob)
    end function nb_logpmf

    pure function safe_log(p) result(val)
        real(dp), intent(in) :: p             !! nonnegative probability
        real(dp) :: val
        if (p<=0.0_dp) then
            val=ieee_value(0.0_dp,ieee_negative_inf)
        else
            val=log(p)
        end if
    end function safe_log
end module statsmodels_discrete_distributions
