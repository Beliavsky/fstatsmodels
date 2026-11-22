! SPDX-License-Identifier: MIT
! Large-sample two-sample power calculations corresponding to functions in
! statsmodels.stats.proportion and statsmodels.stats.rates (0.14.6).
module statsmodels_power_planning
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_power, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=sqrt(2.0_dp)

    type, public :: two_sample_power_results
        integer :: status=1                         !! 0 for valid result
        character(len=180) :: message='Not evaluated' !! status and diagnostics
        real(dp) :: power=0.0_dp                    !! probability of rejecting H0
        real(dp) :: std_null=0.0_dp                 !! unscaled null standard error
        real(dp) :: std_alt=0.0_dp                  !! unscaled alternative standard error
        real(dp) :: p_pooled=0.0_dp                 !! proportions: H0 pooled probability
        real(dp) :: effect=0.0_dp                   !! difference or log-ratio from null
        real(dp) :: nobs1=0.0_dp                    !! first group sample count
        real(dp) :: nobs2=0.0_dp                    !! second group sample count
        real(dp) :: alpha=0.05_dp                   !! significance level
    end type two_sample_power_results

    type, public :: two_sample_size_results
        integer :: status=1                         !! 0 for valid result
        character(len=180) :: message='Not evaluated' !! status and diagnostics
        real(dp) :: nobs1=0.0_dp                    !! required first group size (unrounded)
        real(dp) :: nobs2=0.0_dp                    !! required second group size (unrounded)
        real(dp) :: target_power=0.0_dp             !! desired power
        real(dp) :: std_null=0.0_dp                 !! unscaled null standard error
        real(dp) :: std_alt=0.0_dp                  !! unscaled alternative standard error
        real(dp) :: p_pooled=0.0_dp                 !! pooled proportion under H0
    end type two_sample_size_results



    ! Simultaneous one-sided rejection for rate-ratio equivalence.  The
    ! `power_margins` fields are *non-rejection tail probabilities*, matching
    ! the internal statsmodels _power_equivalence_het return convention.
    type, public :: rate_equivalence_power_results
        integer :: status=1                          !! 0 for successful evaluation
        character(len=180) :: message='Not evaluated' !! status and diagnostics
        real(dp) :: power=0.0_dp                     !! simultaneous equivalence-test power
        real(dp) :: power_margins(2)=0.0_dp          !! lower, upper non-rejection tails
        real(dp) :: std_null_low=0.0_dp              !! lower null standard error, unscaled
        real(dp) :: std_null_upp=0.0_dp              !! upper null standard error, unscaled
        real(dp) :: std_alt=0.0_dp                   !! alternative standard error, unscaled
        real(dp) :: effect_low=0.0_dp                !! log(rate1/rate2)-log(low)
        real(dp) :: effect_upp=0.0_dp                !! log(rate1/rate2)-log(upp)
        real(dp) :: nobs1=0.0_dp                     !! first group sample count
        real(dp) :: nobs2=0.0_dp                     !! second group sample count
        real(dp) :: nobs_ratio=1.0_dp                !! nobs2/nobs1
        real(dp) :: alpha=0.05_dp                    !! significance level of each one-sided test
    end type rate_equivalence_power_results

    public :: power_proportions_2indep, samplesize_proportions_2indep_onetail
    public :: power_poisson_ratio_2indep, power_poisson_diff_2indep
    public :: power_negbin_ratio_2indep
    public :: power_equivalence_poisson_2indep, power_equivalence_neginb_2indep
contains
    pure real(dp) function gaussian_cdf(x) result(v)
        real(dp), intent(in) :: x                  !! normalized deviate
        v=0.5_dp*erfc(-x/sqrt2)
    end function gaussian_cdf

    pure real(dp) function gaussian_sf(x) result(v)
        real(dp), intent(in) :: x                  !! normalized deviate
        v=0.5_dp*erfc(x/sqrt2)
    end function gaussian_sf

    pure integer function alternative_code(alternative) result(code)
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        code=0
        if (.not.present(alternative)) return
        select case(trim(adjustl(alternative)))
        case('two-sided','2s')
            code=0
        case('larger')
            code=1
        case('smaller')
            code=-1
        case default
            code=99
        end select
    end function alternative_code

    pure real(dp) function normal_power_het_local(effect,n,alpha,s0,s1,code) result(p)
        !! Two-sided or one-sided Z-test power when null and alternative SE differ.
        real(dp), intent(in) :: effect             !! alternative-minus-null effect
        real(dp), intent(in) :: n                  !! first-group sample count
        real(dp), intent(in) :: alpha              !! significance level
        real(dp), intent(in) :: s0                 !! unscaled null standard error
        real(dp), intent(in) :: s1                 !! unscaled alternative standard error
        integer, intent(in) :: code                !! 0 two-sided, 1 larger, -1 smaller
        real(dp) :: z, shift
        z=normal_ppf(1.0_dp-merge(alpha*0.5_dp,alpha,code==0))
        shift=effect*sqrt(n)/s1
        p=0.0_dp
        if (code==0 .or. code==1) p=p+gaussian_sf(z*s0/s1-shift)
        if (code==0 .or. code==-1) p=p+gaussian_cdf(-z*s0/s1-shift)
        p=max(0.0_dp,min(1.0_dp,p))
    end function normal_power_het_local

    function power_proportions_2indep(diff,prop2,nobs1,ratio,alpha,value,alternative) result(res)
        !! Power for a two-independent-proportion Z test with pooled H0 variance.
        real(dp), intent(in) :: diff                 !! p1-p2 under alternative
        real(dp), intent(in) :: prop2                !! group-2 success probability
        real(dp), intent(in) :: nobs1                !! group-1 sample size (may be fractional)
        real(dp), optional, intent(in) :: ratio      !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: alpha      !! size, default 0.05
        real(dp), optional, intent(in) :: value      !! null difference, only 0 supported
        character(len=*), optional, intent(in) :: alternative !! two-sided/larger/smaller
        type(two_sample_power_results) :: res
        real(dp) :: p1,r,a,v,pooled,v0,v1
        integer :: code
        r=1.0_dp
        a=0.05_dp
        v=0.0_dp
        if (present(ratio)) r=ratio
        if (present(alpha)) a=alpha
        if (present(value)) v=value
        code=alternative_code(alternative)
        res%message='Require finite probabilities in [0,1], nobs1>0, ratio>0, 0<alpha<1, value=0'
        p1=prop2+diff
        if (.not.all(ieee_is_finite([diff,prop2,p1,nobs1,r,a,v]))) return
        if (prop2<0.0_dp .or. prop2>1.0_dp .or. p1<0.0_dp .or. p1>1.0_dp) return
        if (nobs1<=0.0_dp .or. r<=0.0_dp .or. a<=0.0_dp .or. a>=1.0_dp .or. v/=0.0_dp) return
        res%message='Alternative must be two-sided, larger or smaller'
        if (code==99) return
        pooled=(p1+r*prop2)/(1.0_dp+r)
        v0=pooled*(1.0_dp-pooled)*(1.0_dp+1.0_dp/r)
        v1=p1*(1.0_dp-p1)+prop2*(1.0_dp-prop2)/r
        res%message='Both null and alternative variance must be positive'
        if (v0<=0.0_dp .or. v1<=0.0_dp) return
        res%std_null=sqrt(v0)
        res%std_alt=sqrt(v1)
        res%p_pooled=pooled
        res%nobs1=nobs1
        res%nobs2=r*nobs1
        res%alpha=a
        res%effect=diff
        res%power=normal_power_het_local(diff,nobs1,a,res%std_null,res%std_alt,code)
        res%status=0
        res%message='OK'
    end function power_proportions_2indep

    function samplesize_proportions_2indep_onetail(diff,prop2,power,ratio,alpha,value,alternative) result(res)
        !! Explicit *one-tail* approximation, even for two-sided tests, as in statsmodels.
        real(dp), intent(in) :: diff                 !! p1-p2 under alternative, must be nonzero
        real(dp), intent(in) :: prop2                !! group-2 success probability
        real(dp), intent(in) :: power                !! target power, (0,1)
        real(dp), optional, intent(in) :: ratio      !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: alpha      !! test size, default 0.05
        real(dp), optional, intent(in) :: value      !! null difference, only 0 supported
        character(len=*), optional, intent(in) :: alternative !! two-sided/larger/smaller
        type(two_sample_size_results) :: res
        type(two_sample_power_results) :: base
        real(dp) :: r,a,v,za,zp,step
        integer :: code
        r=1.0_dp
        a=0.05_dp
        v=0.0_dp
        if (present(ratio)) r=ratio
        if (present(alpha)) a=alpha
        if (present(value)) v=value
        code=alternative_code(alternative)
        res%message='Power must be in (0,1) and difference nonzero'
        if (.not.ieee_is_finite(power) .or. .not.ieee_is_finite(diff)) return
        if (power<=0.0_dp .or. power>=1.0_dp .or. diff==0.0_dp) return
        base=power_proportions_2indep(diff,prop2,1.0_dp,ratio=r,alpha=a,value=v,alternative=alternative)
        res%message=base%message
        if (base%status/=0) return
        res%target_power=power
        res%std_null=base%std_null
        res%std_alt=base%std_alt
        res%p_pooled=base%p_pooled
        za=normal_ppf(1.0_dp-merge(a*0.5_dp,a,code==0))
        zp=normal_ppf(power)
        step=max(0.0_dp,za*res%std_null+zp*res%std_alt)
        res%nobs1=(step/abs(diff))**2
        res%nobs2=r*res%nobs1
        res%status=0
        res%message='OK'
    end function samplesize_proportions_2indep_onetail

    function power_poisson_ratio_2indep(rate1,rate2,nobs1,nobs_ratio,exposure,value,alpha, &
                                        dispersion,alternative,method_var) result(res)
        !! Z-power for log-rate ratio with alternative or constrained score variance.
        real(dp), intent(in) :: rate1               !! treatment Poisson rate, >0
        real(dp), intent(in) :: rate2               !! reference Poisson rate, >0
        real(dp), intent(in) :: nobs1               !! group-1 observation count, >0
        real(dp), optional, intent(in) :: nobs_ratio !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: exposure   !! per-observation exposure, default 1
        real(dp), optional, intent(in) :: value      !! H0 rate ratio, default 1 (Python 0.14.6 defaults 0)
        real(dp), optional, intent(in) :: alpha      !! size, default 0.05
        real(dp), optional, intent(in) :: dispersion !! multiplicative dispersion, default 1
        character(len=*), optional, intent(in) :: alternative !! default smaller as Python
        character(len=*), optional, intent(in) :: method_var  !! alt or score
        type(two_sample_power_results) :: res
        real(dp) :: r,e,v,a,disp,variance_alt,variance_null
        integer :: code
        character(len=16) :: meth
        r=1.0_dp
        e=1.0_dp
        v=1.0_dp
        a=0.05_dp
        disp=1.0_dp
        meth='alt'
        if (present(nobs_ratio)) r=nobs_ratio
        if (present(exposure)) e=exposure
        if (present(value)) v=value
        if (present(alpha)) a=alpha
        if (present(dispersion)) disp=dispersion
        if (present(method_var)) meth=trim(method_var)
        code=-1
        if (present(alternative)) code=alternative_code(alternative)
        res%message='Require positive finite rates, count, ratio, exposure, null ratio and dispersion'
        if (.not.all(ieee_is_finite([rate1,rate2,nobs1,r,e,v,a,disp]))) return
        if (min(rate1,rate2,nobs1,r,e,v,disp)<=0.0_dp) return
        if (a<=0.0_dp .or. a>=1.0_dp .or. code==99) return
        variance_alt=disp/e*(1.0_dp/rate1+1.0_dp/(r*rate2))
        select case(trim(meth))
        case('alt')
            variance_null=variance_alt
        case('score')
            variance_null=disp/e*(1.0_dp+v/r)**2/(v/r*(rate1+r*rate2))
        case default
            res%message='method_var must be alt or score'
            return
        end select
        res%message='Null and alternative variances must be positive'
        if (variance_alt<=0.0_dp .or. variance_null<=0.0_dp) return
        res%std_null=sqrt(variance_null)
        res%std_alt=sqrt(variance_alt)
        res%effect=log(rate1/rate2)-log(v)
        res%nobs1=nobs1
        res%nobs2=nobs1*r
        res%alpha=a
        res%power=normal_power_het_local(res%effect,nobs1,a,res%std_null,res%std_alt,code)
        res%status=0
        res%message='OK'
    end function power_poisson_ratio_2indep

    function power_poisson_diff_2indep(rate1,rate2,nobs1,nobs_ratio,alpha,value, &
                                       method_var,alternative) result(res)
        !! Z-power of the difference of two independent Poisson means/rates.
        real(dp), intent(in) :: rate1               !! treatment Poisson rate, >0
        real(dp), intent(in) :: rate2               !! reference Poisson rate, >0
        real(dp), intent(in) :: nobs1               !! group-1 count, >0
        real(dp), optional, intent(in) :: nobs_ratio !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: alpha      !! size, default 0.05
        real(dp), optional, intent(in) :: value      !! H0 difference, default 0
        character(len=*), optional, intent(in) :: method_var  !! score (default) or alt
        character(len=*), optional, intent(in) :: alternative !! two-sided/larger/smaller
        type(two_sample_power_results) :: res
        real(dp) :: r,a,v,variance_alt,variance_null,dt,r2,r1,pooled
        integer :: code
        character(len=16) :: meth
        r=1.0_dp
        a=0.05_dp
        v=0.0_dp
        meth='score'
        if (present(nobs_ratio)) r=nobs_ratio
        if (present(alpha)) a=alpha
        if (present(value)) v=value
        if (present(method_var)) meth=trim(method_var)
        code=alternative_code(alternative)
        res%message='Require positive finite rates, group count, ratio and significance in (0,1)'
        if (.not.all(ieee_is_finite([rate1,rate2,nobs1,r,a,v]))) return
        if (min(rate1,rate2,nobs1,r)<=0.0_dp .or. a<=0.0_dp .or. a>=1.0_dp .or. code==99) return
        variance_alt=rate1+rate2/r
        pooled=(rate1+r*rate2)/(1.0_dp+r)
        select case(trim(meth))
        case('alt')
            variance_null=variance_alt
        case('score')
            dt=pooled-v
            r2=0.5_dp*(dt+sqrt(dt**2+4.0_dp*v*r*rate2/(1.0_dp+r)))
            r1=r2+v
            variance_null=r1+r2/r
        case default
            res%message='method_var must be score or alt'
            return
        end select
        res%message='Null variance must be positive'
        if (variance_null<=0.0_dp .or. .not.ieee_is_finite(variance_null)) return
        res%std_null=sqrt(variance_null)
        res%std_alt=sqrt(variance_alt)
        res%effect=rate1-rate2-v
        res%nobs1=nobs1
        res%nobs2=nobs1*r
        res%alpha=a
        res%power=normal_power_het_local(res%effect,nobs1,a,res%std_null,res%std_alt,code)
        res%status=0
        res%message='OK'
    end function power_poisson_diff_2indep

    function power_negbin_ratio_2indep(rate1,rate2,nobs1,nobs_ratio,exposure,value, &
                                       alpha,dispersion,alternative,method_var) result(res)
        !! Negative-binomial log-rate-ratio Wald/score power (Zhu and Lakkis).
        real(dp), intent(in) :: rate1               !! treatment NB rate, >0
        real(dp), intent(in) :: rate2               !! reference NB rate, >0
        real(dp), intent(in) :: nobs1               !! first-group count, >0
        real(dp), optional, intent(in) :: nobs_ratio !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: exposure   !! per-observation exposure, default 1
        real(dp), optional, intent(in) :: value      !! H0 rate ratio, default 1
        real(dp), optional, intent(in) :: alpha      !! size, default 0.05
        real(dp), optional, intent(in) :: dispersion !! NB dispersion >=0, default 0.01
        character(len=*), optional, intent(in) :: alternative !! default two-sided
        character(len=*), optional, intent(in) :: method_var  !! alt/ftotal/score
        type(two_sample_power_results) :: res
        real(dp) :: r,e,v,a,disp,variance_alt,variance_null,inv_ratio,qa,qb,qc,r0,disc
        integer :: code
        character(len=16) :: meth
        r=1.0_dp
        e=1.0_dp
        v=1.0_dp
        a=0.05_dp
        disp=0.01_dp
        meth='alt'
        if (present(nobs_ratio)) r=nobs_ratio
        if (present(exposure)) e=exposure
        if (present(value)) v=value
        if (present(alpha)) a=alpha
        if (present(dispersion)) disp=dispersion
        if (present(method_var)) meth=trim(method_var)
        code=alternative_code(alternative)
        res%message='Require positive finite rates, count, ratio, exposure, null ratio; dispersion>=0'
        if (.not.all(ieee_is_finite([rate1,rate2,nobs1,r,e,v,a,disp]))) return
        if (min(rate1,rate2,nobs1,r,e,v)<=0.0_dp .or. disp<0.0_dp) return
        if (a<=0.0_dp .or. a>=1.0_dp .or. code==99) return
        variance_alt=(1.0_dp/rate1+1.0_dp/(r*rate2))/e + (1.0_dp+r)/r*disp
        select case(trim(meth))
        case('alt')
            variance_null=variance_alt
        case('ftotal')
            variance_null=(1.0_dp+v*r)**2/(e*r*v*(rate1+r*rate2))+(1.0_dp+r)/r*disp
        case('score')
            inv_ratio=1.0_dp/r
            qa=-disp*e*v*(1.0_dp+inv_ratio)
            qb=disp*e*(rate2*v+inv_ratio*rate1)-(1.0_dp+inv_ratio*v)
            qc=rate2+inv_ratio*rate1
            if (disp==0.0_dp) then
                r0=-qc/qb
            else
                disc=qb**2-4.0_dp*qa*qc
                res%message='No positive constrained negative-binomial reference rate'
                if (disc<0.0_dp) return
                r0=(-qb-sqrt(disc))/(2.0_dp*qa)
            end if
            res%message='No positive constrained negative-binomial reference rate'
            if (r0<=0.0_dp .or. .not.ieee_is_finite(r0)) return
            variance_null=(1.0_dp/e/r0*(1.0_dp+1.0_dp/(v*inv_ratio)) + &
                           (1.0_dp+inv_ratio)/inv_ratio*disp)*inv_ratio
        case default
            res%message='method_var must be alt, ftotal or score'
            return
        end select
        res%message='Null and alternative variances must be positive'
        if (variance_alt<=0.0_dp .or. variance_null<=0.0_dp) return
        res%std_null=sqrt(variance_null)
        res%std_alt=sqrt(variance_alt)
        res%effect=log(rate1/rate2)-log(v)
        res%nobs1=nobs1
        res%nobs2=r*nobs1
        res%alpha=a
        res%power=normal_power_het_local(res%effect,nobs1,a,res%std_null,res%std_alt,code)
        res%status=0
        res%message='OK'
    end function power_negbin_ratio_2indep


    pure subroutine equivalence_tail_power(effect_low,effect_upp,observations, &
            alpha,std_null_low,std_null_upp,std_alt,power,tails)
        !! statsmodels.stats.rates._power_equivalence_het TOST approximation.
        real(dp), intent(in) :: effect_low            !! log-rate ratio minus log lower margin
        real(dp), intent(in) :: effect_upp            !! log-rate ratio minus log upper margin
        real(dp), intent(in) :: observations          !! variance scaling observation count
        real(dp), intent(in) :: alpha                 !! one-sided significance level
        real(dp), intent(in) :: std_null_low          !! lower null standard deviation (unscaled)
        real(dp), intent(in) :: std_null_upp          !! upper null standard deviation (unscaled)
        real(dp), intent(in) :: std_alt               !! alternative standard deviation (unscaled)
        real(dp), intent(out) :: power                !! simultaneous equivalence power
        real(dp), intent(out) :: tails(2)             !! two non-rejection tail probabilities
        real(dp) :: crit,root_n
        crit=normal_ppf(1.0_dp-alpha)
        root_n=sqrt(observations)
        tails(1)=gaussian_sf((root_n*effect_low-crit*std_null_low)/std_alt)
        tails(2)=gaussian_cdf((root_n*effect_upp+crit*std_null_upp)/std_alt)
        power=1.0_dp-(tails(1)+tails(2))
    end subroutine equivalence_tail_power

    function power_equivalence_poisson_2indep(rate1,rate2,nobs1,low,upp,nobs_ratio, &
                                              exposure,alpha,dispersion,method_var) result(res)
        !! Large-sample power for equivalence of two independent Poisson rates.
        !! The nobs2 scaling reproduces statsmodels.stats.rates 0.14.6.
        real(dp), intent(in) :: rate1                !! rate in treatment group, >0
        real(dp), intent(in) :: rate2                !! rate in reference group, >0
        real(dp), intent(in) :: nobs1                !! number in treatment group, >0
        real(dp), intent(in) :: low                  !! lower rate-ratio equivalence margin, >0
        real(dp), intent(in) :: upp                  !! upper rate-ratio equivalence margin, >low
        real(dp), optional, intent(in) :: nobs_ratio !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: exposure   !! per-observation exposure, default 1
        real(dp), optional, intent(in) :: alpha      !! each one-sided test size, default 0.05
        real(dp), optional, intent(in) :: dispersion !! multiplicative dispersion, default 1
        character(len=*), optional, intent(in) :: method_var !! alt or score; default alt
        type(rate_equivalence_power_results) :: res
        real(dp) :: ratio,expo,level,disp,v1,v0low,v0upp,rate_ratio
        character(len=16) :: meth
        ratio=1.0_dp
        expo=1.0_dp
        level=0.05_dp
        disp=1.0_dp
        meth='alt'
        if (present(nobs_ratio)) ratio=nobs_ratio
        if (present(exposure)) expo=exposure
        if (present(alpha)) level=alpha
        if (present(dispersion)) disp=dispersion
        if (present(method_var)) meth=trim(adjustl(method_var))
        res%message='Rates, margins, counts, ratio, exposure, and dispersion must be positive and finite'
        if (.not.all(ieee_is_finite([rate1,rate2,nobs1,low,upp,ratio,expo,level,disp]))) return
        if (min(rate1,rate2,nobs1,low,upp,ratio,expo,disp)<=0.0_dp) return
        res%message='Require lower margin < upper margin and 0 < alpha < 1'
        if (low>=upp .or. level<=0.0_dp .or. level>=1.0_dp) return
        v1=disp/expo*(1.0_dp/rate1+1.0_dp/(ratio*rate2))
        select case(trim(meth))
        case('alt')
            v0low=v1
            v0upp=v1
        case('score')
            v0low=disp/expo*(1.0_dp+low*ratio)**2 / &
                  (low*ratio*(rate1+ratio*rate2))
            v0upp=disp/expo*(1.0_dp+upp*ratio)**2 / &
                  (upp*ratio*(rate1+ratio*rate2))
        case default
            res%message='method_var must be alt or score'
            return
        end select
        res%message='Null and alternative variances must be positive and finite'
        if (.not.all(ieee_is_finite([v0low,v0upp,v1]))) return
        if (min(v0low,v0upp,v1)<=0.0_dp) return
        rate_ratio=rate1/rate2
        res%message='Rate ratio must be finite and positive'
        if (.not.ieee_is_finite(rate_ratio) .or. rate_ratio<=0.0_dp) return
        res%std_null_low=sqrt(v0low)
        res%std_null_upp=sqrt(v0upp)
        res%std_alt=sqrt(v1)
        res%effect_low=log(rate_ratio)-log(low)
        res%effect_upp=log(rate_ratio)-log(upp)
        res%nobs1=nobs1
        res%nobs2=ratio*nobs1
        res%nobs_ratio=ratio
        res%alpha=level
        res%message='Computed power must be finite'
        call equivalence_tail_power(res%effect_low,res%effect_upp,res%nobs2,level, &
            res%std_null_low,res%std_null_upp,res%std_alt,res%power,res%power_margins)
        if (.not.ieee_is_finite(res%power)) return
        res%status=0
        res%message='OK'
    end function power_equivalence_poisson_2indep

    pure subroutine nb_score_equivalence_variance(rate1,rate2,ratio,exposure,margin,dispersion,variance,ok)
        !! statsmodels.stats.rates._var_cmle_negbin[0] for a null rate ratio.
        real(dp), intent(in) :: rate1                !! treatment rate, positive
        real(dp), intent(in) :: rate2                !! reference rate, positive
        real(dp), intent(in) :: ratio                !! nobs2/nobs1, positive
        real(dp), intent(in) :: exposure             !! exposure per observation, positive
        real(dp), intent(in) :: margin               !! constrained rate ratio, positive
        real(dp), intent(in) :: dispersion           !! NB dispersion, nonnegative
        real(dp), intent(out) :: variance            !! constrained null variance
        logical, intent(out) :: ok                   !! false on invalid constrained solution
        real(dp) :: invratio,qa,qb,qc,disc,r0
        ok=.false.
        variance=0.0_dp
        invratio=1.0_dp/ratio
        qa=-dispersion*exposure*margin*(1.0_dp+invratio)
        qb=dispersion*exposure*(rate2*margin+invratio*rate1) - (1.0_dp+invratio*margin)
        qc=rate2+invratio*rate1
        if (dispersion==0.0_dp) then
            if (qb==0.0_dp) return
            r0=-qc/qb
        else
            disc=qb**2-4.0_dp*qa*qc
            if (disc<0.0_dp .or. .not.ieee_is_finite(disc)) return
            r0=(-qb-sqrt(disc))/(2.0_dp*qa)
        end if
        if (.not.ieee_is_finite(r0) .or. r0<=0.0_dp) return
        variance=(1.0_dp/exposure/r0*(1.0_dp+1.0_dp/(margin*invratio)) + &
                  (1.0_dp+invratio)/invratio*dispersion)*invratio
        ok=ieee_is_finite(variance) .and. variance>0.0_dp
    end subroutine nb_score_equivalence_variance

    function power_equivalence_neginb_2indep(rate1,rate2,nobs1,low,upp,nobs_ratio, &
                                              exposure,alpha,dispersion,method_var) result(res)
        !! Zhu-Lakkis NB rate-ratio equivalence power as in statsmodels 0.14.6.
        real(dp), intent(in) :: rate1                !! treatment NB rate, >0
        real(dp), intent(in) :: rate2                !! reference NB rate, >0
        real(dp), intent(in) :: nobs1                !! treatment-group sample count, >0
        real(dp), intent(in) :: low                  !! lower equivalence margin, >0
        real(dp), intent(in) :: upp                  !! upper equivalence margin, >low
        real(dp), optional, intent(in) :: nobs_ratio !! nobs2/nobs1, default 1
        real(dp), optional, intent(in) :: exposure   !! observation exposure, default 1
        real(dp), optional, intent(in) :: alpha      !! one-sided size, default 0.05
        real(dp), optional, intent(in) :: dispersion !! NB dispersion >= 0, default 0
        character(len=*), optional, intent(in) :: method_var !! alt/ftotal/score
        type(rate_equivalence_power_results) :: res
        real(dp) :: ratio,expo,level,disp,v1,v0low,v0upp,rate_ratio
        character(len=16) :: meth
        logical :: ok
        ratio=1.0_dp
        expo=1.0_dp
        level=0.05_dp
        disp=0.0_dp
        meth='alt'
        if (present(nobs_ratio)) ratio=nobs_ratio
        if (present(exposure)) expo=exposure
        if (present(alpha)) level=alpha
        if (present(dispersion)) disp=dispersion
        if (present(method_var)) meth=trim(adjustl(method_var))
        res%message='Require positive finite rates, margins, counts, ratio and exposure; dispersion >= 0'
        if (.not.all(ieee_is_finite([rate1,rate2,nobs1,low,upp,ratio,expo,level,disp]))) return
        if (min(rate1,rate2,nobs1,low,upp,ratio,expo)<=0.0_dp .or. disp<0.0_dp) return
        res%message='Require lower margin < upper margin and 0 < alpha < 1'
        if (low>=upp .or. level<=0.0_dp .or. level>=1.0_dp) return
        ! Match the published statsmodels implementation (including its
        ! 1/rate2+1/(ratio*rate1) alternative variance convention).
        v1=(1.0_dp/rate2+1.0_dp/(ratio*rate1))/expo + (1.0_dp+ratio)/ratio*disp
        select case(trim(meth))
        case('alt')
            v0low=v1
            v0upp=v1
        case('ftotal')
            v0low=(1.0_dp+low*ratio)**2 / (expo*ratio*low*(rate1+ratio*rate2)) + &
                  (1.0_dp+ratio)/ratio*disp
            v0upp=(1.0_dp+upp*ratio)**2 / (expo*ratio*upp*(rate1+ratio*rate2)) + &
                  (1.0_dp+ratio)/ratio*disp
        case('score')
            call nb_score_equivalence_variance(rate1,rate2,ratio,expo,low,disp,v0low,ok)
            res%message='Cannot compute constrained NB variance at lower margin'
            if (.not.ok) return
            call nb_score_equivalence_variance(rate1,rate2,ratio,expo,upp,disp,v0upp,ok)
            res%message='Cannot compute constrained NB variance at upper margin'
            if (.not.ok) return
        case default
            res%message='method_var must be alt, ftotal or score'
            return
        end select
        res%message='Null and alternative variances must be positive and finite'
        if (.not.all(ieee_is_finite([v0low,v0upp,v1]))) return
        if (min(v0low,v0upp,v1)<=0.0_dp) return
        rate_ratio=rate1/rate2
        res%message='Rate ratio must be positive and finite'
        if (.not.ieee_is_finite(rate_ratio) .or. rate_ratio<=0.0_dp) return
        res%std_null_low=sqrt(v0low)
        res%std_null_upp=sqrt(v0upp)
        res%std_alt=sqrt(v1)
        res%effect_low=log(rate_ratio)-log(low)
        res%effect_upp=log(rate_ratio)-log(upp)
        res%nobs1=nobs1
        res%nobs2=ratio*nobs1
        res%nobs_ratio=ratio
        res%alpha=level
        res%message='Computed power must be finite'
        call equivalence_tail_power(res%effect_low,res%effect_upp,nobs1,level, &
            res%std_null_low,res%std_null_upp,res%std_alt,res%power,res%power_margins)
        if (.not.ieee_is_finite(res%power)) return
        res%status=0
        res%message='OK'
    end function power_equivalence_neginb_2indep

end module statsmodels_power_planning
