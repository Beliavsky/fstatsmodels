! SPDX-License-Identifier: MIT
! Information-criterion comparisons for independent count-model fits.
! No invalid regular likelihood-ratio tests for zero-inflation boundaries.
module statsmodels_count_compare
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_glm, only: glm_results
    use statsmodels_discrete, only: discrete_results
    use statsmodels_zero_inflated, only: zero_inflated_results
    use statsmodels_hurdle, only: hurdle_results
    implicit none
    private
    integer, parameter :: dp=real64
    public :: compare_count_models, count_model_comparison_results

    type :: count_model_comparison_results
        !! AIC and BIC comparisons require identical observed responses and likelihood scales.
        character(len=12), allocatable :: names(:)   !! 'Poisson', 'NB2', 'ZIP', 'ZINB1' or 'ZINB2', 'HurdlePois', 'HurdleNB1', 'HurdleNB2'
        real(dp), allocatable :: llf(:)              !! maximized log likelihoods
        real(dp), allocatable :: aic(:)              !! Akaike information criteria
        real(dp), allocatable :: bic(:)              !! Bayesian information criteria
        real(dp), allocatable :: delta_aic(:)        !! AIC minus smallest fitted AIC
        real(dp), allocatable :: delta_bic(:)        !! BIC minus smallest fitted BIC
        real(dp), allocatable :: akaike_weight(:)    !! normalized exp(-delta AIC/2)
        real(dp), allocatable :: bic_weight(:)       !! normalized exp(-delta BIC/2)
        integer :: nobs=0                           !! common sample size
        integer :: nmodels=0                        !! count of supplied fits
        integer :: status=1                         !! 0 success
        character(len=160) :: message='Not calculated' !! status / caveat
    end type count_model_comparison_results
contains
    function compare_count_models(poisson,nb2,zip,zinb,hurdle_poisson,hurdle_nb2,hurdle_nb1) result(out)
        !! Compare any 2-7 supplied count-model fits via AIC/BIC, no hypothesis tests.
        type(glm_results), optional, intent(in) :: poisson !! glm_poisson results
        type(discrete_results), optional, intent(in) :: nb2 !! negative_binomial_fit results
        type(zero_inflated_results), optional, intent(in) :: zip !! zero_inflated_poisson_fit results
        type(zero_inflated_results), optional, intent(in) :: zinb !! zero_inflated_negative_binomial_fit results
        type(hurdle_results), optional, intent(in) :: hurdle_poisson !! hurdle Poisson results
        type(hurdle_results), optional, intent(in) :: hurdle_nb2 !! hurdle NB2 results
        type(hurdle_results), optional, intent(in) :: hurdle_nb1 !! hurdle NB1 results
        type(count_model_comparison_results) :: out       !! IC table and normalized weights
        integer :: n,j
        n=0
        if (present(poisson)) n=n+1
        if (present(nb2)) n=n+1
        if (present(zip)) n=n+1
        if (present(zinb)) n=n+1
        if (present(hurdle_poisson)) n=n+1
        if (present(hurdle_nb2)) n=n+1
        if (present(hurdle_nb1)) n=n+1
        if (n<2) then
            out%message='Supply at least two count models'
            return
        end if
        allocate(out%names(n),out%llf(n),out%aic(n),out%bic(n))
        j=0
        if (present(poisson)) then
            if (poisson%status/=0 .or. poisson%family/='poisson') then
                out%message='Invalid or unsuccessful Poisson fit'
                return
            end if
            j=j+1
            out%names(j)='Poisson'
            out%llf(j)=poisson%llf
            out%aic(j)=poisson%aic
            out%bic(j)=poisson%bic_llf
            out%nobs=poisson%nobs
        end if
        if (present(nb2)) then
            if (nb2%status/=0 .or. nb2%model/='negative_binomial') then
                out%message='Invalid or unsuccessful NB2 fit'
                return
            end if
            j=j+1
            out%names(j)='NB2'
            out%llf(j)=nb2%llf
            out%aic(j)=nb2%aic
            out%bic(j)=nb2%bic
            if (out%nobs==0) out%nobs=nb2%nobs
            if (nb2%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (present(zip)) then
            if (zip%status/=0 .or. zip%model/='zip') then
                out%message='Invalid or unsuccessful ZIP fit'
                return
            end if
            j=j+1
            out%names(j)='ZIP'
            out%llf(j)=zip%llf
            out%aic(j)=zip%aic
            out%bic(j)=zip%bic
            if (out%nobs==0) out%nobs=zip%nobs
            if (zip%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (present(zinb)) then
            if (zinb%status/=0 .or. (zinb%model/='zinb2' .and. zinb%model/='zinb1')) then
                out%message='Invalid or unsuccessful ZINB fit'
                return
            end if
            j=j+1
            out%names(j)=merge('ZINB1','ZINB2',zinb%model=='zinb1')
            out%llf(j)=zinb%llf
            out%aic(j)=zinb%aic
            out%bic(j)=zinb%bic
            if (out%nobs==0) out%nobs=zinb%nobs
            if (zinb%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (present(hurdle_poisson)) then
            if (hurdle_poisson%status/=0 .or. hurdle_poisson%model/='hpoisson') then
                out%message='Invalid or unsuccessful hurdle Poisson fit'
                return
            end if
            j=j+1
            out%names(j)='HurdlePois'
            out%llf(j)=hurdle_poisson%llf
            out%aic(j)=hurdle_poisson%aic
            out%bic(j)=hurdle_poisson%bic
            if (out%nobs==0) out%nobs=hurdle_poisson%nobs
            if (hurdle_poisson%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (present(hurdle_nb2)) then
            if (hurdle_nb2%status/=0 .or. hurdle_nb2%model/='hnb2') then
                out%message='Invalid or unsuccessful hurdle NB2 fit'
                return
            end if
            j=j+1
            out%names(j)='HurdleNB2'
            out%llf(j)=hurdle_nb2%llf
            out%aic(j)=hurdle_nb2%aic
            out%bic(j)=hurdle_nb2%bic
            if (out%nobs==0) out%nobs=hurdle_nb2%nobs
            if (hurdle_nb2%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (present(hurdle_nb1)) then
            if (hurdle_nb1%status/=0 .or. hurdle_nb1%model/='hnb1') then
                out%message='Invalid or unsuccessful hurdle NB1 fit'
                return
            end if
            j=j+1
            out%names(j)='HurdleNB1'
            out%llf(j)=hurdle_nb1%llf
            out%aic(j)=hurdle_nb1%aic
            out%bic(j)=hurdle_nb1%bic
            if (out%nobs==0) out%nobs=hurdle_nb1%nobs
            if (hurdle_nb1%nobs/=out%nobs) then
                out%message='Models must use the same number of observations'
                return
            end if
        end if
        if (out%nobs<1 .or. .not. all(ieee_is_finite(out%llf)) .or. &
            .not. all(ieee_is_finite(out%aic)) .or. .not. all(ieee_is_finite(out%bic))) then
            out%message='Missing or nonfinite model likelihood/IC'
            return
        end if
        out%nmodels=n
        out%delta_aic=out%aic-minval(out%aic)
        out%delta_bic=out%bic-minval(out%bic)
        out%akaike_weight=exp(-0.5_dp*out%delta_aic)
        out%akaike_weight=out%akaike_weight/sum(out%akaike_weight)
        out%bic_weight=exp(-0.5_dp*out%delta_bic)
        out%bic_weight=out%bic_weight/sum(out%bic_weight)
        out%status=0
        out%message='OK; caller must ensure identical outcomes, offsets and exposures'
    end function compare_count_models
end module statsmodels_count_compare
