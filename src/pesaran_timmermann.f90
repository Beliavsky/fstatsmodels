! SPDX-License-Identifier: MIT
! Pesaran-Timmermann (1992) test of directional predictive accuracy.
! Independently implemented from the statsmodels 0.15.x published equations.
module statsmodels_pesaran_timmermann
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.4142135623730950488016887242097_dp
    public :: pesaran_timmermann, pesaran_timmermann_test, pesaran_timmermann_results

    type :: pesaran_timmermann_results
        !! Asymptotic normal test for independence of realized and predicted directions.
        real(dp) :: statistic = 0.0_dp      !! signed directional accuracy z statistic
        real(dp) :: pvalue = 0.0_dp         !! normal tail probability for alternative
        real(dp) :: p_hat = 0.0_dp          !! observed proportion of correct directions
        real(dp) :: p_ind = 0.0_dp          !! correct-direction rate under independence
        real(dp) :: p_y = 0.0_dp            !! fraction of positive actual observations
        real(dp) :: p_z = 0.0_dp            !! fraction of positive predicted observations
        real(dp) :: v_hat = 0.0_dp          !! first component of null variance estimate
        real(dp) :: w_hat = 0.0_dp          !! adjustment for estimated marginal proportions
        real(dp) :: variance = 0.0_dp       !! v_hat - w_hat
        integer :: nobs = 0                !! length of each input array
        integer :: n_correct = 0           !! number of correctly classified directions
        integer :: n_actual_positive = 0   !! actual > 0 count
        integer :: n_predicted_positive = 0!! predicted > 0 count
        integer :: status = 1              !! 0=success, 1=invalid input, 2=nonpositive variance
        character(len=12) :: alternative = 'two-sided' !! two-sided, larger, smaller
        character(len=160) :: message = 'Not evaluated' !! diagnostic text
    end type pesaran_timmermann_results
contains
    function pesaran_timmermann(actual, predicted, alternative) result(fit)
        !! Test whether signs of predictions and realizations are independent.
        !! Zero observations are classified as non-positive (matches statsmodels).
        real(dp), intent(in) :: actual(:)       !! realized values, length n >= 2
        real(dp), intent(in) :: predicted(:)    !! forecast values, length n >= 2
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        type(pesaran_timmermann_results) :: fit
        integer :: n
        character(len=:), allocatable :: alt

        n = size(actual)
        fit%nobs = n
        fit%message = 'actual and predicted must have the same length'
        if (size(predicted) /= n) return
        fit%message = 'actual and predicted must contain at least two observations'
        if (n < 2) return
        fit%message = 'actual and predicted must contain finite observations'
        if (.not. all(ieee_is_finite(actual))) return
        if (.not. all(ieee_is_finite(predicted))) return
        alt = 'two-sided'
        if (present(alternative)) alt = trim(adjustl(alternative))
        fit%message = 'alternative must be two-sided, larger or smaller'
        if (alt /= 'two-sided' .and. alt /= 'larger' .and. alt /= 'smaller') return
        fit%alternative = alt
        fit%n_actual_positive = count(actual > 0.0_dp)
        fit%n_predicted_positive = count(predicted > 0.0_dp)
        fit%n_correct = count((actual > 0.0_dp) .eqv. (predicted > 0.0_dp))
        fit%p_y = real(fit%n_actual_positive, dp) / real(n, dp)
        fit%p_z = real(fit%n_predicted_positive, dp) / real(n, dp)
        fit%p_hat = real(fit%n_correct, dp) / real(n, dp)
        fit%p_ind = fit%p_y * fit%p_z + (1.0_dp - fit%p_y) * (1.0_dp - fit%p_z)
        fit%v_hat = fit%p_ind * (1.0_dp - fit%p_ind) / real(n, dp)
        fit%w_hat = ((2.0_dp * fit%p_y - 1.0_dp)**2 * fit%p_z * (1.0_dp - fit%p_z) + &
            (2.0_dp * fit%p_z - 1.0_dp)**2 * fit%p_y * (1.0_dp - fit%p_y)) / real(n, dp)
        fit%variance = fit%v_hat - fit%w_hat
        fit%message = 'Pesaran-Timmermann test is undefined for nonpositive estimated variance'
        if (.not. ieee_is_finite(fit%variance)) then
            fit%status = 2
            return
        end if
        if (fit%variance <= 0.0_dp) then
            fit%status = 2
            return
        end if
        fit%statistic = (fit%p_hat - fit%p_ind) / sqrt(fit%variance)
        select case (alt)
        case ('two-sided')
            fit%pvalue = erfc(abs(fit%statistic) / sqrt_two)
        case ('larger')
            fit%pvalue = 0.5_dp * erfc(fit%statistic / sqrt_two)
        case ('smaller')
            fit%pvalue = 0.5_dp * erfc(-fit%statistic / sqrt_two)
        end select
        fit%message = 'OK'
        fit%status = 0
    end function pesaran_timmermann

    function pesaran_timmermann_test(actual, predicted, alternative) result(fit)
        !! Descriptive alias for pesaran_timmermann.
        real(dp), intent(in) :: actual(:)        !! observed outcomes
        real(dp), intent(in) :: predicted(:)     !! predictions for the same observations
        character(len=*), intent(in), optional :: alternative !! selected normal tail
        type(pesaran_timmermann_results) :: fit
        fit = pesaran_timmermann(actual, predicted, alternative)
    end function pesaran_timmermann_test
end module statsmodels_pesaran_timmermann
