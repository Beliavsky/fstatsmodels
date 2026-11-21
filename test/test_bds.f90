! SPDX-License-Identifier: MIT
program test_bds
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_bds, only : bds_results, bds, bds_test, bds_values
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, ncase, ic, n, md, m, failures, comparisons, passed, status
    real(dp), allocatable :: x(:), z(:), p(:)
    real(dp) :: epsilon, distance, k, zref, pref, cmref, tailref, varref, maxerr, tol
    real(dp) :: bad(5)
    type(bds_results) :: fit, alias
    failures = 0
    passed = 0
    comparisons = 0
    maxerr = 0.0_dp
    tol = 2.0e-9_dp

    open(newunit=unit, file='test/fixtures/bds_statsmodels_reference.dat', &
        status='old', action='read')
    read(unit, *) ncase
    do ic = 1, ncase
        read(unit, *) n, md, epsilon, distance, k
        allocate(x(n))
        read(unit, *) x
        if (epsilon > 0.0_dp) then
            fit = bds(x, max_dim=md, epsilon=epsilon, distance=distance)
        else
            fit = bds(x, max_dim=md, distance=distance)
        end if
        call check_status(fit%status == 0, 'BDS status for reference case', failures)
        if (fit%status /= 0) print *, 'case ', ic, ': ', trim(fit%message)
        if (fit%status == 0) then
            call check_numeric('K', ic, fit%k, k)
            call check_numeric('epsilon', ic, fit%epsilon, merge(epsilon, &
                distance * sqrt(sum((x - sum(x) / n)**2) / real(n - 1, dp)), epsilon > 0.0_dp))
        end if
        do m = 2, md
            read(unit, *) zref, pref, cmref, tailref, varref
            if (fit%status == 0) then
                call check_numeric('BDS z', ic, fit%statistic(m - 1), zref)
                call check_numeric('BDS pvalue', ic, fit%pvalue(m - 1), pref)
                call check_numeric('BDS C_m', ic, fit%correlation_sum(m), cmref)
                call check_numeric('BDS C_1 tail', ic, fit%truncated_correlation(m - 1), tailref)
                call check_numeric('BDS asymptotic variance', ic, fit%variance(m - 1), varref)
                call check_numeric('BDS effect', ic, fit%effect(m - 1), cmref - tailref**m)
            end if
        end do
        if (fit%status == 0) passed = passed + 1
        if (ic <= 5) then
            if (epsilon > 0.0_dp) then
                alias = bds_test(x, max_dim=md, epsilon=epsilon, distance=distance)
                call bds_values(x, z, p, max_dim=md, epsilon=epsilon, distance=distance, status=status)
            else
                alias = bds_test(x, max_dim=md, distance=distance)
                call bds_values(x, z, p, max_dim=md, distance=distance, status=status)
            end if
            call check_status(alias%status == 0 .and. status == 0, 'Alias and value interface status', failures)
            if (alias%status == 0 .and. status == 0) then
                call check_status(all(alias%statistic == fit%statistic), 'Alias statistics agree', failures)
                call check_status(all(z == fit%statistic) .and. all(p == fit%pvalue), &
                    'BDS subroutine outputs agree', failures)
            end if
        end if
        deallocate(x)
    end do
    close(unit)

    ! Invalid dimensional parameters and threshold inputs have explicit status.
    bad = [0.1_dp, -0.5_dp, 0.7_dp, 1.0_dp, -0.3_dp]
    fit = bds(bad, max_dim=1)
    call check_status(fit%status /= 0, 'max_dim below 2', failures)
    fit = bds(bad, max_dim=5)
    call check_status(fit%status /= 0, 'max_dim equals n', failures)
    fit = bds(bad(:2))
    call check_status(fit%status /= 0, 'fewer than 3 observations', failures)
    fit = bds(bad, epsilon=0.0_dp)
    call check_status(fit%status /= 0, 'zero epsilon rejected', failures)
    fit = bds(bad, epsilon=-1.0_dp)
    call check_status(fit%status /= 0, 'negative epsilon rejected', failures)
    fit = bds(bad, distance=0.0_dp)
    call check_status(fit%status /= 0, 'zero distance rejected', failures)
    fit = bds(bad, epsilon=1.0_dp, distance=-1.0_dp)
    call check_status(fit%status /= 0, 'negative distance rejected even with epsilon', failures)
    fit = bds([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
    call check_status(fit%status /= 0, 'constant series default threshold rejected', failures)
    fit = bds([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], epsilon=0.25_dp)
    call check_status(fit%status /= 0, 'zero BDS variance rejected', failures)
    bad(1) = ieee_value(0.0_dp, ieee_quiet_nan)
    fit = bds(bad)
    call check_status(fit%status /= 0, 'nonfinite observation rejected', failures)
    bad(1) = 0.1_dp
    fit = bds(bad, epsilon=1.0e6_dp)
    call check_status(fit%status /= 0, 'degenerate all-close test rejected', failures)
    call bds_values(bad, z, p, max_dim=5, status=status)
    call check_status(status /= 0 .and. size(z) == 0 .and. size(p) == 0, &
        'invalid input produces empty value arrays', failures)

    ! For n=2500, the O(n) memory implementation avoids dense 2500x2500
    ! indicator allocation and returns finite values for a nontrivial signal.
    allocate(x(2500))
    do n = 1, size(x)
        x(n) = sin(real(n, dp)*1.24878_dp) + 0.21_dp*cos(real(n*n, dp)*0.1714_dp)
    end do
    fit = bds(x, max_dim=5)
    call check_status(fit%status == 0, 'large dataset O(n) memory BDS', failures)
    if (fit%status == 0) then
        call check_status(all(ieee_is_finite(fit%statistic)), 'large dataset finite statistics', failures)
        call check_status(all(fit%pvalue >= 0.0_dp .and. fit%pvalue <= 1.0_dp), &
            'large dataset p-values in [0,1]', failures)
    end if
    deallocate(x)

    print '(a,i0,a,i0,a,i0,a,es14.5)', 'BDS cases passed ', passed, &
        '; reference comparisons ', comparisons, '; failures ', failures, &
        '; maximum scaled error ', maxerr
    if (failures /= 0 .or. passed /= ncase) error stop 1
contains
    subroutine check_status(ok, label, nfail)
        logical, intent(in) :: ok                       !! assertion condition
        character(len=*), intent(in) :: label           !! diagnostic name
        integer, intent(inout) :: nfail                 !! accumulated failures
        if (.not. ok) then
            print '(a,a)', 'FAIL: ', label
            nfail = nfail + 1
        end if
    end subroutine check_status

    subroutine check_numeric(label, icase, actual, reference)
        character(len=*), intent(in) :: label           !! reference field name
        integer, intent(in) :: icase                    !! fixture case index
        real(dp), intent(in) :: actual                  !! Fortran-calculated value
        real(dp), intent(in) :: reference               !! Python-calculated value
        real(dp) :: err
        if (.not. ieee_is_finite(actual)) then
            print '(a,a,a,i0)', 'FAIL: nonfinite ', label, ', case ', icase
            failures = failures + 1
            return
        end if
        err = abs(actual - reference) / (1.0_dp + abs(reference))
        maxerr = max(maxerr, err)
        comparisons = comparisons + 1
        if (err > tol) then
            print '(a,a,a,i0,a,2es22.12,a,es13.5)', 'FAIL: ', label, ', case ', &
                icase, ' got/ref ', actual, reference, ' err ', err
            failures = failures + 1
        end if
    end subroutine check_numeric
end program test_bds
