! SPDX-License-Identifier: MIT
program test_jonckheere_terpstra
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_jonckheere_terpstra, only : jonckheere_terpstra, &
        jonckheere_terpstra_samples, jonckheere_terpstra_results, ordered_sample
    implicit none
    integer, parameter :: dp = real64
    integer :: ncase, caseno, k, n, u, ios, i, p, cnt, total_checks
    integer, allocatable :: group_counts(:), group_ids(:)
    real(dp), allocatable :: vals(:)
    real(dp) :: target(7), max_scaled_error
    type(jonckheere_terpstra_results) :: fit, grouped_fit, shuffled_fit, reverse_fit
    type(ordered_sample), allocatable :: samples(:)
    character(len=40) :: alt
    character(len=256) :: filename

    filename = 'test/fixtures/jonckheere_terpstra_reference.dat'
    if (command_argument_count() >= 1) call get_command_argument(1, filename)
    open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Cannot open Jonckheere-Terpstra fixture'
    read(u, *, iostat=ios) ncase
    if (ios /= 0 .or. ncase < 1) error stop 'Bad fixture header'
    total_checks = 0
    max_scaled_error = 0.0_dp
    do caseno = 1, ncase
        read(u, *, iostat=ios) k, n, alt
        if (ios /= 0 .or. k < 2 .or. n < k) error stop 'Bad fixture dimensions'
        allocate(group_counts(k), group_ids(n), vals(n), samples(k))
        read(u, *, iostat=ios) group_counts
        if (ios /= 0 .or. sum(group_counts) /= n) error stop 'Bad fixture counts'
        read(u, *, iostat=ios) vals
        if (ios /= 0) error stop 'Bad fixture values'
        read(u, *, iostat=ios) target
        if (ios /= 0) error stop 'Bad fixture expected values'
        p = 1
        do i = 1, k
            cnt = group_counts(i)
            samples(i)%values = vals(p:p+cnt-1)
            group_ids(p:p+cnt-1) = i
            p = p + cnt
        end do
        fit = jonckheere_terpstra(vals, group_ids, trim(alt))
        if (fit%status /= 0) then
            print *, 'Case', caseno, trim(fit%message)
            error stop 'Jonckheere-Terpstra returned error'
        end if
        call compare(fit,target,caseno,total_checks)
        grouped_fit = jonckheere_terpstra_samples(samples, trim(alt))
        if (grouped_fit%status /= 0) error stop 'Ordered sample input failed'
        call compare(grouped_fit,target,caseno,total_checks)
        ! Reverse input row order and use nonconsecutive negative/positive labels.
        shuffled_fit = jonckheere_terpstra(vals(n:1:-1), &
            11*group_ids(n:1:-1)-25, trim(alt))
        if (shuffled_fit%status /= 0) error stop 'Reordered rows failed'
        call compare(shuffled_fit,target,caseno,total_checks)
        if (any(shuffled_fit%counts /= group_counts)) error stop 'Group counts mismatch'
        ! Reversing the group order must swap J with pairs_between - J.
        reverse_fit = jonckheere_terpstra(vals, k + 1 - group_ids, trim(alt))
        if (reverse_fit%status /= 0) error stop 'Reverse groups failed'
        call assert_close(reverse_fit%statistic, 2.0_dp*fit%mean_null-fit%statistic,caseno,total_checks)
        call assert_close(reverse_fit%zstat, -fit%zstat,caseno,total_checks)
        call assert_close(reverse_fit%tau, -fit%tau,caseno,total_checks)
        deallocate(group_counts, group_ids, vals, samples)
    end do
    close(u)

    fit = jonckheere_terpstra([1.0_dp,1.0_dp,1.0_dp], [1,1,2])
    if (fit%status /= 2) error stop 'All tied inputs must return undefined variance'
    fit = jonckheere_terpstra([1.0_dp,2.0_dp], [1,1])
    if (fit%status /= 1) error stop 'Single group must be invalid'
    fit = jonckheere_terpstra([1.0_dp,2.0_dp], [1])
    if (fit%status /= 1) error stop 'Length mismatch must be invalid'
    fit = jonckheere_terpstra([1.0_dp,2.0_dp], [1,2], 'wrong')
    if (fit%status /= 1) error stop 'Invalid alternative must be rejected'
    fit = jonckheere_terpstra([ieee_value(0.0_dp,ieee_quiet_nan),2.0_dp], [1,2])
    if (fit%status /= 1) error stop 'NaN must be rejected'
    allocate(samples(2))
    samples(1)%values = [1.0_dp]
    fit = jonckheere_terpstra_samples(samples)
    if (fit%status /= 1) error stop 'Unallocated sample must be rejected'
    allocate(samples(2)%values(0))
    fit = jonckheere_terpstra_samples(samples)
    if (fit%status /= 1) error stop 'Empty sample must be rejected'
    deallocate(samples)
    ! Larger input smoke-test exercises O(n log n) sorting without a pairwise loop.
    allocate(vals(5000), group_ids(5000))
    do i = 1, 5000
        vals(i) = real(mod(i*37, 103),dp)/103.0_dp + 0.08_dp*real(mod(i,4),dp)
        group_ids(i) = 1 + mod(i,4)
    end do
    fit = jonckheere_terpstra(vals,group_ids)
    if (fit%status /= 0) error stop 'Large sample smoke-test failed'
    print '(a,i0,a,i0,a,es12.4)', 'Passed ', ncase, ' Jonckheere-Terpstra fixtures (', &
        total_checks, ' numerical checks), maximum scaled error = ', max_scaled_error
contains
    subroutine compare(f,expected,case_id,counter)
        type(jonckheere_terpstra_results), intent(in) :: f !! Computed results
        real(dp), intent(in) :: expected(7)               !! J,z,p,mean,var,sign,tau
        integer, intent(in) :: case_id                     !! Current fixture number
        integer, intent(inout) :: counter                 !! Assertion count
        call assert_close(f%statistic,expected(1),case_id,counter)
        call assert_close(f%zstat,expected(2),case_id,counter)
        call assert_close(f%pvalue,expected(3),case_id,counter)
        call assert_close(f%mean_null,expected(4),case_id,counter)
        call assert_close(f%var_null,expected(5),case_id,counter)
        call assert_close(f%concordant_minus_discordant,expected(6),case_id,counter)
        call assert_close(f%tau,expected(7),case_id,counter)
    end subroutine compare
    subroutine assert_close(value,expected,case_id,counter)
        real(dp), intent(in) :: value               !! Computed result
        real(dp), intent(in) :: expected            !! Reference result
        integer, intent(in) :: case_id             !! Fixture number
        integer, intent(inout) :: counter         !! Assertion counter
        real(dp) :: scaled
        counter = counter + 1
        scaled = abs(value-expected)/max(1.0_dp,abs(expected))
        if (ieee_is_finite(scaled)) max_scaled_error = max(max_scaled_error,scaled)
        if (.not.(scaled < 2.0e-12_dp)) then
            print *, 'Failed case', case_id, 'computed=',value,'reference=',expected,'scaled=',scaled
            error stop 'Jonckheere-Terpstra numerical mismatch'
        end if
    end subroutine assert_close
end program test_jonckheere_terpstra
