! SPDX-License-Identifier: MIT
program test_krippendorff_alpha
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite, ieee_positive_inf
    use statsmodels_inter_rater, only : krippendorff_alpha, aggregate_raters, fleiss_kappa, rater_counts_results
    implicit none
    character(len=8), parameter :: levels(4) = [character(len=8) :: 'nominal', 'ordinal', 'interval', 'ratio']
    real(dp), allocatable :: a(:,:)
    real(dp) :: ref(4), got, maxerr, nan, inf, n, expected, delta, var, q, kap
    integer :: u, cases, icase, ns, nr, i, j, checks
    integer :: raw(6,3)
    type(rater_counts_results) :: tab
    checks = 0
    maxerr = 0.0_dp
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    inf = ieee_value(0.0_dp, ieee_positive_inf)
    open(newunit=u, file='test/fixtures/krippendorff_alpha_reference.dat', status='old', action='read')
    read(u,*) cases
    do icase = 1, cases
        read(u,*) ns, nr
        allocate(a(ns,nr))
        read(u,*) a
        read(u,*) ref
        do j = 1, 4
            got = krippendorff_alpha(a, trim(levels(j)))
            call compare(got, ref(j), 'dense reference')
            call compare(krippendorff_alpha(a(ns:1:-1,nr:1:-1),trim(levels(j))), ref(j), 'row/rater order')
        end do
        call compare(krippendorff_alpha(a), ref(1), 'default level')
        deallocate(a)
    end do
    close(u)
    raw(1,:) = [1,1,2]
    raw(2,:) = [2,2,2]
    raw(3,:) = [3,3,1]
    raw(4,:) = [1,2,1]
    raw(5,:) = [3,3,3]
    raw(6,:) = [2,2,3]
    do j = 1, 4
        call compare(krippendorff_alpha(raw,trim(levels(j))), &
                     krippendorff_alpha(real(raw,dp),trim(levels(j))), 'integer overload')
    end do
    tab = aggregate_raters(raw)
    if (tab%status /= 0) error stop 'aggregate_raters failed'
    kap = fleiss_kappa(tab%counts)
    n = real(size(raw),dp)
    call compare(krippendorff_alpha(raw), 1.0_dp-(1.0_dp-kap)*(n-1.0_dp)/n, 'Fleiss relation')
    call compare(krippendorff_alpha(raw), krippendorff_alpha(raw*100-7), 'nominal relabel')
    call compare(krippendorff_alpha(raw,'ordinal'), krippendorff_alpha(raw**3,'ordinal'), 'ordinal relabel')
    call compare(krippendorff_alpha(raw,'interval'), &
        krippendorff_alpha(real(raw,dp)*1.0e150_dp+1.0e151_dp,'interval'), 'interval affine')
    call compare(krippendorff_alpha(raw,'ratio'), krippendorff_alpha(real(raw,dp)*1.0e-300_dp,'ratio'), 'ratio scale')
    call compare(krippendorff_alpha(raw,'INTERVAL'), krippendorff_alpha(raw,'interval'), 'case-insensitive level')
    call compare(krippendorff_alpha(raw,'unknown'), nan, 'invalid level')
    allocate(a(0,2))
    call compare(krippendorff_alpha(a), nan, 'empty subjects')
    deallocate(a)
    allocate(a(3,0))
    call compare(krippendorff_alpha(a), nan, 'empty raters')
    deallocate(a)
    call compare(krippendorff_alpha(reshape([1.0_dp,2.0_dp,nan],[3,1])), nan, 'single rater')
    call compare(krippendorff_alpha(reshape([1.0_dp,2.0_dp,inf,nan],[2,2])), nan, 'infinity')
    ! Two distinct measurements per subject; 200,000 distinct ratings.
    ns = 100000
    n = real(2*ns,dp)
    delta = 0.25_dp
    allocate(a(ns,2))
    do i = 1, ns
        a(i,1) = real(i,dp)
        a(i,2) = real(i,dp) + delta
    end do
    call compare(krippendorff_alpha(a), 0.0_dp, 'large unique nominal')
    var = (real(ns,dp)**2-1.0_dp)/12.0_dp + delta**2/4.0_dp
    expected = 1.0_dp-(n-1.0_dp)*real(ns,dp)*delta**2/(n*n*var)
    call compare(krippendorff_alpha(a,'interval'), expected, 'large continuous interval')
    var = (n*n-1.0_dp)/12.0_dp
    expected = 1.0_dp-(n-1.0_dp)*real(ns,dp)/(n*n*var)
    call compare(krippendorff_alpha(a,'ordinal'), expected, 'large unique ordinal')
    ! Binary 0/positive ratio distances are exactly nominal distances.
    do i = 1, ns
        a(i,1) = real(mod(i,2),dp)*1.0e308_dp
        a(i,2) = real(mod(i/3,2),dp)*1.0e308_dp
    end do
    q = krippendorff_alpha(a)
    call compare(krippendorff_alpha(a,'ratio'), q, 'large binary ratio')
    deallocate(a)
    ! One subject, many raters: observed and expected disagreements identical.
    allocate(a(1,100000))
    do i = 1, size(a)
        a(1,i) = real(i,dp)
    end do
    do j = 1, 3
        call compare(krippendorff_alpha(a,trim(levels(j))), 0.0_dp, 'many raters')
    end do
    print '(a,i0,a,i0,a,es12.4)', 'Krippendorff alpha: ', cases, ' datasets, ', checks, ' checks, max scaled error ', maxerr
contains
    subroutine compare(actual, target, label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: target
        character(len=*), intent(in) :: label
        real(dp) :: err
        checks = checks + 1
        if (ieee_is_nan(target)) then
            if (ieee_is_nan(actual)) return
        else if (ieee_is_finite(actual)) then
            err = abs(actual-target)/max(1.0_dp,abs(target))
            maxerr = max(err,maxerr)
            if (err <= 2.0e-12_dp) return
        end if
        print *, 'FAIL ',trim(label), ' case ',icase,' level ',j, actual,target
        error stop 'Krippendorff alpha mismatch'
    end subroutine compare
end program test_krippendorff_alpha
