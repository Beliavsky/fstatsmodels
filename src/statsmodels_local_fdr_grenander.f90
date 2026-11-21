! SPDX-License-Identifier: MIT
! Grenander shape-constrained empirical Bayes local and tail FDR for p-values.
! Independent Fortran implementation of statsmodels 0.15 local_fdr_correction.
module statsmodels_local_fdr_grenander
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: local_fdr_correction, local_fdr_correction_results

    type :: local_fdr_correction_results
        !! Values correspond to the input order of the p-values.
        real(dp), allocatable :: fdr(:)               !! Tail false discovery probability
        real(dp), allocatable :: lfdr(:)              !! Local false discovery probability
        real(dp), allocatable :: fitted_density(:)    !! Grenander fitted density at each p-value
        real(dp), allocatable :: fitted_cdf(:)        !! Least-concave-majorant CDF
        integer :: n_blocks = 0                      !! Number of PAVA blocks
        integer :: status = 1                        !! 0 success, 1 invalid input
        character(len=160) :: message = 'Not evaluated'
    end type local_fdr_correction_results

contains

    function local_fdr_correction(pvals, null_proportion, is_sorted) result(res)
        !! Grenander monotone p-value density and Bayes local/tail FDR.
        !! O(n log n) sort, then O(n) weighted pool-adjacent-violators.
        real(dp), intent(in) :: pvals(:)                   !! P-values in [0,1]
        real(dp), intent(in), optional :: null_proportion  !! Null fraction in [0,1], default 1
        logical, intent(in), optional :: is_sorted         !! True if pvals already ascending
        type(local_fdr_correction_results) :: res
        integer, allocatable :: order(:), counts(:), block_first(:), block_last(:)
        real(dp), allocatable :: vals(:), distinct(:), slopes(:), fitted(:), cdf(:), &
            width(:), block_mass(:), block_width(:), block_slope(:)
        integer :: n, m, i, j, k, nb, left, right, ix
        logical :: sorted
        real(dp) :: pi0, step_width, mass, acc_cdf, slope, cdf_at_zero

        n = size(pvals)
        pi0 = 1.0_dp
        sorted = .false.
        if (present(null_proportion)) pi0 = null_proportion
        if (present(is_sorted)) sorted = is_sorted
        if (.not. ieee_is_finite(pi0)) then
            res%message = 'null_proportion must be finite'
            return
        end if
        if (pi0 < 0.0_dp .or. pi0 > 1.0_dp) then
            res%message = 'null_proportion must lie in [0,1]'
            return
        end if
        if (.not. all(ieee_is_finite(pvals))) then
            res%message = 'p-values must be finite'
            return
        end if
        if (any(pvals < 0.0_dp) .or. any(pvals > 1.0_dp)) then
            res%message = 'p-values must lie in [0,1]'
            return
        end if
        if (sorted) then
            do i=2,n
                if (pvals(i) < pvals(i-1)) then
                    res%message = 'is_sorted requires nondecreasing p-values'
                    return
                end if
            end do
        end if
        allocate(res%fdr(n),res%lfdr(n),res%fitted_density(n),res%fitted_cdf(n))
        if (n == 0) then
            res%status = 0
            res%message = 'OK (empty input)'
            return
        end if
        allocate(order(n), vals(n),distinct(n),counts(n),slopes(n),fitted(n),cdf(n),width(n))
        do i=1,n
            order(i) = i
        end do
        if (.not. sorted) call sort_indices(pvals,order)
        vals = pvals(order)

        ! Collapse ties to one support point of the empirical distribution.
        m = 0
        do i=1,n
            if (m == 0) then
                m = 1
                distinct(1) = vals(i)
                counts(1) = 1
            else if (vals(i) == distinct(m)) then
                counts(m) = counts(m)+1
            else
                m = m+1
                distinct(m) = vals(i)
                counts(m) = 1
            end if
        end do
        allocate(block_first(m),block_last(m),block_mass(m),block_width(m),block_slope(m))
        nb=0
        do i=1,m
            step_width=distinct(i)
            if (i>1) step_width=distinct(i)-distinct(i-1)
            mass=real(counts(i),dp)/real(n,dp)
            nb=nb+1
            block_first(nb)=i
            block_last(nb)=i
            block_mass(nb)=mass
            block_width(nb)=step_width
            if (step_width>0.0_dp) then
                block_slope(nb)=mass/step_width
            else
                ! Atomic mass at zero: local FDR is zero, and the CDF jumps.
                block_slope(nb)=huge(1.0_dp)
            end if
            do while(nb>1)
                if (block_slope(nb-1)>=block_slope(nb)) exit
                block_last(nb-1)=block_last(nb)
                block_mass(nb-1)=block_mass(nb-1)+block_mass(nb)
                block_width(nb-1)=block_width(nb-1)+block_width(nb)
                if (block_width(nb-1)>0.0_dp) then
                    block_slope(nb-1)=block_mass(nb-1)/block_width(nb-1)
                else
                    block_slope(nb-1)=huge(1.0_dp)
                end if
                nb=nb-1
            end do
        end do
        res%n_blocks=nb
        do k=1,nb
            slopes(block_first(k):block_last(k))=block_slope(k)
        end do

        ! The least concave majorant is linear between PAVA block endpoints.
        ! Evaluating its CDF at each distinct input value avoids interpolation
        ! errors and preserves all ties exactly.
        acc_cdf=0.0_dp
        do k=1,nb
            left=block_first(k)
            right=block_last(k)
            if (distinct(left)==0.0_dp) then
                ! This block contains only the exact p=0 support point.
                acc_cdf=acc_cdf+block_mass(k)
                cdf(left)=acc_cdf
            else
                cdf_at_zero=0.0_dp
                if (left>1) cdf_at_zero=distinct(left-1)
                do j=left,right
                    cdf(j)=acc_cdf+block_slope(k)*(distinct(j)-cdf_at_zero)
                end do
                acc_cdf=acc_cdf+block_mass(k)
            end if
        end do
        ! For a zero p-value with other positive p-values, slopes at zero are
        ! infinite; local and tail FDR are therefore zero by continuity.
        ix=0
        do j=1,m
            slope=slopes(j)
            do i=1,counts(j)
                ix=ix+1
                k=order(ix)
                res%fitted_density(k)=slope
                res%fitted_cdf(k)=cdf(j)
                if (distinct(j)==0.0_dp) then
                    res%lfdr(k)=0.0_dp
                    res%fdr(k)=0.0_dp
                else
                    res%lfdr(k)=min(1.0_dp,pi0/slope)
                    res%fdr(k)=min(1.0_dp,pi0*distinct(j)/cdf(j))
                end if
            end do
        end do
        res%status=0
        res%message='OK'
    end function local_fdr_correction

    subroutine sort_indices(values,index)
        !! Bottom-up stable mergesort, avoiding compiler-specific sort intrinsics.
        real(dp), intent(in) :: values(:)       !! Unsorted values
        integer, intent(inout) :: index(:)      !! Permutation initialized as [1,...,n]
        integer, allocatable :: temp(:)
        integer :: n, span, l, mid, r, i, j, k
        n=size(index)
        allocate(temp(n))
        span=1
        do while(span<n)
            l=1
            do while(l<=n)
                mid=min(n,l+span-1)
                r=min(n,l+2*span-1)
                i=l
                j=mid+1
                do k=l,r
                    if (i>mid) then
                        temp(k)=index(j)
                        j=j+1
                    else if (j>r) then
                        temp(k)=index(i)
                        i=i+1
                    else if (values(index(i))<=values(index(j))) then
                        temp(k)=index(i)
                        i=i+1
                    else
                        temp(k)=index(j)
                        j=j+1
                    end if
                end do
                l=r+1
            end do
            index=temp
            if (span>n/2) exit
            span=2*span
        end do
    end subroutine sort_indices
end module statsmodels_local_fdr_grenander
