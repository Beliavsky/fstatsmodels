! SPDX-License-Identifier: MIT
! Balanced repeated-measures analysis of variance for within-subject factors.
! Independent orthogonal-contrast implementation of statsmodels.stats.anova.AnovaRM.
! Only within-subject factors are supported. No sphericity corrections.
module statsmodels_anovarm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_power, only : f_distribution_sf
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: max_factors = 6
    integer, parameter :: max_cells = 4096
    integer, parameter :: max_projection_elements = 4000000

    public :: anova_rm, anova_rm_results

    type :: anova_rm_results
        !! One result per nonempty subset of the within-subject factors.
        !! Bit (j-1) of effect_mask indicates inclusion of factor j.
        integer :: status = 1                      !! 0=success; 1=invalid data; 2=zero error variance
        character(len=180) :: message = 'Not evaluated'
        integer :: nobs = 0                        !! raw observations, before optional aggregation
        integer :: n_subjects = 0                  !! independent subjects
        integer :: n_cells = 0                     !! complete factorial cells per subject
        integer :: n_factors = 0                   !! number of within-subject factors
        integer, allocatable :: levels(:)          !! distinct levels of each factor
        integer, allocatable :: effect_mask(:)     !! bit-set identifiers, in ascending order
        real(dp), allocatable :: df_num(:)         !! numerator degrees of freedom
        real(dp), allocatable :: df_den(:)         !! denominator degrees of freedom
        real(dp), allocatable :: f_value(:)        !! within-subject F statistic
        real(dp), allocatable :: p_value(:)        !! upper-tail F probability
        real(dp), allocatable :: ss_effect(:)      !! effect sum of squares
        real(dp), allocatable :: ss_error(:)       !! subject-by-effect error sum of squares
    end type anova_rm_results

    interface anova_rm
        module procedure anova_rm_matrix
        module procedure anova_rm_vector
    end interface anova_rm

contains

    function anova_rm_vector(y, subject, within, aggregate) result(out)
        !! Repeated-measures ANOVA with a single integer-coded factor.
        real(dp), intent(in) :: y(:)                 !! response values, nobs
        integer, intent(in) :: subject(:)            !! subject identifiers, nobs
        integer, intent(in) :: within(:)             !! within-subject level identifiers, nobs
        character(len=*), intent(in), optional :: aggregate !! 'none' (default) or 'mean'
        type(anova_rm_results) :: out
        integer, allocatable :: factors(:,:)

        if (size(within) /= size(y)) then
            out%message = 'within and y must have equal lengths'
            return
        end if
        allocate(factors(size(within),1))
        factors(:,1) = within
        out = anova_rm_matrix(y,subject,factors,aggregate)
    end function anova_rm_vector

    function anova_rm_matrix(y, subject, within, aggregate) result(out)
        !! Uncorrected repeated-measures ANOVA, analogous to AnovaRM.fit().
        !! One row per observation, and one integer-coded column per factor.
        !! Sum-of-squares decomposition uses tensor-product orthogonal contrasts;
        !! it is algebraically equivalent to balanced sum-coded OLS ANOVA.
        real(dp), intent(in) :: y(:)                  !! observations, nobs
        integer, intent(in) :: subject(:)             !! subject identifiers, nobs
        integer, intent(in) :: within(:,:)            !! within-subject labels, (nobs,nfactors)
        character(len=*), intent(in), optional :: aggregate !! 'none' or 'mean'
        type(anova_rm_results) :: out
        integer, allocatable :: subject_labels(:), level_labels(:,:), nlevels(:)
        integer, allocatable :: subject_index(:), counts(:,:)
        integer, allocatable :: strides(:), level_code(:,:), keys(:)
        real(dp), allocatable :: cell_mean(:,:), sums(:,:), components(:,:,:)
        real(dp), allocatable :: group_sums(:,:)
        integer :: n, nf, ns, nc, nmasks, i, j, f, s, cell, code, mask, key
        integer :: copies, df_effect, effect, previous, nterms
        real(dp) :: sse, ssr, sum_mean, mean_c
        character(len=16) :: mode

        n = size(y)
        nf = size(within,2)
        out%nobs = n
        out%n_factors = nf
        out%message = 'Expected at least two subjects and one within-subject factor'
        if (n < 4 .or. nf < 1 .or. nf > max_factors) return
        out%message = 'Observations, subject identifiers and within-factor rows must match'
        if (size(subject) /= n .or. size(within,1) /= n) return
        out%message = 'Nonfinite response value'
        if (.not. all(ieee_is_finite(y))) return
        mode = 'none'
        if (present(aggregate)) mode = trim(adjustl(aggregate))
        out%message = 'aggregate must be none or mean'
        if (mode /= 'none' .and. mode /= 'mean') return

        allocate(subject_labels(n),level_labels(n,nf),nlevels(nf))
        allocate(subject_index(n),strides(nf))
        nlevels = 0
        ns = 0
        ! Encounter order need not be sorted: ANOVA is invariant under labels.
        do i = 1,n
            s = locate_label(subject(i),subject_labels(:ns))
            if (s == 0) then
                ns = ns + 1
                subject_labels(ns) = subject(i)
                s = ns
            end if
            subject_index(i) = s
            do f = 1,nf
                j = locate_label(within(i,f),level_labels(:nlevels(f),f))
                if (j == 0) then
                    nlevels(f) = nlevels(f) + 1
                    level_labels(nlevels(f),f) = within(i,f)
                end if
            end do
        end do
        out%n_subjects = ns
        out%message = 'At least two subjects and two levels per factor are required'
        if (ns < 2 .or. any(nlevels < 2)) return
        nc = 1
        do f = 1,nf
            if (nc > max_cells/nlevels(f)) then
                out%message = 'Too many factorial cells (limit 4096)'
                return
            end if
            strides(f) = nc
            nc = nc*nlevels(f)
        end do
        out%n_cells = nc
        nmasks = 2**nf
        out%message = 'Design requires too many projection entries'
        if (ns > max_projection_elements/(nc*nmasks)) return
        out%message = 'Incomplete subject-by-cell factorial design'
        if (n < ns*nc) return
        allocate(out%levels(nf))
        out%levels = nlevels
        allocate(counts(ns,nc),sums(ns,nc),cell_mean(ns,nc))
        counts = 0
        sums = 0.0_dp
        do i = 1,n
            cell = 1
            do f = 1,nf
                code = locate_label(within(i,f),level_labels(:nlevels(f),f))
                cell = cell + (code-1)*strides(f)
            end do
            s = subject_index(i)
            counts(s,cell) = counts(s,cell)+1
            sums(s,cell) = sums(s,cell)+y(i)
        end do
        out%message = 'Missing subject-by-cell observation'
        if (any(counts == 0)) return
        out%message = "Repeated observations require aggregate='mean'"
        if (mode == 'none' .and. any(counts /= 1)) return
        cell_mean = sums/real(counts,dp)

        allocate(level_code(nf,nc),keys(nc),group_sums(ns,nc))
        allocate(components(ns,nc,0:nmasks-1))
        do cell = 1,nc
            do f = 1,nf
                level_code(f,cell) = mod((cell-1)/strides(f),nlevels(f))+1
            end do
        end do
        ! E_mask is the conditional mean given the factor subset mask.
        ! A fast Moebius transform then gives the orthogonal ANOVA components.
        do mask = 0,nmasks-1
            copies = 1
            do f = 1,nf
                if (.not. btest(mask,f-1)) copies = copies*nlevels(f)
            end do
            group_sums = 0.0_dp
            do cell = 1,nc
                key = 1
                do f = 1,nf
                    if (btest(mask,f-1)) key = key+(level_code(f,cell)-1)*strides(f)
                end do
                keys(cell) = key
                group_sums(:,key) = group_sums(:,key)+cell_mean(:,cell)
            end do
            do cell = 1,nc
                components(:,cell,mask) = group_sums(:,keys(cell))/real(copies,dp)
            end do
        end do
        do f = 1,nf
            do mask = 1,nmasks-1
                if (.not. btest(mask,f-1)) cycle
                previous = ibclr(mask,f-1)
                components(:,:,mask) = components(:,:,mask)-components(:,:,previous)
            end do
        end do

        nterms = nmasks-1
        allocate(out%effect_mask(nterms),out%df_num(nterms),out%df_den(nterms))
        allocate(out%f_value(nterms),out%p_value(nterms))
        allocate(out%ss_effect(nterms),out%ss_error(nterms))
        out%f_value = 0.0_dp
        out%p_value = 1.0_dp
        out%ss_effect = 0.0_dp
        out%ss_error = 0.0_dp
        do mask = 1,nmasks-1
            effect = mask
            df_effect = 1
            do f = 1,nf
                if (btest(mask,f-1)) df_effect = df_effect*(nlevels(f)-1)
            end do
            out%effect_mask(effect) = mask
            out%df_num(effect) = real(df_effect,dp)
            out%df_den(effect) = real((ns-1)*df_effect,dp)
            ! Orthogonal projections make the subject-by-factor residual
            ! a direct norm, avoiding large reduced-OLS subtractions.
            ssr = 0.0_dp
            sse = 0.0_dp
            do cell = 1,nc
                sum_mean = sum(components(:,cell,mask))
                mean_c = sum_mean/real(ns,dp)
                ssr = ssr + real(ns,dp)*mean_c*mean_c
                do s = 1,ns
                    sse = sse + (components(s,cell,mask)-mean_c)**2
                end do
            end do
            out%ss_effect(effect) = ssr
            out%ss_error(effect) = sse
            if (sse <= tiny(1.0_dp)) then
                out%status = 2
                out%message = 'Zero subject-by-effect error variance'
                return
            end if
            out%f_value(effect) = (ssr/out%df_num(effect))/(sse/out%df_den(effect))
            out%p_value(effect) = f_distribution_sf(out%f_value(effect), &
                out%df_num(effect),out%df_den(effect))
        end do
        out%status = 0
        out%message = 'OK'
    end function anova_rm_matrix

    pure integer function locate_label(value, labels) result(index)
        integer, intent(in) :: value             !! integer identifier
        integer, intent(in) :: labels(:)         !! known identifiers
        integer :: j
        index = 0
        do j = 1,size(labels)
            if (value /= labels(j)) cycle
            index = j
            return
        end do
    end function locate_label

end module statsmodels_anovarm
