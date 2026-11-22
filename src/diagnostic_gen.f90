! SPDX-License-Identifier: MIT
! Ordinal probability diagnostics and binned calibration tests, compatible with
! statsmodels.stats.diagnostic_gen (statsmodels 0.14.6; upstream BSD-3-Clause).
module statsmodels_diagnostic_gen
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: probability_tolerance = 1.0e-10_dp
    public :: binned_chisquare_results, ordinal_choice_results, ordinal_choice_matrix_results
    public :: ordinal_comparison_results, ordinal_comparison_matrix_results
    public :: test_chisquare_binning, prob_larger_ordinal_choice, prob_larger_2ordinal
    public :: cov_multinomial, var_multinomial

    type :: binned_chisquare_results
        !! Results for Hosmer-Lemeshow/Fagerland-Hosmer calibration tests.
        real(dp) :: statistic = 0.0_dp               !! Pearson chi-square statistic
        real(dp) :: pvalue = 1.0_dp                   !! Chi-square survival function
        real(dp) :: nc = 0.0_dp                       !! Zero-truncated chi-square noncentrality estimate
        real(dp) :: nc_umvue = 0.0_dp                 !! Untruncated statistic - df
        real(dp) :: nc_lzd = 0.0_dp                   !! Alternative Li-Zhang-Dai estimate
        real(dp) :: nc_krs = 0.0_dp                   !! Alternative Kubokawa-Robert-Saleh estimate
        real(dp), allocatable :: freqs(:,:)            !! Observed binned counts (bins, choices)
        real(dp), allocatable :: probs(:,:)            !! Expected binned counts (bins, choices)
        real(dp), allocatable :: resid_pearson(:,:)    !! Standardized binned residuals
        real(dp), allocatable :: chi2_stat_groups(:)   !! Chi-square contribution of each bin
        integer, allocatable :: row_order(:)           !! Sorted original row IDs, 1-based
        integer, allocatable :: group_start(:)         !! First position of each bin in row_order
        integer, allocatable :: group_end(:)           !! Last position of each bin in row_order
        integer :: df = 0                            !! Degrees of freedom
        integer :: status = 1                        !! Zero indicates success
        character(len=180) :: message = 'Not calculated'
    end type binned_chisquare_results

    type :: ordinal_choice_results
        real(dp), allocatable :: cdf_mid(:)            !! P(X<j)+P(X=j)/2 for each choice
        real(dp), allocatable :: residual(:)           !! 2*cdf_mid-1
        integer :: status = 1
        character(len=160) :: message = 'Not calculated'
    end type ordinal_choice_results

    type :: ordinal_choice_matrix_results
        real(dp), allocatable :: cdf_mid(:,:)          !! Mid-rank CDF by row and choice
        real(dp), allocatable :: residual(:,:)         !! Probability residual by row and choice
        integer :: status = 1
        character(len=160) :: message = 'Not calculated'
    end type ordinal_choice_matrix_results

    type :: ordinal_comparison_results
        real(dp) :: prob1 = 0.0_dp                     !! P(X1>X2)+P(X1=X2)/2
        real(dp) :: prob2 = 0.0_dp                     !! P(X2>X1)+P(X1=X2)/2
        integer :: status = 1
        character(len=160) :: message = 'Not calculated'
    end type ordinal_comparison_results

    type :: ordinal_comparison_matrix_results
        real(dp), allocatable :: prob1(:)              !! One stochastic-superiority probability per row
        real(dp), allocatable :: prob2(:)              !! One reverse probability per row
        integer :: status = 1
        character(len=160) :: message = 'Not calculated'
    end type ordinal_comparison_matrix_results

    interface prob_larger_ordinal_choice
        module procedure ordinal_choice_vector
        module procedure ordinal_choice_matrix
    end interface
    interface prob_larger_2ordinal
        module procedure ordinal_pair_vector
        module procedure ordinal_pair_matrix
        module procedure ordinal_pair_matrix_vector
        module procedure ordinal_pair_vector_matrix
    end interface
    interface cov_multinomial
        module procedure covariance_multinomial_vector
        module procedure covariance_multinomial_matrix
    end interface

contains

    pure logical function valid_probability_vector(probs) result(valid)
        real(dp), intent(in) :: probs(:)  !! Ordered category probabilities
        valid = size(probs)>0
        if (.not. valid) return
        valid = all(ieee_is_finite(probs))
        if (.not. valid) return
        valid = all(probs>=0.0_dp) .and. &
            abs(sum(probs)-1.0_dp)<=probability_tolerance
    end function valid_probability_vector

    function ordinal_choice_vector(probs) result(out)
        !! statsmodels.stats.diagnostic_gen.prob_larger_ordinal_choice (one row).
        real(dp), intent(in) :: probs(:)                !! Ordered choice probabilities, sum to 1
        type(ordinal_choice_results) :: out
        integer :: j, k
        real(dp) :: cumulative
        k = size(probs)
        if (.not. valid_probability_vector(probs)) then
            out%message = 'Expected finite nonnegative probabilities summing to one'
            return
        end if
        allocate(out%cdf_mid(k),out%residual(k))
        cumulative = 0.0_dp
        do j=1,k
            out%cdf_mid(j) = cumulative + 0.5_dp*probs(j)
            cumulative = cumulative + probs(j)
        end do
        out%residual = 2.0_dp*out%cdf_mid - 1.0_dp
        out%status = 0
        out%message = 'OK'
    end function ordinal_choice_vector

    function ordinal_choice_matrix(probs) result(out)
        !! Row-wise mid-rank CDF and ordinal probability residuals.
        real(dp), intent(in) :: probs(:,:)             !! Probabilities (observations, choices)
        type(ordinal_choice_matrix_results) :: out
        type(ordinal_choice_results) :: item
        integer :: i, n, k
        n=size(probs,1)
        k=size(probs,2)
        if (n<1 .or. k<1) then
            out%message = 'Expected nonempty observations-by-choices matrix'
            return
        end if
        allocate(out%cdf_mid(n,k),out%residual(n,k))
        do i=1,n
            item=ordinal_choice_vector(probs(i,:))
            if (item%status /= 0) then
                out%message = item%message
                return
            end if
            out%cdf_mid(i,:)=item%cdf_mid
            out%residual(i,:)=item%residual
        end do
        out%status=0
        out%message='OK'
    end function ordinal_choice_matrix

    function ordinal_pair_vector(probs1,probs2) result(out)
        !! P(X1>X2)+0.5 P(X1=X2) for ordered categorical distributions.
        real(dp), intent(in) :: probs1(:)             !! Group-1 ordered probabilities
        real(dp), intent(in) :: probs2(:)             !! Group-2 ordered probabilities
        type(ordinal_comparison_results) :: out
        integer :: j,k
        real(dp) :: cum1,cum2
        k=size(probs1)
        if (k /= size(probs2) .or. .not. valid_probability_vector(probs1) .or. &
            .not. valid_probability_vector(probs2)) then
            out%message='Require matching nonnegative probability vectors summing to one'
            return
        end if
        cum1=0.0_dp
        cum2=0.0_dp
        do j=1,k
            out%prob1=out%prob1+probs1(j)*(cum2+0.5_dp*probs2(j))
            out%prob2=out%prob2+probs2(j)*(cum1+0.5_dp*probs1(j))
            cum1=cum1+probs1(j)
            cum2=cum2+probs2(j)
        end do
        out%status=0
        out%message='OK'
    end function ordinal_pair_vector

    function ordinal_pair_matrix(probs1,probs2) result(out)
        !! Row-wise stochastic-superiority probabilities for two matrix arguments.
        real(dp), intent(in) :: probs1(:,:)          !! Group-1 probabilities (n,k)
        real(dp), intent(in) :: probs2(:,:)          !! Group-2 probabilities (n,k)
        type(ordinal_comparison_matrix_results) :: out
        type(ordinal_comparison_results) :: item
        integer :: i,n
        n=size(probs1,1)
        if (n<1 .or. size(probs1,2)<1 .or. any(shape(probs1)/=shape(probs2))) then
            out%message='Require matching, nonempty matrices'
            return
        end if
        allocate(out%prob1(n),out%prob2(n))
        do i=1,n
            item=ordinal_pair_vector(probs1(i,:),probs2(i,:))
            if (item%status /= 0) then
                out%message=item%message
                return
            end if
            out%prob1(i)=item%prob1
            out%prob2(i)=item%prob2
        end do
        out%status=0
        out%message='OK'
    end function ordinal_pair_matrix

    function ordinal_pair_matrix_vector(probs1,probs2) result(out)
        !! Broadcast the second distribution over all rows of the first.
        real(dp), intent(in) :: probs1(:,:)          !! Group-1 probabilities (n,k)
        real(dp), intent(in) :: probs2(:)            !! Shared group-2 distribution (k)
        type(ordinal_comparison_matrix_results) :: out
        type(ordinal_comparison_results) :: item
        integer :: i,n
        n=size(probs1,1)
        if (n<1 .or. size(probs1,2)/=size(probs2)) then
            out%message='Require matching category counts'
            return
        end if
        allocate(out%prob1(n),out%prob2(n))
        do i=1,n
            item=ordinal_pair_vector(probs1(i,:),probs2)
            if (item%status /= 0) then
                out%message=item%message
                return
            end if
            out%prob1(i)=item%prob1
            out%prob2(i)=item%prob2
        end do
        out%status=0
        out%message='OK'
    end function ordinal_pair_matrix_vector

    function ordinal_pair_vector_matrix(probs1,probs2) result(out)
        !! Broadcast the first distribution over all rows of the second.
        real(dp), intent(in) :: probs1(:)            !! Shared group-1 distribution (k)
        real(dp), intent(in) :: probs2(:,:)          !! Group-2 probabilities (n,k)
        type(ordinal_comparison_matrix_results) :: out
        type(ordinal_comparison_results) :: item
        integer :: i,n
        n=size(probs2,1)
        if (n<1 .or. size(probs2,2)/=size(probs1)) then
            out%message='Require matching category counts'
            return
        end if
        allocate(out%prob1(n),out%prob2(n))
        do i=1,n
            item=ordinal_pair_vector(probs1,probs2(i,:))
            if (item%status /= 0) then
                out%message=item%message
                return
            end if
            out%prob1(i)=item%prob1
            out%prob2(i)=item%prob2
        end do
        out%status=0
        out%message='OK'
    end function ordinal_pair_vector_matrix

    function covariance_multinomial_vector(probs,status) result(cov)
        !! Per-draw multinomial indicator covariance, diag(p)-p*p^T.
        real(dp), intent(in) :: probs(:)              !! Category probabilities (k)
        integer, optional, intent(out) :: status      !! Zero on valid probabilities
        real(dp), allocatable :: cov(:,:)
        integer :: i,j,k
        k=size(probs)
        allocate(cov(k,k))
        cov=0.0_dp
        if (present(status)) status=1
        if (.not. valid_probability_vector(probs)) return
        do j=1,k
            do i=1,k
                cov(i,j)=-probs(i)*probs(j)
            end do
            cov(j,j)=cov(j,j)+probs(j)
        end do
        if (present(status)) status=0
    end function covariance_multinomial_vector

    function covariance_multinomial_matrix(probs,status) result(cov)
        !! Batched per-draw multinomial covariances, shape (n,k,k).
        real(dp), intent(in) :: probs(:,:)           !! Probabilities (n,k)
        integer, optional, intent(out) :: status      !! Zero if every row valid
        real(dp), allocatable :: cov(:,:,:)
        real(dp), allocatable :: one(:,:)
        integer :: i,n,k,code
        n=size(probs,1)
        k=size(probs,2)
        allocate(cov(n,k,k))
        cov=0.0_dp
        if (present(status)) status=1
        if (n<1 .or. k<1) return
        do i=1,n
            one=covariance_multinomial_vector(probs(i,:),code)
            if (code/=0) return
            cov(i,:,:)=one
        end do
        if (present(status)) status=0
    end function covariance_multinomial_matrix

    elemental function var_multinomial(probs) result(variance)
        !! Diagonal elements of multinomial indicator covariance.
        real(dp), intent(in) :: probs               !! One probability, elemental over any array shape
        real(dp) :: variance
        variance=probs*(1.0_dp-probs)
    end function var_multinomial

    function test_chisquare_binning(counts,expected,sort_var,bins,df,ordered) result(out)
        !! Hosmer-Lemeshow / Fagerland-Hosmer ordered categorical calibration test.
        !! Bins are split at sorted row positions, matching numpy.array_split;
        !! ties in sort_var are stable rather than NumPy's default quicksort.
        !! Expected values may be per-row expected counts or probabilities;
        !! probabilities are rescaled when totals do not match.
        real(dp), intent(in) :: counts(:,:)          !! Observed choice counts (n,k)
        real(dp), intent(in) :: expected(:,:)        !! Expected choice counts or probabilities (n,k)
        real(dp), optional, intent(in) :: sort_var(:) !! Sort key (n); no key retains row order
        integer, optional, intent(in) :: bins        !! Number of equal-sized bins, default 10
        integer, optional, intent(in) :: df          !! Override asymptotic degrees of freedom
        logical, optional, intent(in) :: ordered     !! Use ordinal df adjustment if true
        type(binned_chisquare_results) :: out
        real(dp), allocatable :: expected_scaled(:,:)
        real(dp) :: n_observed,n_expected,chi,dfreal
        integer :: n,k,g,b,base,extra,idx,j,first,last,useddf,i
        logical :: isordered
        n=size(counts,1)
        k=size(counts,2)
        g=10
        if (present(bins)) g=bins
        isordered=.false.
        if (present(ordered)) isordered=ordered
        out%message='Require matching n-by-k matrices, n>=bins>=3 and k>=2'
        if (n<3 .or. k<2 .or. g<3 .or. g>n) return
        if (any(shape(expected)/=shape(counts))) return
        if (present(sort_var)) then
            if (size(sort_var)/=n) return
            if (.not. all(ieee_is_finite(sort_var))) then
                out%message='Sort values must be finite'
                return
            end if
        end if
        out%message='Observed and expected entries must be finite and nonnegative'
        if (.not. all(ieee_is_finite(counts)) .or. .not. all(ieee_is_finite(expected))) return
        if (any(counts<0.0_dp) .or. any(expected<0.0_dp)) return
        n_observed=sum(counts)
        n_expected=sum(expected)
        out%message='Observed and expected total counts must be positive'
        if (.not.ieee_is_finite(n_observed) .or. .not.ieee_is_finite(n_expected)) return
        if (n_observed<=0.0_dp .or. n_expected<=0.0_dp) return
        expected_scaled=expected
        if (abs(n_observed-n_expected)>1.0e-13_dp+1.0e-5_dp*abs(n_expected)) then
            out%message='Expected counts mismatch and do not represent probabilities'
            if (maxval(expected)>1.0_dp+1.0e-13_dp) return
            expected_scaled=expected*(n_observed/n_expected)
        end if
        useddf=(g-2)*(k-1)
        if (isordered) useddf=useddf+k-2
        if (present(df)) useddf=df
        out%message='Degrees of freedom must be positive'
        if (useddf<1) return
        allocate(out%freqs(g,k),out%probs(g,k),out%resid_pearson(g,k), &
            out%chi2_stat_groups(g),out%row_order(n),out%group_start(g),out%group_end(g))
        out%freqs=0.0_dp
        out%probs=0.0_dp
        out%chi2_stat_groups=0.0_dp
        do i=1,n
            out%row_order(i)=i
        end do
        if (present(sort_var)) call stable_argsort(sort_var,out%row_order)
        base=n/g
        extra=mod(n,g)
        last=0
        do b=1,g
            first=last+1
            last=last+base
            if (b<=extra) last=last+1
            out%group_start(b)=first
            out%group_end(b)=last
            do idx=first,last
                j=out%row_order(idx)
                out%freqs(b,:)=out%freqs(b,:)+counts(j,:)
                out%probs(b,:)=out%probs(b,:)+expected_scaled(j,:)
            end do
        end do
        out%message='All aggregated expected choice counts must be positive'
        if (any(out%probs<=0.0_dp)) return
        out%resid_pearson=(out%freqs-out%probs)/sqrt(out%probs)
        out%message='Nonfinite Pearson residual encountered'
        if (.not.all(ieee_is_finite(out%resid_pearson))) return
        do b=1,g
            out%chi2_stat_groups(b)=sum(out%resid_pearson(b,:)**2)
        end do
        chi=sum(out%chi2_stat_groups)
        dfreal=real(useddf,dp)
        out%statistic=chi
        out%pvalue=gammaincc(0.5_dp*dfreal,0.5_dp*chi)
        out%df=useddf
        out%nc_umvue=chi-dfreal
        out%nc=max(0.0_dp,out%nc_umvue)
        out%nc_lzd=max(out%nc_umvue,chi/(dfreal+1.0_dp))
        out%nc_krs=max(out%nc_umvue,2.0_dp*chi/(dfreal+2.0_dp))
        out%message='Nonfinite chi-square output'
        if (.not.ieee_is_finite(out%pvalue) .or. .not.ieee_is_finite(chi)) return
        out%status=0
        out%message='OK'
    end function test_chisquare_binning

    subroutine stable_argsort(keys,indices)
        !! Stable O(n log n) index merge-sort for finite keys.
        real(dp), intent(in) :: keys(:)      !! Sort keys, shape (n)
        integer, intent(inout) :: indices(:) !! One-based row identifiers (n)
        integer, allocatable :: scratch(:)
        integer :: width,left,mid,right,i,j,k,n
        n=size(indices)
        allocate(scratch(n))
        width=1
        do while (width<n)
            left=1
            do while (left<=n)
                mid=min(n,left+width-1)
                right=min(n,left+2*width-1)
                i=left
                j=mid+1
                do k=left,right
                    if (i>mid) then
                        scratch(k)=indices(j)
                        j=j+1
                    else if (j>right) then
                        scratch(k)=indices(i)
                        i=i+1
                    else if (keys(indices(i))<=keys(indices(j))) then
                        scratch(k)=indices(i)
                        i=i+1
                    else
                        scratch(k)=indices(j)
                        j=j+1
                    end if
                end do
                left=right+1
            end do
            indices=scratch
            if (width>n/2) exit
            width=2*width
        end do
    end subroutine stable_argsort
end module statsmodels_diagnostic_gen
