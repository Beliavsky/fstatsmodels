! SPDX-License-Identifier: MIT
! Cressie-Read power divergences and binned discrete goodness-of-fit tests.
! Numerical definitions and bin construction follow statsmodels.stats.gof
! (statsmodels 0.14.6), with explicit status-based input validation.
module statsmodels_gof_discrete
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: expected_tolerance = 1.0e-8_dp
    real(dp), parameter :: cdf_tolerance = 1.0e-12_dp
    integer, parameter :: scan_limit = 1000

    public :: powerdiscrepancy, power_discrepancy_result, power_discrepancy_array_result
    public :: gof_binning_discrete, gof_chisquare_discrete
    public :: discrete_gof_binning_result, discrete_gof_test_result, discrete_cdf

    type :: power_discrepancy_result
        real(dp) :: statistic = 0.0_dp            !! Cressie-Read divergence
        real(dp) :: pvalue = 1.0_dp               !! Asymptotic chi-square tail
        real(dp) :: lambda = 0.0_dp               !! Power-divergence exponent
        integer :: df = 0                        !! Number of bins - 1 - ddof
        integer :: status = 1                    !! Zero indicates success
        character(len=160) :: message = 'Not evaluated'
    end type

    type :: power_discrepancy_array_result
        real(dp), allocatable :: statistic(:)     !! Statistic for each series
        real(dp), allocatable :: pvalue(:)        !! P-value for each series
        integer, allocatable :: series_status(:)  !! Status for each series
        integer :: df = 0                        !! Common chi-square degrees of freedom
        integer :: status = 1                    !! Zero if every series succeeded
        character(len=160) :: message = 'Not evaluated'
    end type

    type :: discrete_gof_binning_result
        integer, allocatable :: observed(:)      !! Empirical counts by bin
        real(dp), allocatable :: expected(:)     !! Expected counts by bin
        real(dp), allocatable :: boundaries(:)   !! Histogram bin edges (nbins+1)
        integer :: status = 1                    !! Zero indicates success
        character(len=160) :: message = 'Not evaluated'
    end type

    type :: discrete_gof_test_result
        type(discrete_gof_binning_result) :: bins  !! Counts and bin boundaries
        real(dp) :: statistic = 0.0_dp           !! Pearson chi-square statistic
        real(dp) :: pvalue = 1.0_dp              !! Asymptotic chi-square tail
        real(dp) :: alpha = 0.05_dp              !! Significance threshold
        integer :: df = 0                       !! Number of bins - 1
        logical :: passed = .false.              !! True when pvalue > alpha
        integer :: status = 1                   !! Zero indicates success
        character(len=160) :: message = 'Not evaluated'
    end type

    abstract interface
        function discrete_cdf(x, parameters) result(probability)
            import dp
            integer, intent(in) :: x                  !! Integer observation cutoff
            real(dp), intent(in) :: parameters(:)     !! Parameters of distribution
            real(dp) :: probability                   !! P(X <= x)
        end function
    end interface

    interface powerdiscrepancy
        module procedure powerdiscrepancy_vector
        module procedure powerdiscrepancy_matrix
        module procedure powerdiscrepancy_matrix_shared
    end interface

contains

    function powerdiscrepancy_vector(observed, expected, lambd, ddof, method) result(out)
        !! statsmodels.stats.gof.powerdiscrepancy for one count vector.
        !! Expected may be bin counts summing to sum(observed), or probabilities
        !! summing to one. Exact zero observations are handled by continuity.
        real(dp), intent(in) :: observed(:)           !! Nonnegative observed frequencies
        real(dp), intent(in) :: expected(:)           !! Positive expected counts/probabilities
        real(dp), intent(in), optional :: lambd       !! Power exponent; default 0
        integer, intent(in), optional :: ddof         !! Fitted-parameter df correction
        character(len=*), intent(in), optional :: method !! Named power statistic
        type(power_discrepancy_result) :: out
        integer :: k, i, correction
        real(dp) :: total, expected_total, a, scale, term, tally, oi, ei

        k=size(observed)
        correction=0
        if (present(ddof)) correction=ddof
        if (k<2 .or. size(expected)/=k .or. correction<0 .or. correction>=k-1) then
            out%message='Need at least two bins, matching arrays, and positive degrees of freedom'
            return
        end if
        if (.not.all(ieee_is_finite(observed)) .or. .not.all(ieee_is_finite(expected))) then
            out%message='Frequencies must be finite'
            return
        end if
        if (any(observed<0.0_dp) .or. any(expected<=0.0_dp)) then
            out%message='Observed counts must be nonnegative and expected counts positive'
            return
        end if
        total=sum(observed)
        expected_total=sum(expected)
        if (.not.ieee_is_finite(total) .or. .not.ieee_is_finite(expected_total) .or. total<=0.0_dp) then
            out%message='Total observed and expected frequencies must be finite and positive'
            return
        end if
        if (abs(expected_total-total)<=expected_tolerance*total) then
            scale=1.0_dp
        else if (abs(expected_total-1.0_dp)<=expected_tolerance) then
            scale=total
        else
            out%message='Expected frequencies must sum to observed total or one'
            return
        end if
        if (present(lambd) .and. present(method)) then
            out%message='Specify either lambd or method, not both'
            return
        end if
        a=0.0_dp
        if (present(lambd)) a=lambd
        if (present(method)) then
            select case(trim(adjustl(method)))
            case('loglikeratio')
                a=0.0_dp
            case('freeman_tukey')
                a=-0.5_dp
            case('pearson')
                a=1.0_dp
            case('modified_loglikeratio')
                a=-1.0_dp
            case('cressie_read')
                a=2.0_dp/3.0_dp
            case('neyman')
                a=-2.0_dp
            case default
                out%message='Unknown power-divergence method'
                return
            end select
        end if
        if (.not.ieee_is_finite(a)) then
            out%message='The divergence exponent must be finite'
            return
        end if
        tally=0.0_dp
        do i=1,k
            oi=observed(i)
            ei=scale*expected(i)
            if (oi==0.0_dp) then
                if (a<=-1.0_dp) then
                    tally=ieee_value(0.0_dp,ieee_positive_inf)
                    exit
                end if
                cycle
            end if
            if (a==0.0_dp) then
                term=2.0_dp*oi*log(oi/ei)
            else if (a==-1.0_dp) then
                term=2.0_dp*ei*log(ei/oi)
            else
                term=2.0_dp*oi*(exp(a*log(oi/ei))-1.0_dp)/(a*(a+1.0_dp))
            end if
            tally=tally+term
        end do
        if (.not.ieee_is_finite(tally)) then
            if (any(observed==0.0_dp) .and. a<=-1.0_dp) then
                out%statistic=tally
                out%pvalue=0.0_dp
                out%status=0
                out%message='OK (infinite divergence from an empty bin)'
            else
                out%message='Divergence overflowed'
            end if
        else
            out%statistic=max(0.0_dp,tally)
            out%pvalue=chi_square_survival(out%statistic,k-1-correction)
            out%status=0
            out%message='OK'
        end if
        out%df=k-1-correction
        out%lambda=a
    end function powerdiscrepancy_vector

    function powerdiscrepancy_matrix(observed, expected, axis, lambd, ddof, method) result(out)
        !! Apply the divergence to matrix columns (axis=1) or rows (axis=2).
        real(dp), intent(in) :: observed(:,:)          !! Observed frequency matrix
        real(dp), intent(in) :: expected(:,:)          !! Matching expected matrix
        integer, intent(in), optional :: axis         !! Bin dimension, 1 (default) or 2
        real(dp), intent(in), optional :: lambd       !! Power exponent
        integer, intent(in), optional :: ddof         !! Fitted-parameter df correction
        character(len=*), intent(in), optional :: method !! Named power statistic
        type(power_discrepancy_array_result) :: out
        type(power_discrepancy_result) :: current
        integer :: along, nseries, j
        if (any(shape(observed)/=shape(expected))) then
            out%message='Observed and expected matrices need the same dimensions'
            return
        end if
        along=1
        if (present(axis)) along=axis
        if (along/=1 .and. along/=2) then
            out%message='axis must be 1 or 2'
            return
        end if
        nseries=size(observed,3-along)
        allocate(out%statistic(nseries),out%pvalue(nseries),out%series_status(nseries))
        out%status=0
        out%message='OK'
        do j=1,nseries
            if (along==1) then
                current=powerdiscrepancy_vector(observed(:,j),expected(:,j),lambd,ddof,method)
            else
                current=powerdiscrepancy_vector(observed(j,:),expected(j,:),lambd,ddof,method)
            end if
            out%statistic(j)=current%statistic
            out%pvalue(j)=current%pvalue
            out%series_status(j)=current%status
            out%df=current%df
            if (current%status/=0) then
                out%status=current%status
                out%message=current%message
            end if
        end do
    end function powerdiscrepancy_matrix

    function powerdiscrepancy_matrix_shared(observed, expected, axis, lambd, ddof, method) result(out)
        !! Use one expected vector across all rows or columns; normalize each
        !! series independently, matching Python's probability-vector broadcast.
        real(dp), intent(in) :: observed(:,:)          !! Count matrix
        real(dp), intent(in) :: expected(:)            !! Common expected counts/proportions
        integer, intent(in), optional :: axis         !! Bin dimension, 1 or 2
        real(dp), intent(in), optional :: lambd       !! Power exponent
        integer, intent(in), optional :: ddof         !! Degrees-of-freedom correction
        character(len=*), intent(in), optional :: method !! Named method
        type(power_discrepancy_array_result) :: out
        type(power_discrepancy_result) :: current
        integer :: along,nseries,j
        along=1
        if (present(axis)) along=axis
        if (along/=1 .and. along/=2) then
            out%message='axis must be 1 or 2'
            return
        end if
        if (size(observed,along)/=size(expected)) then
            out%message='Expected vector must match the bin dimension'
            return
        end if
        nseries=size(observed,3-along)
        allocate(out%statistic(nseries),out%pvalue(nseries),out%series_status(nseries))
        out%status=0
        out%message='OK'
        do j=1,nseries
            if (along==1) then
                current=powerdiscrepancy_vector(observed(:,j),expected,lambd,ddof,method)
            else
                current=powerdiscrepancy_vector(observed(j,:),expected,lambd,ddof,method)
            end if
            out%statistic(j)=current%statistic
            out%pvalue(j)=current%pvalue
            out%series_status(j)=current%status
            out%df=current%df
            if (current%status/=0) then
                out%status=current%status
                out%message=current%message
            end if
        end do
    end function powerdiscrepancy_matrix_shared

    function gof_binning_discrete(sample, cdf, parameters, support_lower, support_upper, nsupp) result(out)
        !! statsmodels 0.14.6 discrete binning with approximately equal mass.
        !! Infinite upper support: pass huge(0). Fortran uses real bin edges
        !! with a +1e-8 offset except for the first and infinite boundaries.
        integer, intent(in) :: sample(:)               !! Integer-valued observations
        procedure(discrete_cdf) :: cdf                 !! Distribution cumulative probability
        real(dp), intent(in) :: parameters(:)          !! Distribution parameters
        integer, intent(in) :: support_lower           !! Inclusive smallest observation
        integer, intent(in) :: support_upper           !! Inclusive largest, or huge(0)
        integer, intent(in), optional :: nsupp          !! Target approximately equal-mass bins
        type(discrete_gof_binning_result) :: out
        integer :: bins_requested, scan_low, scan_high, j, nb, i, index, n
        integer, allocatable :: limits(:)
        real(dp), allocatable :: masses(:)
        real(dp) :: lastcdf,current,threshold, upper_edge
        logical :: unbounded

        n=size(sample)
        bins_requested=20
        if (present(nsupp)) bins_requested=nsupp
        if (n<=0 .or. bins_requested<1 .or. support_lower>support_upper) then
            out%message='Need observations, positive number of bins, and valid support'
            return
        end if
        if (support_lower< -scan_limit) then
            out%message='Lower support below -1000 is outside the statsmodels 0.14.6 scan'
            return
        end if
        unbounded=(support_upper==huge(0))
        scan_low=max(support_lower,-scan_limit)
        scan_high=min(support_upper,scan_limit)
        if (scan_low>scan_high) then
            out%message='Empty scan range'
            return
        end if
        allocate(limits(scan_high-scan_low+3),masses(scan_high-scan_low+3))
        nb=0
        limits(1)=scan_low
        lastcdf=0.0_dp
        threshold=1.0_dp/real(bins_requested,dp)
        do j=scan_low,scan_high
            current=cdf(j,parameters)
            if (.not.ieee_is_finite(current)) then
                out%message='Distribution CDF returned a nonfinite value'
                return
            end if
            if (current<lastcdf-cdf_tolerance .or. current< -cdf_tolerance .or. current>1.0_dp+cdf_tolerance) then
                out%message='Distribution CDF must be nondecreasing and between zero and one'
                return
            end if
            current=max(0.0_dp,min(1.0_dp,current))
            if (current-lastcdf>=threshold-1.0e-14_dp) then
                nb=nb+1
                limits(nb+1)=j
                masses(nb)=current-lastcdf
                lastcdf=current
                if (current>1.0_dp-threshold) exit
            end if
        end do
        if (limits(nb+1)<support_upper) then
            nb=nb+1
            limits(nb+1)=support_upper
            masses(nb)=1.0_dp-lastcdf
        end if
        if (nb<1) then
            out%message='No bins generated from the supplied CDF'
            return
        end if
        allocate(out%observed(nb),out%expected(nb),out%boundaries(nb+1))
        out%observed=0
        out%expected=real(n,dp)*masses(:nb)
        out%boundaries(1)=real(support_lower,dp)
        do i=2,nb+1
            if (unbounded .and. i==nb+1 .and. limits(i)==huge(0)) then
                upper_edge=ieee_value(0.0_dp,ieee_positive_inf)
            else
                upper_edge=real(limits(i),dp)+1.0e-8_dp
            end if
            out%boundaries(i)=upper_edge
        end do
        do j=1,n
            do index=1,nb
                if (real(sample(j),dp)>=out%boundaries(index) .and. &
                    real(sample(j),dp)<out%boundaries(index+1)) then
                    out%observed(index)=out%observed(index)+1
                    exit
                end if
                if (index==nb .and. real(sample(j),dp)==out%boundaries(index+1)) then
                    out%observed(index)=out%observed(index)+1
                end if
            end do
        end do
        out%status=0
        out%message='OK'
    end function gof_binning_discrete

    function gof_chisquare_discrete(sample, cdf, parameters, support_lower, support_upper, alpha, nsupp) result(out)
        !! Pearson chi-square goodness-of-fit test using statsmodels bins.
        integer, intent(in) :: sample(:)                !! Integer-valued sample
        procedure(discrete_cdf) :: cdf                  !! Distribution CDF callback
        real(dp), intent(in) :: parameters(:)           !! Distribution parameters
        integer, intent(in) :: support_lower            !! Lowest possible observation
        integer, intent(in) :: support_upper            !! Highest, or huge(0)
        real(dp), intent(in), optional :: alpha         !! Significance, default 0.05
        integer, intent(in), optional :: nsupp          !! Target bin count, default 20
        type(discrete_gof_test_result) :: out
        integer :: i, k
        real(dp) :: delta
        if (present(alpha)) out%alpha=alpha
        if (.not.ieee_is_finite(out%alpha) .or. out%alpha<=0.0_dp .or. out%alpha>=1.0_dp) then
            out%message='alpha must be strictly between zero and one'
            return
        end if
        out%bins=gof_binning_discrete(sample,cdf,parameters,support_lower,support_upper,nsupp)
        if (out%bins%status/=0) then
            out%message=out%bins%message
            return
        end if
        k=size(out%bins%expected)
        if (k<2 .or. any(out%bins%expected<=0.0_dp)) then
            out%message='Chi-square requires at least two positive-expected-count bins'
            return
        end if
        out%statistic=0.0_dp
        do i=1,k
            delta=real(out%bins%observed(i),dp)-out%bins%expected(i)
            out%statistic=out%statistic+delta*delta/out%bins%expected(i)
        end do
        out%df=k-1
        out%pvalue=chi_square_survival(out%statistic,out%df)
        out%passed=out%pvalue>out%alpha
        out%status=0
        out%message='OK'
    end function gof_chisquare_discrete

    pure function chi_square_survival(value,df) result(p)
        !! Regularized upper incomplete gamma Q(df/2,value/2).
        real(dp), intent(in) :: value                   !! Nonnegative chi-square statistic
        integer, intent(in) :: df                       !! Positive degrees of freedom
        real(dp) :: p
        p=regularized_gamma_q(0.5_dp*real(df,dp),0.5_dp*value)
    end function chi_square_survival

    pure function regularized_gamma_q(a,x) result(q)
        !! Stable series / continued-fraction evaluation (Numerical Recipes).
        real(dp), intent(in) :: a                       !! Positive shape
        real(dp), intent(in) :: x                       !! Nonnegative argument
        real(dp) :: q,term,summ,b,c,d,h,an,delta,logfac
        real(dp), parameter :: min_frac=1.0e-300_dp
        integer :: j
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        logfac=a*log(x)-x-log_gamma(a)
        if (x<a+1.0_dp) then
            term=1.0_dp/a
            summ=term
            do j=1,2000
                term=term*x/(a+real(j,dp))
                summ=summ+term
                if (abs(term)<=abs(summ)*1.0e-15_dp) exit
            end do
            q=1.0_dp-summ*exp(logfac)
        else
            b=x+1.0_dp-a
            c=1.0_dp/min_frac
            d=1.0_dp/max(b,min_frac)
            h=d
            do j=1,2000
                an=-real(j,dp)*(real(j,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<min_frac) d=min_frac
                c=b+an/c
                if (abs(c)<min_frac) c=min_frac
                d=1.0_dp/d
                delta=d*c
                h=h*delta
                if (abs(delta-1.0_dp)<=1.0e-15_dp) exit
            end do
            q=exp(logfac)*h
        end if
        q=max(0.0_dp,min(1.0_dp,q))
    end function regularized_gamma_q

end module statsmodels_gof_discrete
