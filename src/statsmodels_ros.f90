! SPDX-License-Identifier: MIT
! Regression on order statistics (ROS) for left-censored data.
! Independent Fortran translation of statsmodels.imputation.ros (0.14.6).
module statsmodels_ros
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_power, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: impute_ros, impute_ros_values, cohn_numbers
    public :: ros_imputation_results, ros_cohn_results

    type :: ros_cohn_results
        !! The last entry is a terminal row with prob_exceedance=0.
        real(dp), allocatable :: lower_dl(:)         !! sorted thresholds; terminal value NaN
        real(dp), allocatable :: upper_dl(:)         !! next threshold; +infinity for last real threshold
        integer, allocatable :: nuncen_above(:)     !! detected observations within [lower_dl, upper_dl)
        integer, allocatable :: nobs_below(:)       !! censored <= threshold plus detected < threshold
        integer, allocatable :: ncen_equal(:)      !! censored at threshold
        real(dp), allocatable :: prob_exceedance(:) !! Cohn exceedance probability (last = 0)
        integer :: n_limits=0                     !! excludes terminal row
        integer :: status=1                       !! 0 success; nonzero invalid inputs
        character(len=160) :: message='Not calculated' !! diagnostic text
    end type ros_cohn_results

    type :: ros_imputation_results
        !! Values are sorted (censored first) when method='ros', but preserve
        !! original input order when method='none' or 'substitution'.
        real(dp), allocatable :: final(:)           !! imputed plus detected values (n_used)
        real(dp), allocatable :: observations(:)    !! original values (detection limits for non-detects)
        logical, allocatable :: censorship(:)      !! true for left-censored entries
        integer, allocatable :: original_index(:)  !! indices into original input, 1-based
        real(dp), allocatable :: plot_pos(:)        !! ROS plotting positions when used
        real(dp), allocatable :: zprelim(:)         !! normal quantiles of plotting positions
        real(dp), allocatable :: estimated(:)      !! ROS estimates, NaN for detected values
        real(dp) :: slope=0.0_dp                   !! regression coefficient, transformed units
        real(dp) :: intercept=0.0_dp               !! regression intercept, transformed units
        integer :: nobs=0                         !! original input count
        integer :: n_used=0                       !! returned final count
        integer :: n_dropped=0                    !! censored entries above maximum detected
        integer :: status=1                       !! 0 success; 1 invalid; 2 regression failure
        character(len=160) :: message='Not calculated' !! diagnostic text
        character(len=16) :: method='invalid'      !! 'none', 'substitution', or 'ros'
    end type ros_imputation_results

contains

    function cohn_numbers(observations, censorship) result(out)
        !! Compute Cohn counts and exceedance probabilities at detection limits.
        real(dp), intent(in) :: observations(:) !! values or detection limits, nobs
        logical, intent(in) :: censorship(:)    !! left-censored flags, nobs
        type(ros_cohn_results) :: out
        real(dp), allocatable :: dl(:)
        real(dp) :: nan, pos_inf
        integer :: n, nc, i, j, m, a, b
        n=size(observations)
        if (n == 0 .or. size(censorship) /= n) then
            out%message='Empty input or length mismatch'
            return
        end if
        if (.not.all(ieee_is_finite(observations))) then
            out%message='All observations must be finite'
            return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        pos_inf=ieee_value(0.0_dp,ieee_positive_inf)
        nc=count(censorship)
        if (nc==0) then
            allocate(out%lower_dl(0),out%upper_dl(0),out%nuncen_above(0), &
                     out%nobs_below(0),out%ncen_equal(0),out%prob_exceedance(0))
            out%status=0
            out%message='ok (no censored values)'
            return
        end if
        allocate(dl(nc+1))
        m=0
        do i=1,n
            if (.not.censorship(i)) cycle
            if (m>0) then
                if (any(dl(1:m)==observations(i))) cycle
            end if
            m=m+1
            dl(m)=observations(i)
        end do
        call sort_real(dl(1:m))
        if (minval(observations)<dl(1)) then
            dl(2:m+1)=dl(1:m)
            dl(1)=minval(observations)
            m=m+1
        end if
        out%n_limits=m
        allocate(out%lower_dl(m+1),out%upper_dl(m+1),out%nuncen_above(m+1), &
                 out%nobs_below(m+1),out%ncen_equal(m+1),out%prob_exceedance(m+1))
        out%lower_dl=nan
        out%upper_dl=nan
        out%nuncen_above=0
        out%nobs_below=0
        out%ncen_equal=0
        out%lower_dl(1:m)=dl(1:m)
        do j=1,m
            if (j<m) then
                out%upper_dl(j)=dl(j+1)
            else
                out%upper_dl(j)=pos_inf
            end if
            out%nuncen_above(j)=count(.not.censorship .and. observations>=out%lower_dl(j) &
                .and. observations<out%upper_dl(j))
            out%nobs_below(j)=count(censorship .and. observations<=out%lower_dl(j)) &
                +count(.not.censorship .and. observations<out%lower_dl(j))
            out%ncen_equal(j)=count(censorship .and. observations==out%lower_dl(j))
        end do
        out%prob_exceedance(m+1)=0.0_dp
        do j=m,1,-1
            a=out%nuncen_above(j)
            b=out%nobs_below(j)
            if (a+b <= 0) then
                out%message='Undefined Cohn exceedance probability'
                return
            end if
            out%prob_exceedance(j)=out%prob_exceedance(j+1) &
                +(1.0_dp-out%prob_exceedance(j+1))*real(a,dp)/real(a+b,dp)
        end do
        out%status=0
        out%message='ok'
    end function cohn_numbers

    function impute_ros(observations, censorship, min_uncensored, max_fraction_censored, &
                        substitution_fraction, transform) result(out)
        !! Left-censored Regression on Order Statistics (Helsel's ROS).
        !! For usual ROS, output is censored sorted ascending then detected
        !! sorted ascending, as in statsmodels 0.14.6 impute_ros(as_array=True).
        !! High detection limits above the largest measured detection are
        !! dropped only in the ROS branch, as in the Python implementation.
        real(dp), intent(in) :: observations(:)         !! observed values or detection limits
        logical, intent(in) :: censorship(:)            !! true for left-censored observations
        integer, intent(in), optional :: min_uncensored  !! minimum detected count, default 2
        real(dp), intent(in), optional :: max_fraction_censored !! ROS eligibility, default 0.8
        real(dp), intent(in), optional :: substitution_fraction !! fallback fraction, default 0.5
        character(len=*), intent(in), optional :: transform !! 'log' (default) or 'identity'
        type(ros_imputation_results) :: out
        type(ros_cohn_results) :: cohn
        real(dp), allocatable :: z(:), y(:), xp(:)
        integer, allocatable :: sorted(:), group_index(:), group_rank(:)
        integer :: n, nc, nd, min_n, i, j, n_used, nplot, idx
        real(dp) :: maxfrac, subfrac, max_detect, nan, denom, mean_x, mean_y
        character(len=16) :: scale

        n=size(observations)
        out%nobs=n
        if (n==0 .or. size(censorship)/=n) then
            out%message='Empty observations or length mismatch'
            return
        end if
        if (.not.all(ieee_is_finite(observations))) then
            out%message='All observations must be finite'
            return
        end if
        min_n=2
        if (present(min_uncensored)) min_n=min_uncensored
        maxfrac=0.8_dp
        if (present(max_fraction_censored)) maxfrac=max_fraction_censored
        subfrac=0.5_dp
        if (present(substitution_fraction)) subfrac=substitution_fraction
        if (min_n<2 .or. .not.ieee_is_finite(maxfrac) .or. .not.ieee_is_finite(subfrac) &
            .or. maxfrac<0.0_dp .or. maxfrac>1.0_dp .or. subfrac<0.0_dp) then
            out%message='Invalid ROS thresholds or substitution fraction'
            return
        end if
        scale='log'
        if (present(transform)) scale=trim(adjustl(transform))
        if (scale/='log' .and. scale/='identity') then
            out%message='transform must be log or identity'
            return
        end if
        nc=count(censorship)
        nd=n-nc
        if (nc==0 .or. nd<min_n .or. real(nc,dp)/real(n,dp)>maxfrac) then
            out%method='none'
            if (nc>0) out%method='substitution'
            out%n_used=n
            allocate(out%final(n),out%observations(n),out%censorship(n),out%original_index(n))
            out%final=observations
            if (nc>0) where(censorship) out%final=observations*subfrac
            out%observations=observations
            out%censorship=censorship
            out%original_index=[(i,i=1,n)]
            out%status=0
            out%message='ok'
            return
        end if
        if (scale=='log' .and. any(observations<=0.0_dp .and. .not.censorship)) then
            out%message='Log-transform requires positive detected observations'
            return
        end if
        cohn=cohn_numbers(observations,censorship)
        if (cohn%status/=0) then
            out%message=cohn%message
            return
        end if
        max_detect=maxval(observations,mask=.not.censorship)
        allocate(sorted(n))
        n_used=0
        do i=1,n
            if (censorship(i) .and. observations(i)>max_detect) cycle
            n_used=n_used+1
            sorted(n_used)=i
        end do
        ! Stable ascending order within censored / uncensored partitions.
        call sort_index_by_censor_value(sorted(1:n_used),observations,censorship)
        out%n_used=n_used
        out%n_dropped=n-n_used
        out%method='ros'
        allocate(out%final(n_used),out%observations(n_used),out%censorship(n_used), &
                 out%original_index(n_used),out%plot_pos(n_used),out%zprelim(n_used), &
                 out%estimated(n_used),group_index(n_used),group_rank(n_used),z(n_used),xp(n_used))
        out%original_index=sorted(1:n_used)
        out%observations=observations(out%original_index)
        out%censorship=censorship(out%original_index)
        out%final=out%observations
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%estimated=nan
        do i=1,n_used
            idx=0
            do j=1,cohn%n_limits
                if (cohn%lower_dl(j)<=out%observations(i)) idx=j
            end do
            if (idx==0) then
                out%message='No Cohn limit covers an observation'
                return
            end if
            group_index(i)=idx
            group_rank(i)=1
            do j=1,i-1
                if (group_index(j)==idx .and. (out%censorship(j).eqv.out%censorship(i))) &
                    group_rank(i)=group_rank(i)+1
            end do
            if (out%censorship(i)) then
                out%plot_pos(i)=(1.0_dp-cohn%prob_exceedance(idx)) &
                    *real(group_rank(i),dp)/real(cohn%ncen_equal(idx)+1,dp)
            else
                out%plot_pos(i)=1.0_dp-cohn%prob_exceedance(idx) &
                    +(cohn%prob_exceedance(idx)-cohn%prob_exceedance(idx+1)) &
                    *real(group_rank(i),dp)/real(cohn%nuncen_above(idx)+1,dp)
            end if
        end do
        ! statsmodels sorts the plotting positions of the nondetects, then
        ! maps them back to the sorted censored observations.
        nplot=count(out%censorship)
        call sort_real(out%plot_pos(1:nplot))
        if (any(out%plot_pos<=0.0_dp) .or. any(out%plot_pos>=1.0_dp)) then
            out%status=2
            out%message='ROS plotting probabilities must be in (0,1)'
            return
        end if
        do i=1,n_used
            out%zprelim(i)=normal_ppf(out%plot_pos(i))
        end do
        if (.not.all(ieee_is_finite(out%zprelim))) then
            out%status=2
            out%message='Nonfinite normal plotting quantile'
            return
        end if
        nplot=count(.not.out%censorship)
        allocate(y(nplot))
        y=pack(out%observations,.not.out%censorship)
        if (scale=='log') y=log(y)
        z=out%zprelim
        xp=pack(z,.not.out%censorship)
        mean_x=sum(xp)/real(nplot,dp)
        mean_y=sum(y)/real(nplot,dp)
        denom=sum((xp-mean_x)**2)
        if (denom<=tiny(denom) .or. .not.ieee_is_finite(denom)) then
            out%status=2
            out%message='ROS regression has singular plotting scores'
            return
        end if
        out%slope=dot_product(xp-mean_x,y-mean_y)/denom
        out%intercept=mean_y-out%slope*mean_x
        do i=1,n_used
            if (.not.out%censorship(i)) cycle
            out%estimated(i)=out%slope*z(i)+out%intercept
            if (scale=='log') out%estimated(i)=exp(out%estimated(i))
            out%final(i)=out%estimated(i)
        end do
        if (.not.all(ieee_is_finite(out%final))) then
            out%status=2
            out%message='ROS estimates overflowed or are nonfinite'
            return
        end if
        out%status=0
        out%message='ok'
    end function impute_ros

    function impute_ros_values(observations, censorship, min_uncensored, &
                              max_fraction_censored, substitution_fraction, transform, status) result(values)
        !! Array-valued convenience interface, matching Python as_array=True.
        real(dp), intent(in) :: observations(:)         !! observed values/detection limits
        logical, intent(in) :: censorship(:)            !! censored flags
        integer, intent(in), optional :: min_uncensored  !! default 2
        real(dp), intent(in), optional :: max_fraction_censored !! default 0.8
        real(dp), intent(in), optional :: substitution_fraction !! default 0.5
        character(len=*), intent(in), optional :: transform !! default log
        integer, intent(out), optional :: status         !! 0 if successful
        real(dp), allocatable :: values(:)              !! ROS-imputed values
        type(ros_imputation_results) :: result
        result=impute_ros(observations,censorship,min_uncensored,max_fraction_censored, &
                          substitution_fraction,transform)
        if (allocated(result%final)) then
            values=result%final
        else
            allocate(values(0))
        end if
        if (present(status)) status=result%status
    end function impute_ros_values

    subroutine sort_real(a)
        !! Stable ascending insertion sort; detector arrays are typically short.
        real(dp), intent(inout) :: a(:)     !! finite input values
        integer :: i,j
        real(dp) :: key
        do i=2,size(a)
            key=a(i)
            j=i-1
            do while(j>=1)
                if (a(j)<=key) exit
                a(j+1)=a(j)
                j=j-1
            end do
            a(j+1)=key
        end do
    end subroutine sort_real

    subroutine sort_index_by_censor_value(index,values,flags)
        !! Stable sort: censored first, then increasing observation value.
        integer, intent(inout) :: index(:)  !! row indices into values, n_used
        real(dp), intent(in) :: values(:)   !! original values
        logical, intent(in) :: flags(:)     !! censorship flags
        integer :: i,j,key
        do i=2,size(index)
            key=index(i)
            j=i-1
            do while(j>=1)
                if (flags(index(j)) .neqv. flags(key)) then
                    if (flags(index(j))) exit
                else
                    if (values(index(j))<=values(key)) exit
                end if
                index(j+1)=index(j)
                j=j-1
            end do
            index(j+1)=key
        end do
    end subroutine sort_index_by_censor_value
end module statsmodels_ros
