! SPDX-License-Identifier: MIT
! Sandwich covariance estimators for least-squares regression.
! Corresponds to statsmodels.stats.sandwich_covariance (statsmodels 0.14.6).
module statsmodels_sandwich_covariance
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, cluster_jackknife_linear
    implicit none
    private
    integer, parameter :: dp = real64

    public :: sandwich_covariance_result, two_way_cluster_covariance_result
    public :: cov_white_simple, cov_hac, cov_cluster, cov_cluster_2groups
    public :: cov_nw_panel, cov_nw_groupsum
    ! Internal score-level kernels shared with nonlinear GLMs.
    public :: clustered_meat, cluster_factor, panel_hac_covariance

    type :: sandwich_covariance_result
        real(dp), allocatable :: cov(:,:)          !! Sandwich covariance matrix, (k,k)
        integer :: n_clusters = 0                  !! Number of distinct clusters (cluster estimator)
        integer :: nlags = 0                       !! HAC bandwidth (HAC estimator)
        integer :: n_periods = 0                   !! Distinct periods (Driscoll-Kraay)
        integer :: status = 1                      !! 0 on success
        character(len=160) :: message = 'Not evaluated'
    end type sandwich_covariance_result

    type :: two_way_cluster_covariance_result
        real(dp), allocatable :: cov(:,:)          !! Two-way sandwich covariance, (k,k)
        real(dp), allocatable :: cov_group1(:,:)   !! Covariance clustered on group 1
        real(dp), allocatable :: cov_group2(:,:)   !! Covariance clustered on group 2
        real(dp), allocatable :: cov_intersection(:,:) !! Intersection covariance subtracted
        integer :: n_group1 = 0                    !! Unique group-1 labels
        integer :: n_group2 = 0                    !! Unique group-2 labels
        integer :: n_intersection = 0              !! Unique (group1,group2) pairs
        integer :: status = 1                      !! 0 on success
        character(len=160) :: message = 'Not evaluated'
    end type two_way_cluster_covariance_result

contains

    function cov_white_simple(fit, use_correction) result(out)
        !! White/HC1-style covariance using statsmodels' correction default.
        type(regression_results), intent(in) :: fit !! Fitted unweighted OLS model
        logical, optional, intent(in) :: use_correction !! Multiply by n/(n-k) (default true)
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: xu(:,:), bread(:,:), meat(:,:)
        integer :: n, k
        logical :: corrected

        call get_scores(fit, xu, bread, out%message)
        if (.not.allocated(xu)) return
        n = size(xu,1)
        k = size(xu,2)
        corrected = .true.
        if (present(use_correction)) corrected = use_correction
        if (corrected .and. n<=k) then
            out%message='Small-sample correction needs n > number of regressors'
            return
        end if
        meat = matmul(transpose(xu),xu)
        out%cov = sandwich(bread, meat)
        if (corrected) out%cov = out%cov * real(n,dp)/real(n-k,dp)
        out%status=0
        out%message='OK'
    end function cov_white_simple

    function cov_hac(fit, nlags, kernel, use_correction) result(out)
        !! Newey-West HAC covariance for equally spaced ordered observations.
        type(regression_results), intent(in) :: fit !! Fitted unweighted OLS model
        integer, optional, intent(in) :: nlags !! Maximum included lag (automatic if omitted)
        character(len=*), optional, intent(in) :: kernel !! 'bartlett' (default) or 'uniform'
        logical, optional, intent(in) :: use_correction !! Multiply by n/(n-k) (default true)
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: xu(:,:), bread(:,:), meat(:,:), cross(:,:)
        real(dp) :: weight
        integer :: n, k, lag, lag_max
        logical :: corrected, bartlett

        call get_scores(fit, xu, bread, out%message)
        if (.not.allocated(xu)) return
        n = size(xu,1)
        k = size(xu,2)
        corrected = .true.
        if (present(use_correction)) corrected = use_correction
        if (corrected .and. n<=k) then
            out%message='Small-sample correction needs n > number of regressors'
            return
        end if
        lag_max = int(4.0_dp*(real(n,dp)/100.0_dp)**(2.0_dp/9.0_dp))
        if (present(nlags)) lag_max = nlags
        if (lag_max<0) then
            out%message='nlags must be nonnegative'
            return
        end if
        bartlett = .true.
        if (present(kernel)) then
            select case(trim(adjustl(kernel)))
            case('bartlett','Bartlett')
                bartlett=.true.
            case('uniform','Uniform')
                bartlett=.false.
            case default
                out%message='Unknown kernel: expected bartlett or uniform'
                return
            end select
        end if
        out%nlags=lag_max
        meat=matmul(transpose(xu),xu)
        do lag=1,min(lag_max,n-1)
            weight=1.0_dp
            if (bartlett) weight=1.0_dp-real(lag,dp)/(real(lag_max,dp)+1.0_dp)
            cross=matmul(transpose(xu(lag+1:n,:)),xu(1:n-lag,:))
            meat=meat + weight*(cross+transpose(cross))
        end do
        out%cov=sandwich(bread,meat)
        if (corrected) out%cov=out%cov * real(n,dp)/real(n-k,dp)
        out%status=0
        out%message='OK'
    end function cov_hac

    function cov_cluster(fit, group, use_correction, crv_type) result(out)
        !! One-way CRV1, CRV3 or mean-centered cluster jackknife covariance.
        type(regression_results), intent(in) :: fit !! Fitted OLS (or WLS for jackknife types)
        integer, intent(in) :: group(:)            !! Cluster IDs (arbitrary integer labels), n
        logical, optional, intent(in) :: use_correction !! Use CR1 correction (default true)
        character(len=*), optional, intent(in) :: crv_type !! cluster (default), cluster-crv3, cluster-jk
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: xu(:,:), bread(:,:), meat(:,:)
        integer :: n, k, ng
        logical :: corrected

        corrected=.true.
        if (present(use_correction)) corrected=use_correction
        if (present(crv_type)) then
            select case (crv_type)
            case ('cluster')
                ! Preserve the existing CRV1 implementation.
            case ('cluster-crv3','cluster-jk')
                call cluster_jackknife_linear(fit,group,crv_type=='cluster-jk',corrected, &
                                              out%cov,out%n_clusters,out%message)
                if (allocated(out%cov)) out%status=0
                return
            case default
                out%message='Unknown crv_type: use cluster, cluster-crv3 or cluster-jk'
                return
            end select
        end if
        call get_scores(fit,xu,bread,out%message)
        if (.not.allocated(xu)) return
        n=size(xu,1)
        k=size(xu,2)
        if (size(group)/=n) then
            out%message='Cluster labels must have one entry per observation'
            return
        end if
        corrected=.true.
        if (present(use_correction)) corrected=use_correction
        if (corrected .and. n<=k) then
            out%message='Small-sample correction needs n > number of regressors'
            return
        end if
        call clustered_meat(xu,group,meat,ng)
        if (ng<2) then
            out%message='At least two distinct clusters are required'
            return
        end if
        out%cov=sandwich(bread,meat)
        if (corrected) out%cov=out%cov * cluster_factor(n,k,ng)
        out%n_clusters=ng
        out%status=0
        out%message='OK'
    end function cov_cluster

    function cov_cluster_2groups(fit, group1, group2, use_correction, crv_type) result(out)
        !! Cameron-Gelbach-Miller two-way CRV1: V_g1+V_g2-V_(g1,g2).
        type(regression_results), intent(in) :: fit !! Fitted unweighted OLS model
        integer, intent(in) :: group1(:)           !! First cluster ID per observation
        integer, intent(in) :: group2(:)           !! Second cluster ID per observation
        logical, optional, intent(in) :: use_correction !! Use CR1 corrections (default true)
        character(len=*), optional, intent(in) :: crv_type !! only cluster (CRV1)
        type(two_way_cluster_covariance_result) :: out
        type(sandwich_covariance_result) :: first, second
        real(dp), allocatable :: xu(:,:), bread(:,:), meat(:,:)
        integer :: n, k, ng
        logical :: corrected

        if (present(crv_type)) then
            if (crv_type /= 'cluster') then
                out%message='Two-way clustering supports only CRV1 (cluster)'
                return
            end if
        end if
        call get_scores(fit,xu,bread,out%message)
        if (.not.allocated(xu)) return
        n=size(xu,1)
        k=size(xu,2)
        if (size(group1)/=n .or. size(group2)/=n) then
            out%message='Both cluster arrays must have one entry per observation'
            return
        end if
        corrected=.true.
        if (present(use_correction)) corrected=use_correction
        first=cov_cluster(fit,group1,corrected)
        if (first%status/=0) then
            out%message='First cluster dimension: '//trim(first%message)
            return
        end if
        second=cov_cluster(fit,group2,corrected)
        if (second%status/=0) then
            out%message='Second cluster dimension: '//trim(second%message)
            return
        end if
        call clustered_meat(xu,group1,meat,ng,group2)
        if (ng<2) then
            out%message='At least two distinct cluster intersections are required'
            return
        end if
        out%cov_intersection=sandwich(bread,meat)
        if (corrected) out%cov_intersection=out%cov_intersection*cluster_factor(n,k,ng)
        out%cov_group1=first%cov
        out%cov_group2=second%cov
        out%cov=out%cov_group1 + out%cov_group2 - out%cov_intersection
        out%cov=0.5_dp*(out%cov+transpose(out%cov))
        out%n_group1=first%n_clusters
        out%n_group2=second%n_clusters
        out%n_intersection=ng
        out%status=0
        out%message='OK'
    end function cov_cluster_2groups

    function cov_nw_panel(fit, nlags, groupidx, kernel, correction) result(out)
        type(regression_results), intent(in) :: fit
        integer, intent(in) :: nlags
        integer, intent(in) :: groupidx(:,:)
        character(len=*), optional, intent(in) :: kernel, correction
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: xu(:,:), bread(:,:)
        call get_scores(fit,xu,bread,out%message)
        if (.not.allocated(xu)) return
        out=cov_nw_panel_scores(xu,bread,nlags,groupidx,kernel,correction)
    end function cov_nw_panel

    function cov_nw_panel_scores(xu,bread, nlags, groupidx, kernel, correction) result(out)
        !! Panel Newey-West HAC: lagged scores are paired only within individuals.
        !! Mirrors statsmodels.stats.sandwich_covariance.cov_nw_panel.
        real(dp), intent(in) :: xu(:,:),bread(:,:)
        integer, intent(in) :: nlags !! Maximum lag within a group, >=0 and < longest group length
        integer, intent(in) :: groupidx(:,:) !! Bounds (2,ng): [first,last] per group, 1-based and inclusive
        character(len=*), optional, intent(in) :: kernel !! 'bartlett' (default) or 'uniform'
        character(len=*), optional, intent(in) :: correction !! 'hac' (default), 'cluster', or 'none'
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: meat(:,:), cross(:,:)
        real(dp) :: weight
        integer :: n, k, ng, ig, lag, first, last, previous, max_span, correction_code
        logical :: bartlett, valid

        n=size(xu,1)
        k=size(xu,2)
        if (nlags<0) then
            out%message='nlags must be nonnegative'
            return
        end if
        if (size(groupidx,1)/=2 .or. size(groupidx,2)<1) then
            out%message='groupidx must have shape (2,number_of_groups)'
            return
        end if
        ng=size(groupidx,2)
        previous=0
        max_span=0
        do ig=1,ng
            first=groupidx(1,ig)
            last=groupidx(2,ig)
            if (first/=previous+1 .or. last<first .or. last>n) then
                out%message='Groups must be nonempty, consecutive and cover observations in order'
                return
            end if
            max_span=max(max_span,last-first+1)
            previous=last
        end do
        if (previous/=n) then
            out%message='Group bounds must cover every observation'
            return
        end if
        if (nlags>=max_span .and. nlags>0) then
            out%message='At least one group must contain more observations than nlags'
            return
        end if
        call parse_panel_kernel(kernel,bartlett,valid)
        if (.not.valid) then
            out%message='Unknown kernel: expected bartlett or uniform'
            return
        end if
        correction_code=parse_panel_correction(correction,1)
        if (correction_code<0) then
            out%message='Unknown correction: expected hac, cluster or none'
            return
        end if
        if (correction_code/=0 .and. n<=k) then
            out%message='Finite-sample correction needs n > number of regressors'
            return
        end if
        if (correction_code==2 .and. ng<2) then
            out%message='Cluster correction needs at least two groups'
            return
        end if
        allocate(cross(k,k))
        meat=matmul(transpose(xu),xu)
        do lag=1,nlags
            weight=1.0_dp
            if (bartlett) weight=1.0_dp-real(lag,dp)/real(nlags+1,dp)
            cross=0.0_dp
            do ig=1,ng
                first=groupidx(1,ig)
                last=groupidx(2,ig)
                if (last-first+1<=lag) cycle
                cross=cross+matmul(transpose(xu(first+lag:last,:)),xu(first:last-lag,:))
            end do
            meat=meat+weight*(cross+transpose(cross))
        end do
        out%cov=sandwich(bread,meat)
        select case(correction_code)
        case(1)
            out%cov=out%cov*real(n,dp)/real(n-k,dp)
        case(2)
            out%cov=out%cov*cluster_factor(n,k,ng)
        end select
        out%nlags=nlags
        out%n_clusters=ng
        out%status=0
        out%message='OK'
    end function cov_nw_panel_scores

    function cov_nw_groupsum(fit, nlags, time, kernel, correction) result(out)
        type(regression_results), intent(in) :: fit
        integer, intent(in) :: nlags
        integer, intent(in) :: time(:)
        character(len=*), optional, intent(in) :: kernel, correction
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: xu(:,:), bread(:,:)
        call get_scores(fit,xu,bread,out%message)
        if (.not.allocated(xu)) return
        out=cov_nw_groupsum_scores(xu,bread,nlags,time,kernel,correction)
    end function cov_nw_groupsum

    function cov_nw_groupsum_scores(xu,bread, nlags, time, kernel, correction) result(out)
        !! Driscoll-Kraay covariance: HAC of score sums for successive time periods.
        !! Mirrors statsmodels.stats.sandwich_covariance.cov_nw_groupsum.
        real(dp), intent(in) :: xu(:,:),bread(:,:)
        integer, intent(in) :: nlags !! Maximum temporal lag >=0
        integer, intent(in) :: time(:) !! Time IDs, one per observation; every consecutive period present
        character(len=*), optional, intent(in) :: kernel !! 'bartlett' (default) or 'uniform'
        character(len=*), optional, intent(in) :: correction !! 'none' (default), 'hac', or 'cluster'
        type(sandwich_covariance_result) :: out
        real(dp), allocatable :: grouped(:,:), meat(:,:), cross(:,:)
        integer, allocatable :: counts(:)
        integer(kind=int64) :: time_first, time_last, span
        integer :: n, k, t, lag, i, period, correction_code
        real(dp) :: weight
        logical :: bartlett, valid

        n=size(xu,1)
        k=size(xu,2)
        if (nlags<0) then
            out%message='nlags must be nonnegative'
            return
        end if
        if (size(time)/=n) then
            out%message='time must have one entry per observation'
            return
        end if
        time_first=int(minval(time),int64)
        time_last=int(maxval(time),int64)
        span=time_last-time_first+1_int64
        if (span<1_int64 .or. span>int(n,int64)) then
            out%message='Time IDs must have no missing periods'
            return
        end if
        t=int(span)
        call parse_panel_kernel(kernel,bartlett,valid)
        if (.not.valid) then
            out%message='Unknown kernel: expected bartlett or uniform'
            return
        end if
        correction_code=parse_panel_correction(correction,0)
        if (correction_code<0) then
            out%message='Unknown correction: expected hac, cluster or none'
            return
        end if
        if (correction_code/=0 .and. n<=k) then
            out%message='Finite-sample correction needs n > number of regressors'
            return
        end if
        if (correction_code==2 .and. t<2) then
            out%message='Cluster correction needs at least two distinct time periods'
            return
        end if
        allocate(grouped(t,k),counts(t),cross(k,k))
        grouped=0.0_dp
        counts=0
        do i=1,n
            period=int(int(time(i),int64)-time_first+1_int64)
            grouped(period,:)=grouped(period,:)+xu(i,:)
            counts(period)=counts(period)+1
        end do
        if (any(counts==0)) then
            out%message='Time IDs must have no missing periods'
            return
        end if
        meat=matmul(transpose(grouped),grouped)
        do lag=1,min(nlags,t-1)
            weight=1.0_dp
            if (bartlett) weight=1.0_dp-real(lag,dp)/real(nlags+1,dp)
            cross=matmul(transpose(grouped(lag+1:t,:)),grouped(1:t-lag,:))
            meat=meat+weight*(cross+transpose(cross))
        end do
        out%cov=sandwich(bread,meat)
        select case(correction_code)
        case(1)
            out%cov=out%cov*real(n,dp)/real(n-k,dp)
        case(2)
            out%cov=out%cov*cluster_factor(n,k,t)
        end select
        out%nlags=nlags
        out%n_periods=t
        out%status=0
        out%message='OK'
    end function cov_nw_groupsum_scores

    function panel_hac_covariance(scores,bread,cov_type,nlags,groups,time,kernel, &
            hac_correction,use_correction) result(out)
        !! Shared GLM panel HAC and Driscoll-Kraay sandwich on score rows.
        !! Input scores already incorporate the desired frequency convention.
        real(dp), intent(in) :: scores(:,:),bread(:,:)
        character(len=*), intent(in) :: cov_type
        integer, intent(in), optional :: nlags,groups(:),time(:)
        character(len=*), intent(in), optional :: kernel,hac_correction
        logical, intent(in), optional :: use_correction
        type(sandwich_covariance_result) :: out
        integer, allocatable :: bounds(:,:)
        integer :: n,k,i,ng
        character(len=12) :: correction
        logical :: boundary
        n=size(scores,1); k=size(scores,2)
        out%message='Panel HAC requires nonempty finite scores and a matching finite bread'
        if (n<1.or.k<1.or.size(bread,1)/=k.or.size(bread,2)/=k) return
        if (.not.all(ieee_is_finite(scores)).or..not.all(ieee_is_finite(bread))) return
        out%message='Panel HAC requires a nonnegative hac_lags'
        if (.not.present(nlags)) return
        if (nlags<0) return
        if (cov_type=='hac-panel') then
            correction='hac'
        else if (cov_type=='hac-groupsum') then
            correction='cluster'
        else
            out%message='Unknown panel HAC covariance type'; return
        end if
        if (present(use_correction)) then
            if (.not.use_correction) correction='none'
        end if
        if (present(hac_correction)) then
            out%message='Unknown hac_correction: expected none, hac or cluster'
            select case(parse_panel_correction(hac_correction,-1))
            case(0); correction='none'
            case(1); correction='hac'
            case(2); correction='cluster'
            case default; return
            end select
        end if
        if (present(groups)) then
            out%message='groups must have one entry per row'
            if (size(groups)/=n) return
        end if
        if (present(time)) then
            out%message='time must have one entry per row'
            if (size(time)/=n) return
        end if
        if (cov_type=='hac-panel') then
            out%message='Panel HAC requires stacked groups or time resets'
            if (.not.present(groups).and..not.present(time)) return
            allocate(bounds(2,n)); ng=1; bounds(1,1)=1
            do i=2,n
                if (present(groups)) then
                    boundary=groups(i)/=groups(i-1)
                else
                    boundary=time(i)<time(i-1)
                end if
                if (boundary) then
                    bounds(2,ng)=i-1; ng=ng+1; bounds(1,ng)=i
                end if
            end do
            bounds(2,ng)=n
            out=cov_nw_panel_scores(scores,bread,nlags,bounds(:,:ng),kernel,correction)
        else
            out%message='Group-sum HAC requires time labels'
            if (.not.present(time)) return
            out=cov_nw_groupsum_scores(scores,bread,nlags,time,kernel,correction)
            ! statsmodels uses time resets for inference df, but the number
            ! of distinct periods for the small-sample covariance factor.
            if (out%status==0) out%n_clusters=1+count(time(2:)<time(:n-1))
        end if
    end function panel_hac_covariance

    pure subroutine parse_panel_kernel(kernel,bartlett,valid)
        character(len=*), optional, intent(in) :: kernel !! Requested kernel
        logical, intent(out) :: bartlett !! Whether to use Bartlett weights
        logical, intent(out) :: valid !! Valid name
        bartlett=.true.
        valid=.true.
        if (.not.present(kernel)) return
        select case(trim(adjustl(kernel)))
        case('bartlett','Bartlett')
            bartlett=.true.
        case('uniform','Uniform')
            bartlett=.false.
        case default
            valid=.false.
        end select
    end subroutine parse_panel_kernel

    pure integer function parse_panel_correction(correction,default_code) result(code)
        character(len=*), optional, intent(in) :: correction !! Finite-sample adjustment name
        integer, intent(in) :: default_code !! Default: 0 none, 1 HAC, 2 cluster
        code=default_code
        if (.not.present(correction)) return
        select case(trim(adjustl(correction)))
        case('none','None','false','False')
            code=0
        case('hac','HAC')
            code=1
        case('cluster','Cluster','clu','c')
            code=2
        case default
            code=-1
        end select
    end function parse_panel_correction

    subroutine get_scores(fit,xu,bread,message)
        !! Extract OLS scores x_i*resid_i and normalized covariance (X'X)^-1.
        type(regression_results), intent(in) :: fit !! Regression result
        real(dp), allocatable, intent(out) :: xu(:,:) !! OLS score array (n,k)
        real(dp), allocatable, intent(out) :: bread(:,:) !! Inverse X'X (k,k)
        character(len=*), intent(out) :: message !! Validation message
        integer :: n, k
        real(dp) :: residual_ss

        message='Invalid OLS result'
        if (fit%status/=0) then
            message='Regression fit failed'
            return
        end if
        if (.not.allocated(fit%exog) .or. .not.allocated(fit%resid) .or. &
            .not.allocated(fit%normalized_cov_params)) then
            message='Fitted exog, residuals, and inverse XTX are required'
            return
        end if
        n=size(fit%resid)
        k=size(fit%exog,2)
        if (n<2 .or. k<1 .or. size(fit%exog,1)/=n .or. fit%nobs/=n .or. &
            size(fit%normalized_cov_params,1)/=k .or. size(fit%normalized_cov_params,2)/=k) then
            message='Inconsistent fitted regression dimensions'
            return
        end if
        if (.not.all(ieee_is_finite(fit%exog)) .or. .not.all(ieee_is_finite(fit%resid)) .or. &
            .not.all(ieee_is_finite(fit%normalized_cov_params))) then
            message='Fitted regression contains nonfinite values'
            return
        end if
        residual_ss=sum(fit%resid*fit%resid)
        if (.not.ieee_is_finite(residual_ss)) then
            message='Nonfinite residual sum of squares'
            return
        end if
        if (abs(fit%ssr-residual_ss)>1.0e-8_dp*max(1.0_dp,abs(fit%ssr),residual_ss)) then
            message='Only unweighted OLS fits are supported; WLS needs weighted scores'
            return
        end if
        bread=fit%normalized_cov_params
        xu=fit%exog*spread(fit%resid,2,k)
        message='OK'
    end subroutine get_scores

    function sandwich(bread,meat) result(v)
        !! B S B, where B is symmetric inverse information matrix.
        real(dp), intent(in) :: bread(:,:) !! Normalized coefficient covariance
        real(dp), intent(in) :: meat(:,:)  !! Cross-product of score sums
        real(dp), allocatable :: v(:,:)    !! Symmetric covariance estimate
        v=matmul(bread,matmul(meat,bread))
        v=0.5_dp*(v+transpose(v))
    end function sandwich

    pure real(dp) function cluster_factor(n,k,ng) result(f)
        integer, intent(in) :: n !! Observations
        integer, intent(in) :: k !! Regressors
        integer, intent(in) :: ng !! Clusters
        f=real(ng,dp)/real(ng-1,dp)*real(n-1,dp)/real(n-k,dp)
    end function cluster_factor

    subroutine clustered_meat(xu,group,meat,ng,group2)
        !! Group and sum score vectors in O(n log n), optionally by pairs.
        real(dp), intent(in) :: xu(:,:) !! Score matrix, (n,k)
        integer, intent(in) :: group(:) !! First group labels, n
        real(dp), allocatable, intent(out) :: meat(:,:) !! Sum of group score outer products
        integer, intent(out) :: ng !! Unique group or intersection count
        integer, optional, intent(in) :: group2(:) !! Second group labels, n
        integer, allocatable :: order(:)
        real(dp), allocatable :: gsum(:)
        integer :: n, k, j, obs, previous

        n=size(xu,1)
        k=size(xu,2)
        allocate(order(n),gsum(k),meat(k,k))
        order=[(j,j=1,n)]
        call sort_group_order(order,1,n,group,group2)
        meat=0.0_dp
        gsum=0.0_dp
        ng=0
        do j=1,n
            obs=order(j)
            if (j>1) then
                previous=order(j-1)
                if (pair_less(previous,obs,group,group2) .or. &
                    pair_less(obs,previous,group,group2)) then
                    call add_outer(meat,gsum)
                    ng=ng+1
                    gsum=0.0_dp
                end if
            end if
            gsum=gsum+xu(obs,:)
        end do
        call add_outer(meat,gsum)
        ng=ng+1
    end subroutine clustered_meat

    pure subroutine add_outer(meat,vec)
        real(dp), intent(inout) :: meat(:,:) !! Accumulated cross-product (k,k)
        real(dp), intent(in) :: vec(:)       !! Cluster score sum (k)
        integer :: i,j
        do j=1,size(vec)
            do i=1,size(vec)
                meat(i,j)=meat(i,j)+vec(i)*vec(j)
            end do
        end do
    end subroutine add_outer

    pure logical function pair_less(i,j,group,group2) result(less)
        integer, intent(in) :: i !! Observation index 1
        integer, intent(in) :: j !! Observation index 2
        integer, intent(in) :: group(:) !! First group labels
        integer, optional, intent(in) :: group2(:) !! Second group labels
        less=.false.
        if (group(i)<group(j)) then
            less=.true.
        else if (group(i)==group(j) .and. present(group2)) then
            less=group2(i)<group2(j)
        end if
    end function pair_less

    recursive subroutine sort_group_order(order,left,right,group,group2)
        !! Quicksort observation indices by one or two arbitrary integer labels.
        integer, intent(inout) :: order(:) !! Permuted observation indices
        integer, intent(in) :: left !! First index of segment
        integer, intent(in) :: right !! Last index of segment
        integer, intent(in) :: group(:) !! First group labels
        integer, optional, intent(in) :: group2(:) !! Second group labels
        integer :: i,j,pivot,tmp

        if (left>=right) return
        i=left
        j=right
        pivot=order(left+(right-left)/2)
        do
            do
                if (i>right) exit
                if (.not.pair_less(order(i),pivot,group,group2)) exit
                i=i+1
            end do
            do
                if (j<left) exit
                if (.not.pair_less(pivot,order(j),group,group2)) exit
                j=j-1
            end do
            if (i>j) exit
            tmp=order(i)
            order(i)=order(j)
            order(j)=tmp
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (left<j) call sort_group_order(order,left,j,group,group2)
        if (i<right) call sort_group_order(order,i,right,group,group2)
    end subroutine sort_group_order

end module statsmodels_sandwich_covariance
