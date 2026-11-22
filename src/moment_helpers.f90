! SPDX-License-Identifier: MIT
! Moment/cumulant conversions and covariance helpers.
! API and conventions correspond to statsmodels.stats.moment_helpers (0.14.6).
module statsmodels_moment_helpers
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: central_to_raw=1, raw_to_central=2, raw_to_cumulant=3
    integer, parameter :: cumulant_to_central=4, central_to_cumulant=5
    integer, parameter :: mvsk_to_central=6, mvsk_to_raw=7
    integer, parameter :: central_to_mvsk=8, raw_to_mvsk=9

    public :: mc2mnc, mnc2mc, mnc2cum, cum2mc, mc2cum
    public :: mvsk2mc, mvsk2mnc, mc2mvsk, mnc2mvsk
    public :: cov2corr, corr2cov, se_cov

    ! A central-moment sequence stores its mean in slot 1, not zero.
    ! Rows of matrix arguments represent moment orders; columns are datasets.
    interface mc2mnc
        module procedure mc2mnc_vector, mc2mnc_matrix
    end interface
    interface mnc2mc
        module procedure mnc2mc_vector, mnc2mc_matrix
    end interface
    interface mnc2cum
        module procedure mnc2cum_vector, mnc2cum_matrix
    end interface
    interface cum2mc
        module procedure cum2mc_vector, cum2mc_matrix
    end interface
    interface mc2cum
        module procedure mc2cum_vector, mc2cum_matrix
    end interface
    interface mvsk2mc
        module procedure mvsk2mc_vector, mvsk2mc_matrix
    end interface
    interface mvsk2mnc
        module procedure mvsk2mnc_vector, mvsk2mnc_matrix
    end interface
    interface mc2mvsk
        module procedure mc2mvsk_vector, mc2mvsk_matrix
    end interface
    interface mnc2mvsk
        module procedure mnc2mvsk_vector, mnc2mvsk_matrix
    end interface

contains

    pure function choose_real(n,k) result(coef)
        integer, intent(in) :: n        !! Nonnegative binomial upper index
        integer, intent(in) :: k        !! Binomial lower index, 0 <= k <= n
        real(dp) :: coef
        integer :: j
        coef=1.0_dp
        do j=1,min(k,n-k)
            coef=coef*real(n-j+1,dp)/real(j,dp)
        end do
    end function choose_real

    recursive subroutine transform_vector(x,mode,y,ierr,wmean)
        real(dp), intent(in) :: x(:)        !! Consecutive orders, excluding zeroth moment
        integer, intent(in) :: mode         !! Internal transformation code
        real(dp), allocatable, intent(out) :: y(:) !! Converted moments / cumulants
        integer, intent(out) :: ierr        !! 0 success, 1 invalid input or overflow
        logical, optional, intent(in) :: wmean !! Retain mean in first central slot (default true)
        real(dp), allocatable :: tmp(:), centered(:), raw(:)
        real(dp) :: mean, variance, term, mu_k, raw_k, cumulant_k, nan_value
        integer :: n, k, norder, ierr2
        logical :: keep_mean

        norder=size(x)
        nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(y(norder))
        y=nan_value
        ierr=1
        if (norder==0 .or. norder>40) return
        if (.not.all(ieee_is_finite(x))) return
        if (mode>=mvsk_to_central .and. norder/=4) return
        keep_mean=.true.
        if (present(wmean)) keep_mean=wmean

        select case(mode)
        case(central_to_raw,raw_to_central)
            mean=x(1)
            if (mode==central_to_raw) then
                y(1)=mean
            else
                y(1)=0.0_dp
                if (keep_mean) y(1)=mean
            end if
            do n=2,norder
                term=0.0_dp
                do k=0,n
                    if (k==0) then
                        raw_k=1.0_dp
                    else if (k==1 .and. mode==central_to_raw) then
                        raw_k=0.0_dp
                    else
                        raw_k=x(k)
                    end if
                    if (mode==central_to_raw) then
                        term=term+choose_real(n,k)*raw_k*mean**(n-k)
                    else
                        term=term+choose_real(n,k)*raw_k*(-mean)**(n-k)
                    end if
                end do
                y(n)=term
            end do
        case(raw_to_cumulant)
            y(1)=x(1)
            do n=2,norder
                term=x(n)
                do k=1,n-1
                    term=term-choose_real(n-1,k-1)*y(k)*x(n-k)
                end do
                y(n)=term
            end do
        case(cumulant_to_central)
            y(1)=x(1)
            do n=2,norder
                term=0.0_dp
                do k=0,n-2
                    if (k==0) then
                        mu_k=1.0_dp
                    else if (k==1) then
                        mu_k=0.0_dp
                    else
                        mu_k=y(k)
                    end if
                    term=term+choose_real(n-1,k)*x(n-k)*mu_k
                end do
                y(n)=term
            end do
        case(central_to_cumulant)
            call transform_vector(x,central_to_raw,tmp,ierr2)
            if (ierr2/=0) return
            call transform_vector(tmp,raw_to_cumulant,raw,ierr2)
            if (ierr2/=0) return
            y=raw
        case(mvsk_to_central)
            variance=x(2)
            if (variance<0.0_dp) return
            y(1)=x(1)
            y(2)=variance
            y(3)=x(3)*variance**1.5_dp
            y(4)=(x(4)+3.0_dp)*variance**2
        case(mvsk_to_raw)
            call transform_vector(x,mvsk_to_central,tmp,ierr2)
            if (ierr2/=0) return
            call transform_vector(tmp,central_to_raw,raw,ierr2)
            if (ierr2/=0) return
            y=raw
        case(central_to_mvsk)
            variance=x(2)
            if (variance<=0.0_dp) return
            y(1)=x(1)
            y(2)=variance
            y(3)=x(3)/variance**1.5_dp
            y(4)=x(4)/variance**2-3.0_dp
        case(raw_to_mvsk)
            call transform_vector(x,raw_to_central,centered,ierr2)
            if (ierr2/=0) return
            call transform_vector(centered,central_to_mvsk,tmp,ierr2)
            if (ierr2/=0) return
            y=tmp
        case default
            return
        end select
        if (.not.all(ieee_is_finite(y))) then
            y=nan_value
            return
        end if
        ierr=0
    end subroutine transform_vector

    subroutine transform_matrix(x,mode,y,ierr,wmean)
        real(dp), intent(in) :: x(:,:)    !! Shape (number of moments, number of series)
        integer, intent(in) :: mode       !! Internal transformation code
        real(dp), allocatable, intent(out) :: y(:,:) !! Converted columns
        integer, intent(out) :: ierr      !! 0 success, 1 invalid input
        logical, optional, intent(in) :: wmean !! Preserve mean as first central moment
        real(dp), allocatable :: column(:)
        integer :: j, local_status
        allocate(y(size(x,1),size(x,2)))
        y=ieee_value(0.0_dp,ieee_quiet_nan)
        ierr=1
        if (size(x,2)==0) return
        do j=1,size(x,2)
            call transform_vector(x(:,j),mode,column,local_status,wmean)
            if (local_status/=0) return
            y(:,j)=column
        end do
        ierr=0
    end subroutine transform_matrix

    function mc2mnc_vector(x,status) result(y)
        !! mc2mnc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,central_to_raw,y,ierr)
        if (present(status)) status=ierr
    end function mc2mnc_vector

    function mc2mnc_matrix(x,status) result(y)
        !! mc2mnc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,central_to_raw,y,ierr)
        if (present(status)) status=ierr
    end function mc2mnc_matrix

    function mnc2mc_vector(x,wmean,status) result(y)
        !! mnc2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        logical, optional, intent(in) :: wmean !! If false, central first moment is zero
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,raw_to_central,y,ierr,wmean)
        if (present(status)) status=ierr
    end function mnc2mc_vector

    function mnc2mc_matrix(x,wmean,status) result(y)
        !! mnc2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        logical, optional, intent(in) :: wmean !! If false, central first moment is zero
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,raw_to_central,y,ierr,wmean)
        if (present(status)) status=ierr
    end function mnc2mc_matrix

    function mnc2cum_vector(x,status) result(y)
        !! mnc2cum: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,raw_to_cumulant,y,ierr)
        if (present(status)) status=ierr
    end function mnc2cum_vector

    function mnc2cum_matrix(x,status) result(y)
        !! mnc2cum: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,raw_to_cumulant,y,ierr)
        if (present(status)) status=ierr
    end function mnc2cum_matrix

    function cum2mc_vector(x,status) result(y)
        !! cum2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,cumulant_to_central,y,ierr)
        if (present(status)) status=ierr
    end function cum2mc_vector

    function cum2mc_matrix(x,status) result(y)
        !! cum2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,cumulant_to_central,y,ierr)
        if (present(status)) status=ierr
    end function cum2mc_matrix

    function mc2cum_vector(x,status) result(y)
        !! mc2cum: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,central_to_cumulant,y,ierr)
        if (present(status)) status=ierr
    end function mc2cum_vector

    function mc2cum_matrix(x,status) result(y)
        !! mc2cum: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,central_to_cumulant,y,ierr)
        if (present(status)) status=ierr
    end function mc2cum_matrix

    function mvsk2mc_vector(x,status) result(y)
        !! mvsk2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,mvsk_to_central,y,ierr)
        if (present(status)) status=ierr
    end function mvsk2mc_vector

    function mvsk2mc_matrix(x,status) result(y)
        !! mvsk2mc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,mvsk_to_central,y,ierr)
        if (present(status)) status=ierr
    end function mvsk2mc_matrix

    function mvsk2mnc_vector(x,status) result(y)
        !! mvsk2mnc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,mvsk_to_raw,y,ierr)
        if (present(status)) status=ierr
    end function mvsk2mnc_vector

    function mvsk2mnc_matrix(x,status) result(y)
        !! mvsk2mnc: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,mvsk_to_raw,y,ierr)
        if (present(status)) status=ierr
    end function mvsk2mnc_matrix

    function mc2mvsk_vector(x,status) result(y)
        !! mc2mvsk: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,central_to_mvsk,y,ierr)
        if (present(status)) status=ierr
    end function mc2mvsk_vector

    function mc2mvsk_matrix(x,status) result(y)
        !! mc2mvsk: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,central_to_mvsk,y,ierr)
        if (present(status)) status=ierr
    end function mc2mvsk_matrix

    function mnc2mvsk_vector(x,status) result(y)
        !! mnc2mvsk: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_vector(x,raw_to_mvsk,y,ierr)
        if (present(status)) status=ierr
    end function mnc2mvsk_vector

    function mnc2mvsk_matrix(x,status) result(y)
        !! mnc2mvsk: statsmodels convention, order along the first dimension.
        real(dp), intent(in) :: x(:,:)    !! Input moment orders or MVSK values
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: y(:,:)  !! Converted moments or cumulants
        integer :: ierr
        call transform_matrix(x,raw_to_mvsk,y,ierr)
        if (present(status)) status=ierr
    end function mnc2mvsk_matrix

    function se_cov(cov,status) result(std)
        !! Standard errors, the square roots of a covariance diagonal.
        real(dp), intent(in) :: cov(:,:) !! Input covariance (k,k)
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: std(:) !! Standard deviations (k)
        integer :: i, k, ierr
        ierr=1
        k=size(cov,1)
        allocate(std(k))
        std=ieee_value(0.0_dp,ieee_quiet_nan)
        if (k>0 .and. size(cov,2)==k) then
            if (all(ieee_is_finite(cov))) then
                if (all([(cov(i,i)>=0.0_dp,i=1,k)])) then
                    do i=1,k
                        std(i)=sqrt(cov(i,i))
                    end do
                    ierr=0
                end if
            end if
        end if
        if (present(status)) status=ierr
    end function se_cov

    function cov2corr(cov,std,status) result(corr)
        !! Convert covariance to correlation; optionally return standard deviations.
        real(dp), intent(in) :: cov(:,:) !! Covariance matrix (k,k)
        real(dp), allocatable, optional, intent(out) :: std(:) !! Input standard deviations (k)
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: corr(:,:) !! Correlation matrix (k,k)
        real(dp), allocatable :: scale(:)
        integer :: k, i, j, ierr
        k=size(cov,1)
        allocate(corr(k,size(cov,2)))
        corr=ieee_value(0.0_dp,ieee_quiet_nan)
        ierr=1
        if (size(cov,2)==k .and. k>0) then
            scale=se_cov(cov,ierr)
            if (ierr==0) then
                if (all(scale>0.0_dp)) then
                    do j=1,k
                        do i=1,k
                            corr(i,j)=cov(i,j)/scale(i)/scale(j)
                        end do
                    end do
                    if (.not.all(ieee_is_finite(corr))) ierr=1
                else
                    ierr=1
                end if
            end if
        end if
        if (present(std)) then
            allocate(std(k))
            std=ieee_value(0.0_dp,ieee_quiet_nan)
            if (allocated(scale)) std=scale
        end if
        if (ierr/=0) corr=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status=ierr
    end function cov2corr

    function corr2cov(corr,std,status) result(cov)
        !! Convert correlations to covariances using supplied standard deviations.
        real(dp), intent(in) :: corr(:,:) !! Input correlation matrix (k,k)
        real(dp), intent(in) :: std(:) !! Standard deviations (k)
        integer, optional, intent(out) :: status !! 0 success, 1 invalid input
        real(dp), allocatable :: cov(:,:) !! Covariance matrix (k,k)
        integer :: k, i, j, ierr
        k=size(corr,1)
        allocate(cov(k,size(corr,2)))
        cov=ieee_value(0.0_dp,ieee_quiet_nan)
        ierr=1
        if (k>0 .and. size(corr,2)==k .and. size(std)==k) then
            if (all(ieee_is_finite(corr)) .and. all(ieee_is_finite(std))) then
                if (all(std>=0.0_dp)) then
                    do j=1,k
                        do i=1,k
                            cov(i,j)=corr(i,j)*std(i)*std(j)
                        end do
                    end do
                    if (all(ieee_is_finite(cov))) ierr=0
                end if
            end if
        end if
        if (ierr/=0) cov=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status=ierr
    end function corr2cov

end module statsmodels_moment_helpers
