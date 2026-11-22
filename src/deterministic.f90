! SPDX-License-Identifier: MIT
! Integer-index deterministic regressors from statsmodels.tsa.deterministic.
! All observation positions are one-based, following Fortran convention.
module statsmodels_deterministic
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: deterministic_terms_result, deterministic_process_model
    public :: time_trend, seasonality, fourier_terms, deterministic_process

    type :: deterministic_terms_result
        real(dp), allocatable :: values(:,:)         !! nobs by nterms design matrix.
        character(len=48), allocatable :: names(:)   !! Column names in statsmodels order.
        integer :: status = 1                        !! Zero for success.
        character(len=160) :: message = 'Invalid deterministic specification'
    end type deterministic_terms_result

    type :: deterministic_process_model
        integer :: nobs = 0                         !! Length of original sample.
        real(dp) :: period = 0.0_dp                  !! Seasonal/Fourier period.
        integer :: order = 0                        !! Highest polynomial trend degree.
        integer :: fourier_order = 0                !! Number of harmonic pairs.
        integer :: initial_period = 1               !! First seasonal category, one-based.
        logical :: constant = .false.               !! Include intercept.
        logical :: seasonal = .false.               !! Include seasonal indicators.
        logical :: drop = .false.                   !! Remove linearly dependent regressors.
        integer, allocatable :: retained(:)         !! Stable columns retained by model.
        integer :: status = 1                       !! Zero for success.
        character(len=160) :: message = 'Invalid deterministic process'
    contains
        procedure :: in_sample => deterministic_in_sample
        procedure :: out_of_sample => deterministic_out_of_sample
        procedure :: range => deterministic_range
    end type deterministic_process_model

contains

    function time_trend(nobs, order, constant, first) result(out)
        !! Generate polynomial time regressors, starting at first (default 1).
        integer, intent(in) :: nobs                 !! Number of rows, nonnegative.
        integer, intent(in), optional :: order      !! Highest power of time, default 0.
        logical, intent(in), optional :: constant   !! Whether to include intercept, default true.
        integer, intent(in), optional :: first      !! One-based first time position, default 1.
        type(deterministic_terms_result) :: out
        integer :: i, j, k, deg, start, m
        logical :: with_const
        with_const=.true.
        if (present(constant)) with_const=constant
        deg=0
        if (present(order)) deg=order
        start=1
        if (present(first)) start=first
        if (nobs<0 .or. deg<0 .or. start<1 .or. deg>12) then
            out%message='nobs >= 0, 0 <= order <= 12, and first >= 1 required'
            return
        end if
        m=deg
        if (with_const) m=m+1
        allocate(out%values(nobs,m),out%names(m))
        out%names=''
        k=0
        if (with_const) then
            k=k+1
            out%names(k)='const'
            out%values(:,k)=1.0_dp
        end if
        do j=1,deg
            k=k+1
            select case(j)
            case(1); out%names(k)='trend'
            case(2); out%names(k)='trend_squared'
            case(3); out%names(k)='trend_cubed'
            case default
                write(out%names(k),'(a,i0)') 'trend^',j
            end select
            out%values(:,k)=[(real(start+i-1,dp)**j,i=1,nobs)]
        end do
        out%status=0
        out%message='OK'
    end function time_trend

    function seasonality(nobs, period, initial_period, first) result(out)
        !! Full one-hot seasonal indicators (Seasonality class conventions).
        integer, intent(in) :: nobs                 !! Number of rows, >= 0.
        integer, intent(in) :: period               !! Integral period >= 2.
        integer, intent(in), optional :: initial_period !! Initial category in 1:period.
        integer, intent(in), optional :: first      !! First one-based observation index.
        type(deterministic_terms_result) :: out
        integer :: start,offset,j,cat,i
        start=1; offset=1
        if (present(initial_period)) offset=initial_period
        if (present(first)) start=first
        if (nobs<0 .or. period<2 .or. period>10000 .or. offset<1 .or. &
            offset>period .or. start<1) then
            out%message='Invalid seasonal length, period, phase, or first observation'
            return
        end if
        allocate(out%values(nobs,period),out%names(period))
        out%values=0.0_dp
        do j=1,period
            write(out%names(j),'(a,i0,a,i0,a)') 's(',j,',',period,')'
        end do
        do i=1,nobs
            cat=modulo(start+i+offset-3,period)+1
            out%values(i,cat)=1.0_dp
        end do
        out%status=0
        out%message='OK'
    end function seasonality

    function fourier_terms(nobs, period, order, first) result(out)
        !! Fourier harmonics sin/cos(2*pi*k*(t-1)/period), k=1,...,order.
        integer, intent(in) :: nobs                 !! Number of rows, >=0.
        real(dp), intent(in) :: period               !! Frequency period, strictly positive.
        integer, intent(in) :: order                !! Number of harmonics, 0 <= 2*order <= period.
        integer, intent(in), optional :: first      !! First one-based observation index.
        type(deterministic_terms_result) :: out
        integer :: start,j,i
        real(dp) :: phi
        character(len=32) :: pstring
        start=1
        if (present(first)) start=first
        if (nobs<0 .or. start<1 .or. order<0 .or. .not.ieee_is_finite(period)) then
            out%message='Invalid Fourier rows, origin, order or period'
            return
        end if
        if (period<=0.0_dp .or. real(2*order,dp)>period) then
            out%message='Fourier period must be positive and 2*order <= period'
            return
        end if
        allocate(out%values(nobs,2*order),out%names(2*order))
        pstring=period_label(period)
        do j=1,order
            write(out%names(2*j-1),'(a,i0,a,a,a)') 'sin(',j,',',trim(pstring),')'
            write(out%names(2*j),'(a,i0,a,a,a)') 'cos(',j,',',trim(pstring),')'
            do i=1,nobs
                phi=2.0_dp*pi*real(j,dp)*(real(start+i-2,dp)/period)
                out%values(i,2*j-1)=sin(phi)
                out%values(i,2*j)=cos(phi)
            end do
        end do
        out%status=0
        out%message='OK'
    end function fourier_terms

    function deterministic_process(nobs, period, constant, order, seasonal, fourier, drop, initial_period) result(model)
        !! Build reusable deterministic terms, with optional rank reduction.
        integer, intent(in) :: nobs                 !! In-sample number of observations, >= 1.
        real(dp), intent(in), optional :: period     !! Seasonal/Fourier period.
        logical, intent(in), optional :: constant   !! Include intercept, default false.
        integer, intent(in), optional :: order      !! Time polynomial degree, default 0.
        logical, intent(in), optional :: seasonal   !! Include seasonal dummies, default false.
        integer, intent(in), optional :: fourier    !! Fourier harmonic order, default 0.
        logical, intent(in), optional :: drop       !! Drop dependent columns, default false.
        integer, intent(in), optional :: initial_period !! Seasonal start category, default 1.
        type(deterministic_process_model) :: model
        type(deterministic_terms_result) :: x
        logical, allocatable :: keep(:)
        integer :: i,j,cols,rank
        real(dp), allocatable :: q(:,:),v(:)
        real(dp) :: tol,scale,rv
        model%nobs=nobs
        if (present(period)) model%period=period
        if (present(constant)) model%constant=constant
        if (present(order)) model%order=order
        if (present(seasonal)) model%seasonal=seasonal
        if (present(fourier)) model%fourier_order=fourier
        if (present(drop)) model%drop=drop
        if (present(initial_period)) model%initial_period=initial_period
        if (nobs<1 .or. model%order<0 .or. model%order>12 .or. model%fourier_order<0) then
            model%message='Invalid number of observations or polynomial/Fourier order'
            return
        end if
        if (model%seasonal .and. model%fourier_order>0) then
            model%message='seasonal and Fourier cannot both be constructor terms'
            return
        end if
        if (model%seasonal) then
            if (.not.ieee_is_finite(model%period)) then
                model%message='Finite seasonal period required'
                return
            end if
            if (model%period<2.0_dp .or. model%period>10000.0_dp .or. &
                model%period/=real(nint(model%period),dp)) then
                model%message='Seasonal period must be an integer >= 2'
                return
            end if
            if (model%initial_period<1 .or. model%initial_period>nint(model%period)) then
                model%message='Invalid initial seasonal period'
                return
            end if
        end if
        if (model%fourier_order>0) then
            if (.not.ieee_is_finite(model%period)) then
                model%message='Finite Fourier period required'
                return
            end if
            if (model%period<=0.0_dp .or. 2*real(model%fourier_order,dp)>model%period) then
                model%message='Fourier requires 2*order <= period'
                return
            end if
        end if
        x=raw_process(model,1,nobs)
        if (x%status/=0) then
            model%message=x%message
            return
        end if
        cols=size(x%values,2)
        allocate(keep(cols))
        keep=.true.
        if (model%drop .and. cols>0) then
            ! Modified Gram-Schmidt, retaining the leftmost linearly independent columns.
            ! Avoids the BLAS/LAPACK dependency and selects columns in source order.
            allocate(q(nobs,cols),v(nobs))
            q=0.0_dp
            scale=0.0_dp
            do j=1,cols
                scale=max(scale,sqrt(sum(x%values(:,j)**2)))
            end do
            tol=1.0e-11_dp*max(1.0_dp,scale)
            rank=0
            do j=1,cols
                v=x%values(:,j)
                do i=1,rank
                    rv=sum(q(:,i)*v)
                    v=v-rv*q(:,i)
                end do
                ! Second pass for stability of polynomial trend columns.
                do i=1,rank
                    rv=sum(q(:,i)*v)
                    v=v-rv*q(:,i)
                end do
                rv=sqrt(sum(v**2))
                if (rv>tol) then
                    rank=rank+1
                    q(:,rank)=v/rv
                else
                    keep(j)=.false.
                end if
            end do
        end if
        ! With nobs=1 or degenerate designs, statsmodels removes zero columns and
        ! all but the first constant column before optional rank dropping.
        do j=1,cols
            if (all(x%values(:,j)==0.0_dp)) keep(j)=.false.
        end do
        allocate(model%retained(count(keep)))
        model%retained=pack([(i,i=1,cols)],keep)
        model%status=0
        model%message='OK'
    end function deterministic_process

    function deterministic_in_sample(self) result(out)
        class(deterministic_process_model), intent(in) :: self  !! Configured deterministic process.
        type(deterministic_terms_result) :: out
        out=selected_process(self,1,self%nobs)
    end function deterministic_in_sample

    function deterministic_out_of_sample(self,steps) result(out)
        class(deterministic_process_model), intent(in) :: self !! Configured deterministic process.
        integer, intent(in) :: steps                !! Number of forecast observations, >= 0.
        type(deterministic_terms_result) :: out
        if (steps<0) then
            out%message='steps must be nonnegative'
            return
        end if
        out=selected_process(self,self%nobs+1,steps)
    end function deterministic_out_of_sample

    function deterministic_range(self,first,last) result(out)
        class(deterministic_process_model), intent(in) :: self !! Configured deterministic process.
        integer, intent(in) :: first                !! One-based first observation, inclusive.
        integer, intent(in) :: last                 !! One-based last observation, inclusive.
        type(deterministic_terms_result) :: out
        if (first<1 .or. last<first) then
            out%message='range requires 1 <= first <= last'
            return
        end if
        out=selected_process(self,first,last-first+1)
    end function deterministic_range

    function selected_process(model,first,nrows) result(out)
        class(deterministic_process_model), intent(in) :: model
        integer, intent(in) :: first
        integer, intent(in) :: nrows
        type(deterministic_terms_result) :: out
        type(deterministic_terms_result) :: raw
        if (model%status/=0 .or. .not.allocated(model%retained)) then
            out%message='The deterministic process is not configured'
            return
        end if
        raw=raw_process(model,first,nrows)
        if (raw%status/=0) then
            out%message=raw%message
            return
        end if
        allocate(out%values(nrows,size(model%retained)),out%names(size(model%retained)))
        out%values=raw%values(:,model%retained)
        out%names=raw%names(model%retained)
        out%status=0
        out%message='OK'
    end function selected_process

    function raw_process(model,first,nrows) result(out)
        class(deterministic_process_model), intent(in) :: model
        integer, intent(in) :: first
        integer, intent(in) :: nrows
        type(deterministic_terms_result) :: out,trend,season,fourier
        integer :: ncol,k,m
        trend=time_trend(nrows,model%order,model%constant,first)
        if (trend%status/=0) then
            out%message=trend%message
            return
        end if
        ncol=size(trend%values,2)
        if (model%seasonal) then
            season=seasonality(nrows,nint(model%period),model%initial_period,first)
            if (season%status/=0) then
                out%message=season%message
                return
            end if
            m=size(season%values,2)
            if (model%constant) m=m-1
            ncol=ncol+m
        else if (model%fourier_order>0) then
            fourier=fourier_terms(nrows,model%period,model%fourier_order,first)
            if (fourier%status/=0) then
                out%message=fourier%message
                return
            end if
            ncol=ncol+size(fourier%values,2)
        end if
        allocate(out%values(nrows,ncol),out%names(ncol))
        k=size(trend%values,2)
        out%values(:,1:k)=trend%values
        out%names(1:k)=trend%names
        if (model%seasonal) then
            m=size(season%values,2)
            if (model%constant) then
                out%values(:,k+1:ncol)=season%values(:,2:m)
                out%names(k+1:ncol)=season%names(2:m)
            else
                out%values(:,k+1:ncol)=season%values
                out%names(k+1:ncol)=season%names
            end if
        else if (model%fourier_order>0) then
            out%values(:,k+1:ncol)=fourier%values
            out%names(k+1:ncol)=fourier%names
        end if
        out%status=0
        out%message='OK'
    end function raw_process

    function period_label(period) result(s)
        real(dp), intent(in) :: period
        character(len=32) :: s
        character(len=32) :: tmp
        integer :: k
        if (period<real(huge(1),dp) .and. period==real(nint(period),dp)) then
            write(s,'(i0)') nint(period)
        else
            write(tmp,'(f24.8)') period
            s=trim(adjustl(tmp))
            k=len_trim(s)
            do while (k>1)
                if (s(k:k)/='0') exit
                s(k:k)=' '
                k=k-1
            end do
            if (s(k:k)=='.') s(k:k)=' '
        end if
    end function period_label
end module statsmodels_deterministic
