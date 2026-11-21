! SPDX-License-Identifier: MIT
! Time-series design-matrix utilities corresponding to statsmodels.tsa.tsatools.
module statsmodels_tsatools
    use, intrinsic :: iso_fortran_env, only : real64
    implicit none
    private
    integer, parameter :: dp = real64

    public :: lagmat, lagmat_result, lagmat_results, lagmat2ds, add_lag, add_trend, detrend

    type :: lagmat_results
        !! Matrix of lagged observations and optional contemporaneous observations.
        real(dp), allocatable :: lags(:,:)    !! Output rows x lagged columns
        real(dp), allocatable :: leads(:,:)   !! Original columns if original='sep'
        integer :: status = 1                 !! 0=success, 1=invalid dimensions/options
        character(len=160) :: message = 'Not evaluated' !! Diagnostic message
    end type lagmat_results

    interface lagmat
        module procedure lagmat_vector, lagmat_matrix
        module procedure lagmat_vector_selected, lagmat_matrix_selected
    end interface lagmat
    interface lagmat_result
        module procedure lagmat_result_vector, lagmat_result_matrix
        module procedure lagmat_result_vector_selected, lagmat_result_matrix_selected
    end interface lagmat_result
    interface lagmat2ds
        module procedure lagmat2ds_vector, lagmat2ds_matrix
    end interface lagmat2ds
    interface add_lag
        module procedure add_lag_vector, add_lag_matrix
        module procedure add_lag_vector_position, add_lag_matrix_position
    end interface add_lag
    interface add_trend
        module procedure add_trend_vector, add_trend_matrix
    end interface add_trend
    interface detrend
        module procedure detrend_vector, detrend_matrix
    end interface detrend
contains
    function lagmat_vector(x, maxlag, trim, original, leads, status) result(y)
        real(dp), intent(in) :: x(:)                           !! Observations, length n
        integer, intent(in) :: maxlag                          !! Largest lag, 0 <= maxlag < n
        character(len=*), optional, intent(in) :: trim         !! forward/backward/both/none
        character(len=*), optional, intent(in) :: original     !! ex/in/sep
        real(dp), allocatable, optional, intent(out) :: leads(:,:) !! Original sample if original='sep'
        integer, optional, intent(out) :: status               !! 0 on success
        real(dp), allocatable :: y(:,:)                         !! Lagged data
        real(dp), allocatable :: x2(:,:)
        allocate(x2(size(x),1))
        x2(:,1) = x
        y = lagmat_matrix(x2, maxlag, trim=trim, original=original, leads=leads, status=status)
    end function lagmat_vector

    function lagmat_matrix(x, maxlag, trim, original, leads, status) result(y)
        real(dp), intent(in) :: x(:,:)                         !! (nobs,nvars), observations in rows
        integer, intent(in) :: maxlag                          !! Largest requested lag
        character(len=*), optional, intent(in) :: trim         !! forward/backward/both/none
        character(len=*), optional, intent(in) :: original     !! ex/in/sep
        real(dp), allocatable, optional, intent(out) :: leads(:,:) !! contemporaneous values for sep
        integer, optional, intent(out) :: status               !! 0=success, 1=invalid argument
        real(dp), allocatable :: y(:,:)                         !! Lagged matrix
        real(dp), allocatable :: full(:,:)
        character(len=12) :: trimming, orig
        integer :: n, v, k, first, last, offset, j, nr, ncol

        n = size(x,1)
        v = size(x,2)
        trimming = 'forward'
        orig = 'ex'
        if (present(trim)) trimming = trim
        if (present(original)) orig = original
        if (present(status)) status = 1
        allocate(y(0,0))
        if (present(leads)) allocate(leads(0,0))
        if (n < 1 .or. v < 1 .or. maxlag < 0 .or. maxlag >= n) return
        select case (trimming)
        case ('forward', 'backward', 'both', 'none')
        case default
            return
        end select
        select case (orig)
        case ('ex', 'in', 'sep')
        case default
            return
        end select
        if (trimming == 'none' .or. trimming == 'forward') then
            first = 1
        else
            first = maxlag + 1
        end if
        if (trimming == 'none' .or. trimming == 'backward') then
            last = n + maxlag
        else
            last = n
        end if
        nr = last - first + 1
        allocate(full(n+maxlag, v*(maxlag+1)))
        full = 0.0_dp
        do k = 0, maxlag
            offset = k*v
            do j = 1, v
                full(k+1:k+n, offset+j) = x(:,j)
            end do
        end do
        ncol = v*maxlag
        if (orig == 'in') ncol = v*(maxlag+1)
        deallocate(y)
        allocate(y(nr,ncol))
        if (orig == 'in') then
            y = full(first:last,:)
        else
            y = full(first:last,v+1:)
        end if
        if (orig == 'sep' .and. present(leads)) then
            deallocate(leads)
            allocate(leads(nr,v))
            leads = full(first:last,1:v)
        end if
        if (present(status)) status = 0
    end function lagmat_matrix

    function lagmat_result_vector(x, maxlag, trim, original) result(r)
        real(dp), intent(in) :: x(:)                          !! Original series
        integer, intent(in) :: maxlag                         !! Largest lag
        character(len=*), optional, intent(in) :: trim        !! Trim convention
        character(len=*), optional, intent(in) :: original    !! Original data convention
        type(lagmat_results) :: r                              !! Lagged matrix, leads, status
        r%lags = lagmat_vector(x, maxlag, trim=trim, original=original, leads=r%leads, status=r%status)
        if (r%status == 0) then
            r%message = 'OK'
        else
            r%message = 'Invalid lag, shape, trim, or original option'
        end if
    end function lagmat_result_vector

    function lagmat_result_matrix(x, maxlag, trim, original) result(r)
        real(dp), intent(in) :: x(:,:)                        !! Observations in rows
        integer, intent(in) :: maxlag                         !! Largest lag
        character(len=*), optional, intent(in) :: trim        !! Trim convention
        character(len=*), optional, intent(in) :: original    !! Original convention
        type(lagmat_results) :: r                              !! Lagged matrix, leads, status
        r%lags = lagmat_matrix(x, maxlag, trim=trim, original=original, leads=r%leads, status=r%status)
        if (r%status == 0) then
            r%message = 'OK'
        else
            r%message = 'Invalid lag, shape, trim, or original option'
        end if
    end function lagmat_result_matrix

    function lagmat_vector_selected(x, maxlag, trim, original, leads, status) result(y)
        !! Arbitrarily selected nonnegative lags, preserving the order provided.
        real(dp), intent(in) :: x(:)                            !! Observations (n)
        integer, intent(in) :: maxlag(:)                         !! Unique zero-based lag numbers; zero is omitted
        character(len=*), optional, intent(in) :: trim          !! forward/backward/both/none
        character(len=*), optional, intent(in) :: original      !! ex/in/sep
        real(dp), allocatable, optional, intent(out) :: leads(:,:) !! Contemporaneous series for sep
        integer, optional, intent(out) :: status                !! 0 if successful
        real(dp), allocatable :: y(:,:)                          !! Output matrix
        real(dp), allocatable :: x2(:,:)

        allocate(x2(size(x),1))
        x2(:,1) = x
        y = lagmat_matrix_selected(x2, maxlag, trim=trim, original=original, leads=leads, status=status)
    end function lagmat_vector_selected

    function lagmat_matrix_selected(x, maxlag, trim, original, leads, status) result(y)
        !! New statsmodels lagmat iterable API, without using a dense intermediate lag matrix.
        real(dp), intent(in) :: x(:,:)                          !! Observations (nobs,nvars)
        integer, intent(in) :: maxlag(:)                        !! Unique nonnegative lag indices in output order
        character(len=*), optional, intent(in) :: trim         !! forward/backward/both/none
        character(len=*), optional, intent(in) :: original     !! ex/in/sep
        real(dp), allocatable, optional, intent(out) :: leads(:,:) !! Unlagged values, when original='sep'
        integer, optional, intent(out) :: status               !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                        !! Requested lagged columns
        integer, allocatable :: selected(:)
        real(dp), allocatable :: full(:,:)
        character(len=12) :: trimming, orig
        integer :: n, v, i, lag, largest, first, last, nrow, ncol

        n = size(x,1)
        v = size(x,2)
        trimming = 'forward'
        orig = 'ex'
        if (present(trim)) trimming = trim
        if (present(original)) orig = original
        if (present(status)) status = 1
        allocate(y(0,0))
        if (present(leads)) allocate(leads(0,0))
        if (n < 1 .or. v < 1) return
        select case (trimming)
        case ('forward', 'backward', 'both', 'none')
        case default
            return
        end select
        select case (orig)
        case ('ex', 'in', 'sep')
        case default
            return
        end select
        if (any(maxlag < 0)) return
        do i = 2, size(maxlag)
            if (any(maxlag(:i-1) == maxlag(i))) return
        end do
        largest = 0
        if (size(maxlag) > 0) largest = maxval(maxlag)
        if (largest >= n) return
        selected = pack(maxlag, maxlag > 0)  ! The requested zero lag is represented by 'original'.

        if (trimming == 'none' .or. trimming == 'forward') then
            first = 1
        else
            first = largest + 1
        end if
        if (trimming == 'none' .or. trimming == 'backward') then
            last = n + largest
        else
            last = n
        end if
        nrow = last - first + 1
        ncol = v*size(selected)
        if (orig == 'in') ncol = ncol + v
        allocate(full(n+largest,v*(size(selected)+1)))
        full = 0.0_dp
        full(1:n,1:v) = x
        do i = 1,size(selected)
            lag = selected(i)
            full(lag+1:lag+n,i*v+1:(i+1)*v) = x
        end do
        deallocate(y)
        allocate(y(nrow,ncol))
        if (orig == 'in') then
            y = full(first:last,:)
        else
            y = full(first:last,v+1:)
        end if
        if (orig == 'sep' .and. present(leads)) then
            deallocate(leads)
            allocate(leads(nrow,v))
            leads = full(first:last,1:v)
        end if
        if (present(status)) status = 0
    end function lagmat_matrix_selected

    function lagmat_result_vector_selected(x, maxlag, trim, original) result(r)
        real(dp), intent(in) :: x(:)                          !! Original observations
        integer, intent(in) :: maxlag(:)                      !! Requested unique lags
        character(len=*), optional, intent(in) :: trim        !! Trim convention
        character(len=*), optional, intent(in) :: original    !! Treatment of lag zero
        type(lagmat_results) :: r                              !! Result and diagnostics
        r%lags = lagmat_vector_selected(x, maxlag, trim=trim, original=original, leads=r%leads, status=r%status)
        if (r%status == 0) then
            r%message = 'OK'
        else
            r%message = 'Invalid selected lags, shape, trim, or original option'
        end if
    end function lagmat_result_vector_selected

    function lagmat_result_matrix_selected(x, maxlag, trim, original) result(r)
        real(dp), intent(in) :: x(:,:)                        !! Observations in rows
        integer, intent(in) :: maxlag(:)                      !! Requested unique lags
        character(len=*), optional, intent(in) :: trim        !! Trim convention
        character(len=*), optional, intent(in) :: original    !! Treatment of lag zero
        type(lagmat_results) :: r                              !! Result and diagnostics
        r%lags = lagmat_matrix_selected(x, maxlag, trim=trim, original=original, leads=r%leads, status=r%status)
        if (r%status == 0) then
            r%message = 'OK'
        else
            r%message = 'Invalid selected lags, shape, trim, or original option'
        end if
    end function lagmat_result_matrix_selected

    function add_lag_vector(x, col, lags, drop, insert, status) result(y)
        !! statsmodels add_lag, with a logical insertion policy.
        real(dp), intent(in) :: x(:)                         !! One series
        integer, optional, intent(in) :: col                  !! Python zero-based column, normally 0
        integer, optional, intent(in) :: lags                 !! Number of lags, default 1
        logical, optional, intent(in) :: drop                 !! Omit contemporaneous selected column
        logical, optional, intent(in) :: insert               !! True=after column, False=append
        integer, optional, intent(out) :: status              !! 0=success
        real(dp), allocatable :: y(:,:)                       !! Observations and inserted lags
        real(dp), allocatable :: x2(:,:)
        allocate(x2(size(x),1))
        x2(:,1) = x
        y = add_lag_matrix(x2, col=col, lags=lags, drop=drop, insert=insert, status=status)
    end function add_lag_vector

    function add_lag_matrix(x, col, lags, drop, insert, status) result(y)
        real(dp), intent(in) :: x(:,:)                       !! nobs x nvars
        integer, optional, intent(in) :: col                  !! Selected column, Python zero-based
        integer, optional, intent(in) :: lags                 !! Number of lags
        logical, optional, intent(in) :: drop                 !! Remove selected contemporaneous series
        logical, optional, intent(in) :: insert               !! True=after selected column
        integer, optional, intent(out) :: status              !! 0=success
        real(dp), allocatable :: y(:,:)                       !! Lagged augmented matrix
        integer :: c, v, ins
        logical :: after
        v = size(x,2)
        c = 0
        if (present(col)) c = col
        if (c < 0) c = c + v
        after = .true.
        if (present(insert)) after = insert
        ins = v
        if (after) ins = c + 1
        y = add_lag_core(x, col=col, lags=lags, drop=drop, insert_position=ins, status=status)
    end function add_lag_matrix

    function add_lag_vector_position(x, col, lags, drop, insert, status) result(y)
        !! Integer insertion position is zero-based, matching Python statsmodels.
        real(dp), intent(in) :: x(:)                         !! One series
        integer, optional, intent(in) :: col                  !! Selected column
        integer, optional, intent(in) :: lags                 !! Number of lags
        logical, optional, intent(in) :: drop                 !! Whether to drop original
        integer, intent(in) :: insert                         !! Required integer insertion index
        integer, optional, intent(out) :: status              !! 0=success
        real(dp), allocatable :: y(:,:)                       !! Lag-augmented series
        real(dp), allocatable :: x2(:,:)
        allocate(x2(size(x),1))
        x2(:,1) = x
        y = add_lag_matrix_position(x2, col=col, lags=lags, drop=drop, insert=insert, status=status)
    end function add_lag_vector_position

    function add_lag_matrix_position(x, col, lags, drop, insert, status) result(y)
        real(dp), intent(in) :: x(:,:)                       !! Input observations (nobs,nvars)
        integer, optional, intent(in) :: col                  !! Selected zero-based column
        integer, optional, intent(in) :: lags                 !! Number of lags
        logical, optional, intent(in) :: drop                 !! Omit original column
        integer, intent(in) :: insert                         !! Insertion index, Python zero-based
        integer, optional, intent(out) :: status              !! 0=success
        real(dp), allocatable :: y(:,:)                       !! Augmented design matrix
        integer :: ins
        ins = insert
        if (ins < 0) ins = size(x,2) + ins + 1
        ins = min(ins,size(x,2))
        y = add_lag_core(x, col=col, lags=lags, drop=drop, insert_position=ins, status=status)
    end function add_lag_matrix_position

    function add_lag_core(x, col, lags, drop, insert_position, status) result(y)
        !! Build data columns and inserted lag blocks without temporary zero-padding.
        real(dp), intent(in) :: x(:,:)                       !! Input observations (nobs,nvars)
        integer, optional, intent(in) :: col                  !! Python zero-based index
        integer, optional, intent(in) :: lags                 !! Number of requested lag columns
        logical, optional, intent(in) :: drop                 !! Drop contemporaneous selected variable
        integer, intent(in) :: insert_position                !! Nonnegative zero-based insertion boundary
        integer, optional, intent(out) :: status              !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! nobs-lags rows
        integer :: n, v, c, nl, j, k, outcol, ncol
        logical :: remove_original
        n = size(x,1)
        v = size(x,2)
        c = 0
        nl = 1
        remove_original = .false.
        if (present(col)) c = col
        if (present(lags)) nl = lags
        if (present(drop)) remove_original = drop
        if (c < 0) c = c + v
        if (present(status)) status = 1
        allocate(y(0,0))
        if (n < 1 .or. v < 1 .or. nl < 0 .or. nl >= n) return
        if (c < 0 .or. c >= v) return
        if (insert_position < 0 .or. insert_position > v) return
        ncol = v + nl
        if (remove_original) ncol = ncol - 1
        deallocate(y)
        allocate(y(n-nl,ncol))
        outcol = 0
        do j = 0,v
            if (j == insert_position) then
                do k = 1,nl
                    outcol = outcol + 1
                    y(:,outcol) = x(nl+1-k:n-k,c+1)
                end do
            end if
            if (j == v) cycle
            if (remove_original .and. j == c) cycle
            outcol = outcol + 1
            y(:,outcol) = x(nl+1:n,j+1)
        end do
        if (present(status)) status = 0
    end function add_lag_core

    function lagmat2ds_vector(x, maxlag0, maxlagex, dropex, trim, status) result(y)
        real(dp), intent(in) :: x(:)                         !! Observations for the first variable
        integer, intent(in) :: maxlag0                      !! Largest lag for the first variable
        integer, optional, intent(in) :: maxlagex           !! Largest lag for other variables
        integer, optional, intent(in) :: dropex             !! First included lag for other variables
        character(len=*), optional, intent(in) :: trim      !! forward/backward/both/none
        integer, optional, intent(out) :: status             !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! (rows,lagged columns)
        real(dp), allocatable :: x2(:,:)
        allocate(x2(size(x),1))
        x2(:,1) = x
        y = lagmat2ds_matrix(x2, maxlag0, maxlagex=maxlagex, dropex=dropex, trim=trim, status=status)
    end function lagmat2ds_vector

    function lagmat2ds_matrix(x, maxlag0, maxlagex, dropex, trim, status) result(y)
        real(dp), intent(in) :: x(:,:)                       !! (nobs,nvars)
        integer, intent(in) :: maxlag0                      !! Largest lag for variable 1
        integer, optional, intent(in) :: maxlagex           !! Largest lag for remaining variables
        integer, optional, intent(in) :: dropex             !! First lag of remaining variables
        character(len=*), optional, intent(in) :: trim      !! Trim convention
        integer, optional, intent(out) :: status             !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! columns grouped by variable
        real(dp), allocatable :: all_lags(:,:)
        integer :: n, v, mex, drop, maxlag, s, i, j, k, cols, pos
        character(len=12) :: trimming

        n = size(x,1)
        v = size(x,2)
        mex = maxlag0
        if (present(maxlagex)) mex = maxlagex
        drop = 0
        if (present(dropex)) drop = dropex
        trimming = 'forward'
        if (present(trim)) trimming = trim
        if (present(status)) status = 1
        allocate(y(0,0))
        maxlag = max(maxlag0,mex)
        if (n < 1 .or. v < 1 .or. maxlag0 < 0 .or. mex < 0 .or. drop < 0) return
        if (maxlag >= n) return
        all_lags = lagmat_matrix(x, maxlag, trim=trimming, original='in', status=s)
        if (s /= 0) return
        cols = maxlag0 + 1 + (v-1)*max(0,mex-drop+1)
        deallocate(y)
        allocate(y(size(all_lags,1),cols))
        pos = 0
        do k = 0, maxlag0
            pos = pos+1
            y(:,pos) = all_lags(:, k*v+1)
        end do
        do j = 2,v
            do k = drop,mex
                pos = pos+1
                y(:,pos) = all_lags(:, k*v+j)
            end do
        end do
        if (present(status)) status = 0
    end function lagmat2ds_matrix

    function add_trend_vector(x, trend, prepend, has_constant, status) result(y)
        real(dp), intent(in) :: x(:)                         !! Sample vector
        character(len=*), optional, intent(in) :: trend      !! n/c/t/ct/ctt
        logical, optional, intent(in) :: prepend              !! Prepend deterministic terms
        character(len=*), optional, intent(in) :: has_constant !! skip/raise/add
        integer, optional, intent(out) :: status             !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! Data with trend columns
        real(dp), allocatable :: x2(:,:)
        allocate(x2(size(x),1))
        x2(:,1) = x
        y = add_trend_matrix(x2, trend=trend, prepend=prepend, has_constant=has_constant, status=status)
    end function add_trend_vector

    function add_trend_matrix(x, trend, prepend, has_constant, status) result(y)
        real(dp), intent(in) :: x(:,:)                       !! Original (nobs,nvar) data
        character(len=*), optional, intent(in) :: trend      !! n, c, t, ct, ctt
        logical, optional, intent(in) :: prepend              !! True: deterministic terms first
        character(len=*), optional, intent(in) :: has_constant !! skip/raise/add policy
        integer, optional, intent(out) :: status             !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! Augmented data
        real(dp), allocatable :: terms(:,:)
        character(len=12) :: tr, policy
        logical :: first, incl_const, skip_const, already_const
        integer :: n, v, p, i, j, k

        tr = 'c'
        policy = 'skip'
        first = .false.
        if (present(trend)) tr = trend
        if (present(prepend)) first = prepend
        if (present(has_constant)) policy = has_constant
        if (present(status)) status = 1
        allocate(y(0,0))
        n = size(x,1)
        v = size(x,2)
        if (n < 1 .or. v < 1) return
        select case(tr)
        case ('n','c','t','ct','ctt')
        case default
            return
        end select
        select case(policy)
        case ('add','skip','raise')
        case default
            return
        end select
        if (tr == 'n') then
            y = x
            if (present(status)) status=0
            return
        end if
        incl_const = (tr == 'c' .or. tr == 'ct' .or. tr == 'ctt')
        already_const = .false.
        if (incl_const) then
            do j = 1,v
                if (all(x(:,j) == x(1,j)) .and. x(1,j) /= 0.0_dp) already_const = .true.
            end do
            if (already_const .and. policy == 'raise') return
        end if
        skip_const = incl_const .and. already_const .and. policy == 'skip'
        p = 0
        if (incl_const .and. .not. skip_const) p = p+1
        if (tr == 't' .or. tr == 'ct' .or. tr == 'ctt') p = p+1
        if (tr == 'ctt') p = p+1
        allocate(terms(n,p))
        k = 0
        if (incl_const .and. .not. skip_const) then
            k=k+1
            terms(:,k) = 1.0_dp
        end if
        if (tr == 't' .or. tr == 'ct' .or. tr == 'ctt') then
            k=k+1
            terms(:,k) = [(real(i,dp),i=1,n)]
        end if
        if (tr == 'ctt') then
            k=k+1
            terms(:,k) = [(real(i,dp)**2,i=1,n)]
        end if
        deallocate(y)
        allocate(y(n,v+p))
        if (first) then
            y(:,1:p) = terms
            y(:,p+1:) = x
        else
            y(:,1:v) = x
            y(:,v+1:) = terms
        end if
        if (present(status)) status=0
    end function add_trend_matrix

    function detrend_vector(x, order, status) result(y)
        real(dp), intent(in) :: x(:)                         !! Sample series
        integer, optional, intent(in) :: order                !! Polynomial degree, default 1
        integer, optional, intent(out) :: status             !! 0=success
        real(dp), allocatable :: y(:)                         !! Detrended values
        real(dp), allocatable :: x2(:,:), z(:,:)
        integer :: s
        allocate(x2(size(x),1))
        x2(:,1)=x
        z = detrend_matrix(x2, order=order, axis=0, status=s)
        y = z(:,1)
        if (present(status)) status=s
    end function detrend_vector

    function detrend_matrix(x, order, axis, status) result(y)
        real(dp), intent(in) :: x(:,:)                       !! Input matrix
        integer, optional, intent(in) :: order                !! Polynomial degree, default 1
        integer, optional, intent(in) :: axis                 !! Python axis: 0=rows, 1=columns
        integer, optional, intent(out) :: status             !! 0=success, 1=invalid
        real(dp), allocatable :: y(:,:)                       !! Residuals after polynomial projection
        real(dp), allocatable :: z(:,:)
        integer :: ord, ax, s
        ord = 1
        ax = 0
        if (present(order)) ord=order
        if (present(axis)) ax=axis
        if (present(status)) status=1
        allocate(y(0,0))
        if (size(x,1) < 1 .or. size(x,2) < 1 .or. ord < 0 .or. (ax /= 0 .and. ax /= 1)) return
        if (ax == 0) then
            z = x
            call residualize_polynomial(z, ord)
            y = z
        else
            z = transpose(x)
            call residualize_polynomial(z, ord)
            y = transpose(z)
        end if
        if (present(status)) status=0
    end function detrend_matrix

    subroutine residualize_polynomial(y, degree)
        !! Residualize columns against the polynomial basis using reorthogonalized QR.
        real(dp), intent(inout) :: y(:,:)                     !! Values to detrend (rows = observations)
        integer, intent(in) :: degree                        !! Polynomial order >= 0
        real(dp), allocatable :: q(:,:), a(:)
        real(dp) :: normq, projection, t
        integer :: n, d, i, k, j, r

        n = size(y,1)
        if (degree >= n-1) then
            y = 0.0_dp
            return
        end if
        allocate(q(n,degree+1),a(n))
        do k = 0,degree
            do i = 1,n
                if (n > 1) then
                    t = (2.0_dp*real(i-1,dp))/real(n-1,dp)-1.0_dp
                else
                    t = 0.0_dp
                end if
                a(i) = t**k
            end do
            do r=1,2
                do j=1,k
                    projection = dot_product(q(:,j),a)
                    a = a - projection*q(:,j)
                end do
            end do
            normq = sqrt(dot_product(a,a))
            if (normq <= 32.0_dp*epsilon(normq)) cycle
            q(:,k+1) = a/normq
        end do
        do k=1,degree+1
            do j=1,size(y,2)
                projection=dot_product(q(:,k),y(:,j))
                y(:,j)=y(:,j)-projection*q(:,k)
            end do
        end do
    end subroutine residualize_polynomial
end module statsmodels_tsatools
