! SPDX-License-Identifier: MIT
! Modified proportional first-difference Denton temporal disaggregation.
! Independent Fortran implementation of statsmodels.tsa.interp.denton.dentonm.
! The constrained quadratic program is reduced to an SPD banded system;
! the standard input frequencies use bandwidth two (monthly) or three (quarterly).
module statsmodels_denton
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: dentonm, denton_results, denton_results_matrix

    type :: denton_results
        real(dp), allocatable :: adjusted(:)   !! benchmark-consistent high-frequency series
        real(dp) :: max_benchmark_error = 0.0_dp !! max |sum(high frequency)-benchmark|
        real(dp) :: penalty = 0.0_dp           !! sum of squared successive proportion differences
        integer :: status = 1                 !! 0 means success
        character(len=160) :: message = 'Not computed'
    end type denton_results

    type :: denton_results_matrix
        real(dp), allocatable :: adjusted(:,:)  !! observations x independent series
        real(dp), allocatable :: max_benchmark_error(:) !! one error per series
        real(dp), allocatable :: penalty(:)     !! one penalty per series
        integer :: status = 1
        character(len=160) :: message = 'Not computed'
    end type denton_results_matrix

    interface dentonm
        module procedure dentonm_series
        module procedure dentonm_matrix
    end interface dentonm

contains

    subroutine denton_stride(freq, k, stride, status, message)
        character(len=*), intent(in), optional :: freq  !! 'aq', 'qm', or 'other'
        integer, intent(in), optional :: k               !! required for freq='other'; observations per benchmark
        integer, intent(out) :: stride                   !! determined observations per benchmark
        integer, intent(out) :: status                   !! 0 on success
        character(len=*), intent(out) :: message         !! failure explanation
        character(len=:), allocatable :: frequency
        integer :: j, letter

        stride = 0
        status = 1
        message = 'Invalid frequency'
        frequency = 'aq'
        if (present(freq)) frequency = trim(adjustl(freq))
        do j = 1,len(frequency)
            letter = iachar(frequency(j:j))
            if (letter >= iachar('A') .and. letter <= iachar('Z')) frequency(j:j) = achar(letter+32)
        end do
        select case (frequency)
        case ('aq')
            stride = 4
        case ('qm')
            stride = 3
        case ('other')
            message = 'freq="other" requires a positive k'
            if (.not. present(k)) return
            stride = k
        case default
            return
        end select
        if (stride <= 0) then
            message = 'The number of high-frequency observations per benchmark must be positive'
            return
        end if
        status = 0
        message = 'OK'
    end subroutine denton_stride

    subroutine ratio_representation(t, stride, indicator, benchmark, base, sums, constant, nnz, index, coefficient)
        !! Represent r_t = constant + sum coefficient(a)*free(index(a)),
        !! where r_t = adjusted(t)/indicator(t) and last-in-block ratios
        !! have been eliminated by their exact benchmark constraints.
        integer, intent(in) :: t                     !! 1-based observation position
        integer, intent(in) :: stride                !! high-frequency observations per benchmark
        real(dp), intent(in) :: indicator(:)         !! high-frequency indicator
        real(dp), intent(in) :: benchmark(:)         !! low-frequency totals
        real(dp), intent(in) :: base(:)              !! baseline constant ratios per period
        real(dp), intent(in) :: sums(:)              !! indicator sums per period
        real(dp), intent(out) :: constant            !! known part of ratio
        integer, intent(out) :: nnz                  !! number of free ratio coefficients
        integer, intent(out) :: index(:)             !! 1-based indices, at least stride in size
        real(dp), intent(out) :: coefficient(:)      !! corresponding coefficients
        integer :: period, position, start, j

        period = (t-1)/stride + 1
        position = mod(t-1,stride) + 1
        start = (period-1)*stride + 1
        constant = base(period)
        nnz = 0
        if (position /= stride) then
            nnz = 1
            index(1) = (period-1)*(stride-1) + position
            coefficient(1) = 1.0_dp
        else
            ! Equivalent to (benchmark - sum(indicator*free ratios))/indicator(t),
            ! written around a baseline to avoid large cancellation errors.
            constant = base(period) + (benchmark(period)-base(period)*sums(period))/indicator(t)
            nnz = stride-1
            do j = 1,nnz
                index(j) = (period-1)*(stride-1) + j
                coefficient(j) = -indicator(start+j-1)/indicator(t)
            end do
        end if
    end subroutine ratio_representation

    subroutine banded_cholesky_solve(band, bw, rhs, solution, status)
        !! In-place lower-band Cholesky of H, followed by H*x=rhs.
        !! band(1,j)=H(j,j), band(d+1,j)=H(j+d,j) for d<=bw.
        real(dp), intent(inout) :: band(:,:)       !! lower SPD band, shape (bw+1,n)
        integer, intent(in) :: bw                  !! lower half bandwidth
        real(dp), intent(in) :: rhs(:)             !! right-hand side, n
        real(dp), intent(out) :: solution(:)       !! solution, n
        integer, intent(out) :: status             !! 0 or 1 (ill-conditioned)
        real(dp), allocatable :: forward(:)
        real(dp) :: diagonal, cross, old_diagonal
        integer :: n, i, j, l, lower

        n = size(rhs)
        status = 1
        allocate(forward(n))
        do j = 1,n
            diagonal = band(1,j)
            old_diagonal = diagonal
            do l = max(1,j-bw),j-1
                diagonal = diagonal-band(j-l+1,l)**2
            end do
            if (.not. ieee_is_finite(diagonal)) return
            if (diagonal <= 128.0_dp*epsilon(1.0_dp)*abs(old_diagonal)) return
            band(1,j) = sqrt(diagonal)
            do i = j+1,min(n,j+bw)
                cross = band(i-j+1,j)
                lower = max(1,max(j-bw,i-bw))
                do l = lower,j-1
                    cross = cross-band(i-l+1,l)*band(j-l+1,l)
                end do
                band(i-j+1,j) = cross/band(1,j)
            end do
        end do
        do i = 1,n
            cross = rhs(i)
            do j = max(1,i-bw),i-1
                cross = cross-band(i-j+1,j)*forward(j)
            end do
            forward(i) = cross/band(1,i)
        end do
        do i = n,1,-1
            cross = forward(i)
            do j = i+1,min(n,i+bw)
                cross = cross-band(j-i+1,i)*solution(j)
            end do
            solution(i) = cross/band(1,i)
        end do
        if (.not. all(ieee_is_finite(solution))) return
        status = 0
    end subroutine banded_cholesky_solve

    function dentonm_series(indicator, benchmark, freq, k) result(res)
        !! Minimize sum_{t=2..n} [(x(t)/I(t))-(x(t-1)/I(t-1))]^2
        !! subject to sum_{t in period j} x(t) = benchmark(j).
        !! Any indicator observations after the final benchmark extrapolate
        !! at the last fitted ratio, as in statsmodels 0.14.6.
        real(dp), intent(in) :: indicator(:)     !! high-frequency indicator, length N
        real(dp), intent(in) :: benchmark(:)     !! low-frequency totals, length m
        character(len=*), intent(in), optional :: freq !! 'aq'(4), 'qm'(3), 'other'
        integer, intent(in), optional :: k       !! stride if freq='other'
        type(denton_results) :: res
        real(dp), allocatable :: ratios(:), base(:), sums(:), rhs(:), band(:,:), v(:)
        integer, allocatable :: index(:), index1(:), index2(:)
        real(dp), allocatable :: coefficient(:), coefficient1(:), coefficient2(:)
        real(dp) :: c1, c2, delta, coeff, row_sum
        integer :: n, m, nbench, stride, nfree, bw, status
        integer :: t, j, i, a, b, nz, nz1, nz2, start, finish, pos
        logical :: matched

        n = size(indicator)
        m = size(benchmark)
        call denton_stride(freq,k,stride,status,res%message)
        if (status /= 0) return
        res%message = 'At least one benchmark is required'
        if (m < 1) return
        res%message = 'Not enough indicator observations to cover benchmarks'
        ! Divide first to avoid overflowing the integer multiplication.
        if (m > n/stride) return
        nbench = m*stride
        res%message = 'All observations must be finite'
        if (.not. all(ieee_is_finite(indicator))) return
        if (.not. all(ieee_is_finite(benchmark))) return
        res%message = 'Indicators cannot be zero for proportional Denton'
        if (.not. all(abs(indicator) > 0.0_dp)) return

        allocate(res%adjusted(n),ratios(nbench),base(m),sums(m))
        do j = 1,m
            start = (j-1)*stride+1
            finish = j*stride
            sums(j) = sum(indicator(start:finish))
            base(j) = 0.0_dp
            if (abs(sums(j)) > 128.0_dp*epsilon(1.0_dp)*sum(abs(indicator(start:finish)))) then
                base(j) = benchmark(j)/sums(j)
            end if
        end do

        nfree = m*(stride-1)
        allocate(v(nfree))
        if (nfree > 0) then
            bw = min(stride-1,nfree-1)
            allocate(band(bw+1,nfree),rhs(nfree))
            allocate(index(2*stride),index1(stride),index2(stride))
            allocate(coefficient(2*stride),coefficient1(stride),coefficient2(stride))
            band = 0.0_dp
            rhs = 0.0_dp
            do t = 1,nbench-1
                call ratio_representation(t,stride,indicator,benchmark,base,sums,c1,nz1,index1,coefficient1)
                call ratio_representation(t+1,stride,indicator,benchmark,base,sums,c2,nz2,index2,coefficient2)
                delta = c2-c1
                nz = 0
                do a = 1,nz1+nz2
                    if (a <= nz1) then
                        i = index1(a)
                        coeff = -coefficient1(a)
                    else
                        i = index2(a-nz1)
                        coeff = coefficient2(a-nz1)
                    end if
                    matched = .false.
                    do b = 1,nz
                        if (index(b) == i) then
                            coefficient(b) = coefficient(b)+coeff
                            matched = .true.
                            exit
                        end if
                    end do
                    if (.not. matched) then
                        nz = nz+1
                        index(nz) = i
                        coefficient(nz) = coeff
                    end if
                end do
                do a = 1,nz
                    i = index(a)
                    rhs(i) = rhs(i)-coefficient(a)*delta
                    do b = 1,a
                        j = index(b)
                        if (abs(i-j) <= bw) then
                            band(abs(i-j)+1,min(i,j)) = band(abs(i-j)+1,min(i,j)) + &
                                coefficient(a)*coefficient(b)
                        else
                            res%message = 'Internal Denton bandwidth error'
                            return
                        end if
                    end do
                end do
            end do
            ! The Hessian is positive definite when the benchmarked
            ! aggregate fixes the constant-ratio null space.
            call banded_cholesky_solve(band,bw,rhs,v,status)
            res%message = 'Denton problem has singular or ill-conditioned constraints'
            if (status /= 0) return
        end if
        do j = 1,m
            start = (j-1)*stride+1
            finish = j*stride
            do pos = 1,stride-1
                t = start+pos-1
                ratios(t) = base(j)+v((j-1)*(stride-1)+pos)
                res%adjusted(t) = ratios(t)*indicator(t)
            end do
            if (stride == 1) then
                row_sum = 0.0_dp
            else
                row_sum = sum(res%adjusted(start:finish-1))
            end if
            res%adjusted(finish) = benchmark(j)-row_sum
            ratios(finish) = res%adjusted(finish)/indicator(finish)
        end do
        if (n > nbench) then
            res%adjusted(nbench+1:n) = ratios(nbench)*indicator(nbench+1:n)
        end if
        res%message = 'Numerical overflow or loss of finite output'
        if (.not. all(ieee_is_finite(res%adjusted))) return
        res%penalty = 0.0_dp
        do t = 2,nbench
            delta = ratios(t)-ratios(t-1)
            res%penalty = res%penalty+delta*delta
        end do
        res%max_benchmark_error = 0.0_dp
        do j = 1,m
            start = (j-1)*stride+1
            finish = j*stride
            res%max_benchmark_error = max(res%max_benchmark_error, &
                abs(sum(res%adjusted(start:finish))-benchmark(j)))
        end do
        if (.not. ieee_is_finite(res%penalty)) return
        res%status = 0
        res%message = 'OK'
    end function dentonm_series

    function dentonm_matrix(indicator, benchmark, freq, k) result(res)
        !! Multiple independent Denton disaggregations, one per column.
        real(dp), intent(in) :: indicator(:,:)  !! high-frequency observations x series
        real(dp), intent(in) :: benchmark(:,:)  !! low-frequency observations x series
        character(len=*), intent(in), optional :: freq !! same convention as dentonm_series
        integer, intent(in), optional :: k       !! custom stride for 'other'
        type(denton_results_matrix) :: res
        type(denton_results) :: one
        integer :: nseries, j

        res%message = 'Indicator and benchmark must have the same positive number of series'
        nseries = size(indicator,2)
        if (nseries < 1 .or. size(benchmark,2) /= nseries) return
        allocate(res%adjusted(size(indicator,1),nseries))
        allocate(res%max_benchmark_error(nseries),res%penalty(nseries))
        do j = 1,nseries
            one = dentonm_series(indicator(:,j),benchmark(:,j),freq,k)
            if (one%status /= 0) then
                write(res%message,'(a,i0,a,a)') 'Series ',j,': ',trim(one%message)
                return
            end if
            res%adjusted(:,j) = one%adjusted
            res%max_benchmark_error(j) = one%max_benchmark_error
            res%penalty(j) = one%penalty
        end do
        res%status = 0
        res%message = 'OK'
    end function dentonm_matrix

end module statsmodels_denton
