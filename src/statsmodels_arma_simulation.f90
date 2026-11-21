! SPDX-License-Identifier: MIT
! ARMA simulation and theoretical spectral density (statsmodels.tsa.arima_process).
module statsmodels_arma_simulation
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: arma_generate_sample, arma_generate_sample_result, arma_simulation_results
    public :: arma_periodogram, arma_periodogram_result, arma_periodogram_results
    public :: arma_innovation_generator

    abstract interface
        subroutine arma_innovation_generator(noise)
            import dp
            real(dp), intent(out) :: noise(:)   !! fill with unit-scale random innovations
        end subroutine arma_innovation_generator
    end interface

    type :: arma_simulation_results
        real(dp), allocatable :: values(:)      !! simulated univariate observations
        integer :: nsample = 0                 !! retained sample size
        integer :: burnin = 0                  !! discarded prefix length
        real(dp) :: scale = 1.0_dp             !! innovation standard deviation multiplier
        integer :: status = 1                 !! 0=OK, 1=invalid input, 3=nonfinite recurrence
        character(len=160) :: message = 'Not evaluated'
    end type arma_simulation_results

    type :: arma_periodogram_results
        real(dp), allocatable :: frequencies(:)       !! angular frequencies in radians
        real(dp), allocatable :: spectral_density(:)  !! squared response / sqrt(2*pi)
        logical :: whole = .false.                   !! use frequencies on [0, 2*pi) instead of [0, pi)
        integer :: status = 1                       !! 0=OK, 1=invalid input, 3=singular response
        character(len=160) :: message = 'Not evaluated'
    end type arma_periodogram_results

    interface arma_generate_sample
        module procedure arma_generate_sample_vector
        module procedure arma_generate_sample_matrix
    end interface arma_generate_sample

contains

    function arma_generate_sample_vector(ar,ma,nsample,scale,burnin,innovations,distrvs,status) result(sample)
        !! Generate a one-dimensional ARMA series, using optional supplied pre-scaled white-noise draws.
        real(dp), intent(in) :: ar(:)                        !! AR lag polynomial, including nonzero lag zero
        real(dp), intent(in) :: ma(:)                        !! MA lag polynomial, including lag zero
        integer, intent(in) :: nsample                      !! retained observations, >=0
        real(dp), intent(in), optional :: scale             !! multiplier on innovations, default 1
        integer, intent(in), optional :: burnin             !! dropped initial observations, default 0
        real(dp), intent(in), optional :: innovations(:)    !! unscaled innovations, length nsample+burnin
        procedure(arma_innovation_generator), optional :: distrvs  !! optional white-noise generator
        integer, intent(out), optional :: status            !! 0=OK, otherwise invalid/overflow
        real(dp), allocatable :: sample(:)                  !! observations after burnin
        type(arma_simulation_results) :: res

        res=arma_generate_sample_result(ar,ma,nsample,scale,burnin,innovations,distrvs)
        if (present(status)) status=res%status
        if (allocated(res%values)) then
            sample=res%values
        else
            allocate(sample(0))
        end if
    end function arma_generate_sample_vector

    function arma_generate_sample_result(ar,ma,nsample,scale,burnin,innovations,distrvs) result(res)
        !! Return a one-dimensional sample and its validation status.
        real(dp), intent(in) :: ar(:)                        !! AR polynomial including lag zero
        real(dp), intent(in) :: ma(:)                        !! MA polynomial including lag zero
        integer, intent(in) :: nsample                      !! retained observations
        real(dp), intent(in), optional :: scale             !! standard-deviation multiplier
        integer, intent(in), optional :: burnin             !! discarded beginning observations
        real(dp), intent(in), optional :: innovations(:)    !! supplied raw white-noise draws
        procedure(arma_innovation_generator), optional :: distrvs  !! custom draw generator
        type(arma_simulation_results) :: res                !! values/status/metadata
        real(dp), allocatable :: eta(:), filtered(:)
        integer :: n, drop, ierr
        real(dp) :: factor

        res%nsample=nsample
        drop=0
        if (present(burnin)) drop=burnin
        res%burnin=drop
        factor=1.0_dp
        if (present(scale)) factor=scale
        res%scale=factor
        if (.not.valid_polynomials(ar,ma)) then
            res%message='AR/MA polynomials must be finite and AR lag-zero nonzero'
            return
        end if
        if (nsample<0 .or. drop<0 .or. nsample>huge(nsample)-drop) then
            res%message='nsample and burnin must be nonnegative and not overflow'
            return
        end if
        if (.not.ieee_is_finite(factor)) then
            res%message='scale must be finite'
            return
        end if
        if (present(innovations) .and. present(distrvs)) then
            res%message='Specify either innovations or distrvs, not both'
            return
        end if
        n=nsample+drop
        if (present(innovations)) then
            if (size(innovations)/=n) then
                res%message='innovations must have length nsample+burnin'
                return
            end if
            if (.not.all(ieee_is_finite(innovations))) then
                res%message='innovations must be finite'
                return
            end if
        end if
        allocate(eta(n),filtered(n))
        if (present(innovations)) then
            eta=innovations
        else if (present(distrvs)) then
            call distrvs(eta)
        else
            call fill_standard_normal(eta)
        end if
        if (.not.all(ieee_is_finite(eta))) then
            res%message='innovation generator returned nonfinite values'
            return
        end if
        eta=eta*factor
        if (.not.all(ieee_is_finite(eta))) then
            res%status=3
            res%message='scaled innovations overflowed'
            return
        end if
        call filter_noise(ar,ma,eta,filtered,ierr)
        if (ierr/=0) then
            res%status=3
            res%message='nonfinite ARMA recursion'
            return
        end if
        res%values=filtered(drop+1:n)
        res%status=0
        res%message='OK'
    end function arma_generate_sample_result

    function arma_generate_sample_matrix(ar,ma,nsample,axis,scale,burnin,innovations,status) result(sample)
        !! Simulate independent ARMA paths in a rank-two array, along the selected axis.
        real(dp), intent(in) :: ar(:)                    !! AR polynomial with lag zero
        real(dp), intent(in) :: ma(:)                    !! MA polynomial with lag zero
        integer, intent(in) :: nsample(2)               !! output dimensions (rows,columns)
        integer, intent(in), optional :: axis            !! time axis 1 or 2 (Fortran indexing), default 1
        real(dp), intent(in), optional :: scale          !! innovation multiplier, default 1
        integer, intent(in), optional :: burnin          !! discarded starting observations per series
        real(dp), intent(in), optional :: innovations(:,:) !! raw innovations, with burnin on time axis
        integer, intent(out), optional :: status         !! 0=OK; 1=invalid; 3=nonfinite recursion
        real(dp), allocatable :: sample(:,:)             !! output sample with requested dimensions
        real(dp), allocatable :: eta(:,:), filtered(:,:)
        integer :: shape_ext(2), ax, drop, i, ierr
        real(dp) :: factor

        ierr=1
        ax=1
        if (present(axis)) ax=axis
        drop=0
        if (present(burnin)) drop=burnin
        factor=1.0_dp
        if (present(scale)) factor=scale
        if (.not.valid_polynomials(ar,ma)) goto 900
        if (any(nsample<0) .or. drop<0 .or. (ax/=1 .and. ax/=2)) goto 900
        if (nsample(ax)>huge(drop)-drop .or. .not.ieee_is_finite(factor)) goto 900
        shape_ext=nsample
        shape_ext(ax)=shape_ext(ax)+drop
        if (present(innovations)) then
            if (any(shape(innovations)/=shape_ext)) goto 900
            if (.not.all(ieee_is_finite(innovations))) goto 900
        end if
        allocate(eta(shape_ext(1),shape_ext(2)),filtered(shape_ext(1),shape_ext(2)))
        if (present(innovations)) then
            eta=innovations
        else
            do i=1,shape_ext(2)
                call fill_standard_normal(eta(:,i))
            end do
        end if
        eta=eta*factor
        if (.not.all(ieee_is_finite(eta))) then
            ierr=3
            goto 900
        end if
        if (ax==1) then
            do i=1,shape_ext(2)
                call filter_noise(ar,ma,eta(:,i),filtered(:,i),ierr)
                if (ierr/=0) goto 900
            end do
            sample=filtered(drop+1:shape_ext(1),:)
        else
            do i=1,shape_ext(1)
                call filter_noise(ar,ma,eta(i,:),filtered(i,:),ierr)
                if (ierr/=0) goto 900
            end do
            sample=filtered(:,drop+1:shape_ext(2))
        end if
        ierr=0
900     if (ierr/=0) allocate(sample(0,0))
        if (present(status)) status=ierr
    end function arma_generate_sample_matrix

    subroutine arma_periodogram(ar,ma,w,sd,worn,whole,frequencies,status)
        !! Return angular-frequency grid and statsmodels-normalized theoretical spectrum.
        real(dp), intent(in) :: ar(:)                     !! AR lag polynomial with lag zero
        real(dp), intent(in) :: ma(:)                     !! MA lag polynomial with lag zero
        real(dp), allocatable, intent(out) :: w(:)        !! angular frequencies (radians)
        real(dp), allocatable, intent(out) :: sd(:)       !! abs(MA/AR)**2/sqrt(2*pi)
        integer, intent(in), optional :: worn             !! number of frequencies, default 512
        logical, intent(in), optional :: whole            !! full unit circle instead of [0,pi)
        real(dp), intent(in), optional :: frequencies(:)  !! custom frequency grid, overrides worn
        integer, intent(out), optional :: status          !! 0=OK, 1=invalid, 3=pole/nonfinite
        type(arma_periodogram_results) :: res
        res=arma_periodogram_result(ar,ma,worn,whole,frequencies)
        if (present(status)) status=res%status
        if (allocated(res%frequencies)) then
            w=res%frequencies
        else
            allocate(w(0))
        end if
        if (allocated(res%spectral_density)) then
            sd=res%spectral_density
        else
            allocate(sd(0))
        end if
    end subroutine arma_periodogram

    function arma_periodogram_result(ar,ma,worn,whole,frequencies) result(res)
        !! Evaluate the squared transfer function on a default, full, or custom grid.
        real(dp), intent(in) :: ar(:)                     !! AR polynomial including lag zero
        real(dp), intent(in) :: ma(:)                     !! MA polynomial including lag zero
        integer, intent(in), optional :: worn             !! frequency count (default 512)
        logical, intent(in), optional :: whole            !! full circle when true
        real(dp), intent(in), optional :: frequencies(:)  !! custom radians
        type(arma_periodogram_results) :: res            !! frequencies, spectral density, status
        integer :: n, i, j
        real(dp) :: interval, omega
        complex(dp) :: z, numerator, denominator, h

        res%whole=.false.
        if (present(whole)) res%whole=whole
        res%message='AR and MA polynomials must be finite with nonzero AR lag zero'
        if (.not.valid_polynomials(ar,ma)) return
        n=512
        if (present(worn)) n=worn
        if (present(frequencies)) n=size(frequencies)
        res%message='worn must be nonnegative'
        if (n<0) return
        if (present(frequencies)) then
            res%message='frequencies must be finite'
            if (.not.all(ieee_is_finite(frequencies))) return
        end if
        allocate(res%frequencies(n),res%spectral_density(n))
        if (present(frequencies)) then
            res%frequencies=frequencies
        else if (n>0) then
            interval=pi
            if (res%whole) interval=2.0_dp*pi
            do i=1,n
                res%frequencies(i)=interval*real(i-1,dp)/real(n,dp)
            end do
        end if
        do i=1,n
            omega=res%frequencies(i)
            z=cmplx(cos(omega),-sin(omega),kind=dp)
            numerator=cmplx(ma(size(ma)),0.0_dp,kind=dp)
            do j=size(ma)-1,1,-1
                numerator=numerator*z+ma(j)
            end do
            denominator=cmplx(ar(size(ar)),0.0_dp,kind=dp)
            do j=size(ar)-1,1,-1
                denominator=denominator*z+ar(j)
            end do
            res%message='AR spectral polynomial has a pole or nonfinite response'
            if (abs(denominator)<=tiny(1.0_dp)) then
                res%status=3
                deallocate(res%frequencies,res%spectral_density)
                return
            end if
            h=numerator/denominator
            res%spectral_density(i)=abs(h)**2/sqrt(2.0_dp*pi)
            if (.not.ieee_is_finite(res%spectral_density(i))) then
                res%status=3
                deallocate(res%frequencies,res%spectral_density)
                return
            end if
        end do
        res%status=0
        res%message='OK'
    end function arma_periodogram_result

    pure logical function valid_polynomials(ar,ma)
        !! Validate coefficient vectors without requiring AR stationarity or MA invertibility.
        real(dp), intent(in) :: ar(:) !! autoregressive lag polynomial
        real(dp), intent(in) :: ma(:) !! moving-average lag polynomial
        valid_polynomials=.false.
        if (size(ar)<1 .or. size(ma)<1) return
        if (.not.all(ieee_is_finite(ar)) .or. .not.all(ieee_is_finite(ma))) return
        if (abs(ar(1))<=tiny(1.0_dp)) return
        valid_polynomials=.true.
    end function valid_polynomials

    subroutine filter_noise(ar,ma,noise,values,status)
        !! Direct implementation of scipy.signal.lfilter(ma,ar,noise) at zero initial state.
        real(dp), intent(in) :: ar(:)       !! autoregressive coefficients, including lag zero
        real(dp), intent(in) :: ma(:)       !! moving-average coefficients, including lag zero
        real(dp), intent(in) :: noise(:)    !! scaled innovations
        real(dp), intent(out) :: values(:)  !! recursively filtered observations
        integer, intent(out) :: status      !! 0=success, 3=overflow
        real(dp) :: total
        integer :: i, j, p, q
        p=size(ar)-1
        q=size(ma)-1
        status=0
        values=0.0_dp
        do i=1,size(noise)
            total=0.0_dp
            do j=0,min(q,i-1)
                total=total+ma(j+1)*noise(i-j)
            end do
            do j=1,min(p,i-1)
                total=total-ar(j+1)*values(i-j)
            end do
            values(i)=total/ar(1)
            if (.not.ieee_is_finite(values(i))) then
                status=3
                return
            end if
        end do
    end subroutine filter_noise

    subroutine fill_standard_normal(noise)
        !! Generate standard normal innovations with the Fortran intrinsic RNG.
        real(dp), intent(out) :: noise(:) !! independent N(0,1) innovations
        real(dp) :: u(2)
        integer :: i
        do i=1,size(noise)
            call random_number(u)
            noise(i)=sqrt(-2.0_dp*log(max(tiny(1.0_dp),u(1))))*cos(2.0_dp*pi*u(2))
        end do
    end subroutine fill_standard_normal

end module statsmodels_arma_simulation
