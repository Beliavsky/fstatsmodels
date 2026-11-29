! SPDX-License-Identifier: MIT
program test_arma_fft
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : arma_fft_spectrum, arma_frequency_response, arma_fft_acovf, arma_fft_filter, &
        arma_fft_simulate, arma_spectrum_results, arma_fft_covariance_results, arma_fft_filter_results, &
        arma_fft_success, arma_fft_invalid, arma_fft_nonstationary, arma_fft_numerical, arma_fft_budget
    implicit none
    integer, parameter :: dp=real64
    integer :: u,nfixed,nauto,i,checks
    real(dp) :: maxfixed,maxauto,err
    character(len=512) :: path
    path='test/fixtures/arma_fft_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nfixed,nauto
    maxfixed=0.0_dp
    maxauto=0.0_dp
    checks=0
    do i=1,nfixed
        call fixed_case(u)
    end do
    do i=1,nauto
        call auto_case(u)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,i0,a,i0)', 'PASS ',nfixed,' fixed and ',nauto,' adaptive cases; comparisons ',checks
    print '(a,es13.5,a,es13.5)', 'Maximum vector-scaled fixed-grid error ',maxfixed,', adaptive ',maxauto
contains
    subroutine compare(x,y,label,tol)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: tol
        if (size(x)/=size(y)) error stop 'Shape mismatch'
        err=maxval(abs(x-y))/max(maxval(abs(y)),tiny(1.0_dp))
        if (.not.(err<=tol)) then
            print *, 'Failed ',label,' case ',i,' error ',err,' tolerance ',tol
            error stop 'Numerical comparison failed'
        end if
        checks=checks+size(y)
    end subroutine compare

    subroutine fixed_case(unit)
        integer, intent(in) :: unit
        real(dp), allocatable :: ar(:),ma(:),w(:),hr(:),hi(:),s(:),cov(:),x(:),circ(:),causal(:), &
            wc(:),hcr(:),hci(:),sc(:)
        real(dp) :: v, hscale
        integer :: p,q,n,nc
        type(arma_spectrum_results) :: sp
        type(arma_fft_covariance_results) :: ac
        type(arma_fft_filter_results) :: fr
        read(unit,*) p,q,n,nc,v
        allocate(ar(p),ma(q),w(n),hr(n),hi(n),s(n),cov(n/2),x(n),circ(n),causal(n), &
            wc(nc),hcr(nc),hci(nc),sc(nc))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) w
        read(unit,*) hr
        read(unit,*) hi
        read(unit,*) s
        read(unit,*) cov
        read(unit,*) x
        read(unit,*) circ
        read(unit,*) causal
        read(unit,*) wc
        read(unit,*) hcr
        read(unit,*) hci
        read(unit,*) sc
        sp=arma_fft_spectrum(ar,ma,n,v)
        if (sp%status/=arma_fft_success .or. sp%nfft/=n) error stop 'Spectrum status'
        call record(sp%frequencies,w,'FFT grid')
        hscale=max(maxval(abs(cmplx(hr,hi,dp))),tiny(1.0_dp))
        call record([real(sp%response,dp),aimag(sp%response)]/hscale,[hr,hi]/hscale,'FFT response')
        call record(sp%spectral_density,s,'FFT spectrum')
        sp=arma_frequency_response(ar,ma,wc,v)
        if (sp%status/=arma_fft_success) error stop 'Direct spectrum status'
        hscale=max(maxval(abs(cmplx(hcr,hci,dp))),tiny(1.0_dp))
        call record([real(sp%response,dp),aimag(sp%response)]/hscale,[hcr,hci]/hscale,'direct response')
        call record(sp%spectral_density,sc,'direct spectrum')
        ac=arma_fft_acovf(ar,ma,n/2,v,nfft=n)
        if (ac%status/=arma_fft_success .or. ac%nfft/=n .or. ac%converged) error stop 'Fixed covariance status'
        call record(ac%acovf,cov,'fixed covariance')
        if (cov(1)>0.0_dp) then
            call record(ac%acf,cov/cov(1),'fixed ACF')
        else
            if (.not.all(ieee_is_nan(ac%acf))) error stop 'Zero variance ACF'
        end if
        fr=arma_fft_filter(x,ar,ma,circular=.true.)
        if (fr%status/=arma_fft_success .or. fr%nfft/=n) error stop 'Circular filter status'
        call record(fr%values,circ,'circular filter')
        fr=arma_fft_simulate(x,ar,ma)
        if (fr%status/=arma_fft_success) error stop 'Causal simulation status'
        call record(fr%values,causal,'causal filter')
    end subroutine fixed_case

    subroutine record(x,y,label)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        character(len=*), intent(in) :: label
        call compare(x,y,label,2.0e-10_dp)
        maxfixed=max(maxfixed,err)
    end subroutine record

    subroutine auto_case(unit)
        integer, intent(in) :: unit
        real(dp), allocatable :: ar(:),ma(:),cov(:)
        real(dp) :: v
        integer :: p,q,n
        type(arma_fft_covariance_results) :: ac
        read(unit,*) p,q,n,v
        allocate(ar(p),ma(q),cov(n))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) cov
        ac=arma_fft_acovf(ar,ma,n,v,rtol=1.0e-10_dp)
        if (ac%status/=arma_fft_success .or. .not.ac%converged) then
            print *,i,ac%status,ac%nfft,ac%estimated_error
            error stop 'Adaptive covariance status'
        end if
        call compare(ac%acovf,cov,'adaptive covariance',5.0e-10_dp)
        maxauto=max(maxauto,err)
        call compare(ac%acf,cov/cov(1),'adaptive correlation',5.0e-10_dp)
        maxauto=max(maxauto,err)
    end subroutine auto_case

    subroutine edge_cases()
        type(arma_fft_covariance_results) :: ac
        type(arma_fft_filter_results) :: fr
        type(arma_spectrum_results) :: sp
        real(dp) :: phi, nan, expected(4), x(3)
        integer :: j
        phi=0.9999995_dp
        ac=arma_fft_acovf([1.0_dp,-phi],[1.0_dp],4,max_fft=1024)
        if (ac%status/=arma_fft_budget .or. ac%converged .or. ac%nfft/=1024) error stop 'Budget exhaustion'
        if (.not.allocated(ac%acovf)) error stop 'Budget result lost'
        ac=arma_fft_acovf([1.0_dp,-1.0_dp],[1.0_dp],4)
        if (ac%status/=arma_fft_nonstationary) error stop 'Unit root accepted'
        ac=arma_fft_acovf([1.0_dp,-1.01_dp],[1.0_dp],4)
        if (ac%status/=arma_fft_nonstationary) error stop 'Unstable model accepted'
        ac=arma_fft_acovf([1.0_dp],[1.0_dp],4,max_fft=4)
        if (ac%status/=arma_fft_budget) error stop 'Too small budget'
        ac=arma_fft_acovf([1.0_dp],[1.0_dp],4,nfft=6)
        if (ac%status/=arma_fft_invalid) error stop 'Non radix 2 accepted'
        ac=arma_fft_acovf([1.0_dp],[0.0_dp],4)
        if (ac%status/=arma_fft_success .or. any(ac%acovf/=0.0_dp)) error stop 'Zero MA'
        if (.not.all(ieee_is_nan(ac%acf))) error stop 'Zero variance correlation defined'
        phi=0.999_dp
        ac=arma_fft_acovf([1.0_dp,-phi],[1.0_dp],4)
        do j=1,4
            expected(j)=phi**(j-1)/((1.0_dp-phi)*(1.0_dp+phi))
        end do
        if (ac%status/=arma_fft_success) error stop 'Slow AR convergence'
        call compare(ac%acovf,expected,'analytic AR1',1.0e-9_dp)
        sp=arma_fft_spectrum([1.0_dp],[2.0_dp],1,3.0_dp)
        if (sp%status/=arma_fft_success) error stop 'Single frequency'
        call compare(sp%spectral_density,[6.0_dp/acos(-1.0_dp)],'white noise',1.0e-14_dp)
        sp=arma_fft_spectrum([1.0_dp,-1.0_dp],[1.0_dp],32)
        if (sp%status/=arma_fft_numerical) error stop 'Pole detection'
        sp=arma_fft_spectrum([1.0_dp,0.5_dp,0.3_dp],[1.0_dp],2)
        if (sp%status/=arma_fft_invalid) error stop 'Polynomial truncation accepted'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        sp=arma_frequency_response([1.0_dp],[1.0_dp],[nan])
        if (sp%status/=arma_fft_invalid) error stop 'NaN frequency accepted'
        x=[1.0_dp,-1.0_dp,2.0_dp]
        fr=arma_fft_filter(x,[1.0_dp,-0.5_dp],[1.0_dp])
        if (fr%status/=arma_fft_success .or. fr%nfft/=8) error stop 'Causal padding'
        call compare(fr%values,[1.0_dp,-0.5_dp,1.75_dp],'causal AR1',1.0e-14_dp)
        fr=arma_fft_filter(x,[1.0_dp,-0.5_dp],[1.0_dp],circular=.true.)
        if (fr%status/=arma_fft_invalid) error stop 'Circular non-radix 2'
        fr=arma_fft_filter(x,[1.0_dp],[1.0_dp],nfft=4)
        if (fr%status/=arma_fft_invalid) error stop 'Insufficient padding'
        fr=arma_fft_filter(x(:0),[1.0_dp],[1.0_dp])
        if (fr%status/=arma_fft_success .or. size(fr%values)/=0) error stop 'Empty filter'
        sp=arma_frequency_response([1.0_dp],[1.0_dp],x(:0))
        if (sp%status/=arma_fft_success .or. size(sp%response)/=0) error stop 'Empty frequency grid'
        print *, 'PASS pole, nonstationarity, budget, zero variance, arbitrary sizes and invalid inputs'
    end subroutine edge_cases
end program test_arma_fft
