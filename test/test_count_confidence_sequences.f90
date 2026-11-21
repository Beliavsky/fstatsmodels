! SPDX-License-Identifier: MIT
! v0.52: pointwise, anytime-valid beta-binomial mixture confidence sequences.
program test_count_confidence_sequences
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_count_restricted, only: count_mc_sequential_bounds
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: p_candidates(7)=[0.01_dp,0.05_dp,0.2_dp,0.5_dp,0.8_dp,0.95_dp,0.99_dp]
    integer, parameter :: final_n=12
    real(dp) :: lo,hi,oldlo,oldhi,smalllo,smallhi,prob,bad_probability,p
    real(dp) :: lower_cache(0:final_n,0:final_n),upper_cache(0:final_n,0:final_n)
    integer :: n,k,j,mask,bits,ip
    logical :: ever_outside
    ! Frozen SciPy special.betaln + scipy.optimize.brentq numerical references.
    call count_mc_sequential_bounds(0,19,0,lo,hi)
    call close(lo,0.0_dp,1.0e-14_dp)
    call close(hi,0.2332742067607971_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(0,39,0,lo,hi)
    call close(hi,0.1293720897968909_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(1,19,0,lo,hi)
    call close(lo,0.00017431004911148577_dp,1.0e-12_dp)
    call close(hi,0.34408145256781175_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(10,20,0,lo,hi)
    call close(lo,0.19300352160379855_dp,1.0e-12_dp)
    call close(hi,0.8069964783962014_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(10,20,2,lo,hi)
    call close(lo,0.19300352160379855_dp,1.0e-12_dp)
    call close(hi,0.8740919542814972_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(1000,1000,0,lo,hi)
    call close(lo,0.9930024974785733_dp,1.0e-12_dp)
    call close(hi,1.0_dp,1.0e-12_dp)
    call count_mc_sequential_bounds(10,100000,0,lo,hi)
    call close(lo,1.7925923776150994e-5_dp,1.0e-10_dp)
    call close(hi,2.994940521655401e-4_dp,1.0e-10_dp)
    ! For any unknown latent exceedance count in [hits,hits+failures],
    ! the conservative envelope must contain the full-data confidence set.
    do n=1,50
        do k=0,n
            call count_mc_sequential_bounds(k,n,0,lo,hi)
            if (k<n) then
                call count_mc_sequential_bounds(k,n,1,smalllo,smallhi)
                if (smalllo>lo+1.0e-12_dp .or. smallhi<hi-1.0e-12_dp) &
                    error stop 'Failed-refit envelope failed to contain observed mixture CS'
            end if
            if (k>0) then
                call count_mc_sequential_bounds(k-1,n,0,smalllo,smallhi)
                if (smalllo>lo+1.0e-12_dp .or. smallhi>hi+1.0e-12_dp) &
                    error stop 'Mixture confidence sequences not monotone in success count'
            end if
        end do
    end do
    ! Decreasing the anytime error budget MUST widen the confidence sequence.
    call count_mc_sequential_bounds(4,39,0,lo,hi,mc_error_rate=0.05_dp)
    call count_mc_sequential_bounds(4,39,0,smalllo,smallhi,mc_error_rate=0.01_dp)
    if (smalllo>=lo .or. smallhi<=hi) error stop 'Mixture CS error budget is not monotone'
    ! Legacy finite-look Hoeffding remains available and bit-compatible.
    call count_mc_sequential_bounds(0,39,0,oldlo,oldhi,'hoeffding',nlooks=3)
    call close(oldlo,0.0_dp,1.0e-14_dp)
    call close(oldhi,sqrt(log(2.0_dp*3.0_dp/0.05_dp)/(2.0_dp*39.0_dp)),1.0e-14_dp)
    call count_mc_sequential_bounds(0,39,0,lo,hi)
    if (hi>=oldhi) error stop 'Mixture bound should improve the rare-tail example'
    ! Inputs that are invalid must fail closed, never claim an informative bound.
    call count_mc_sequential_bounds(3,2,0,lo,hi)
    if (lo/=0.0_dp .or. hi/=1.0_dp) error stop 'Invalid count not conservatively handled'
    ! Exact finite-horizon time-uniform coverage across all 2**12 Bernoulli
    ! sequences. Bounds cache uses the same sequence at all interim times;
    ! no optional-stopping or fixed-look approximation is introduced here.
    do n=1,final_n
        do k=0,n
            call count_mc_sequential_bounds(k,n,0,lower_cache(n,k),upper_cache(n,k))
        end do
    end do
    do ip=1,size(p_candidates)
        p=p_candidates(ip)
        bad_probability=0.0_dp
        do mask=0,2**final_n-1
            ever_outside=.false.
            prob=1.0_dp
            bits=0
            do j=1,final_n
                if (btest(mask,j-1)) then
                    bits=bits+1
                    prob=prob*p
                else
                    prob=prob*(1.0_dp-p)
                end if
                if (p<lower_cache(j,bits) .or. p>upper_cache(j,bits)) ever_outside=.true.
            end do
            if (ever_outside) bad_probability=bad_probability+prob
        end do
        if (bad_probability>0.050000001_dp) error stop 'Time-uniform exact coverage failed'
    end do
    print '(a)', 'Beta-mixture time-uniform confidence sequence references and coverage passed'
contains
    subroutine close(x,y,tolerance)
        real(dp), intent(in) :: x !! computed value
        real(dp), intent(in) :: y !! independent reference
        real(dp), intent(in) :: tolerance !! maximum absolute error
        if (abs(x-y)>tolerance) then
            print *, 'computed/reference',x,y
            error stop 'Beta-binomial mixture numerical reference mismatch'
        end if
    end subroutine close
end program test_count_confidence_sequences
