! SPDX-License-Identifier: MIT
program test_arma_order
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : arma_order_select_ic, arma_order_selection_results, arima_mle, arima_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: y(:)
    type(arma_order_selection_results) :: grid, bad
    type(arima_results) :: fit
    integer :: unit, ios, nc, it, n, nar, nma, p, q, checks, matched, imputed
    real(dp) :: a, b, h, ref(3,0:1,0:1), d, maxdiff, best(3), expected
    real(dp) :: nan
    integer :: refmin(2,3), ix, iq, j
    character(len=1024) :: fname
    character(len=1) :: trend

    fname='test/fixtures/arma_order_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,fname)
    if (len_trim(fname)==0) error stop 'Fixture path expected'
    open(newunit=unit,file=trim(fname),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot read order selection reference'
    read(unit,*) nc
    checks=0; matched=0; imputed=0; maxdiff=0.0_dp
    do it=1,nc
        read(unit,*) n,nar,nma,trend
        allocate(y(n))
        read(unit,*) y
        do p=0,nar
            do q=0,nma
                read(unit,*) ref(:,p,q)
            end do
        end do
        read(unit,*) refmin(:,1),refmin(:,2),refmin(:,3)
        grid=arma_order_select_ic(y,max_ar=nar,max_ma=nma,ic='all',trend=trend)
        if (grid%status/=0) then
            print *, 'Grid failure',it,trim(grid%message)
            error stop 'Grid should have successful fits'
        end if
        if (grid%attempted/=(nar+1)*(nma+1)) error stop 'Wrong attempted count'
        if (grid%converged+grid%failed/=grid%attempted) error stop 'Wrong success/failure totals'
        if (any(shape(grid%aic)/=[nar+1,nma+1])) error stop 'Wrong grid shape'
        if (any(lbound(grid%aic)/=0)) error stop 'Order grid must use zero-based subscripts'
        checks=checks+4
        ! Compare AIC/BIC/HQIC against the exact Gaussian log likelihood
        ! independently returned by the existing ARIMA fitter.
        do p=0,nar
            do q=0,nma
                if (grid%fit_status(p,q)/=0) then
                    if (ieee_is_finite(grid%aic(p,q))) error stop 'Missing fit should be NaN'
                    cycle
                end if
                fit=arima_mle(y,p,0,q,include_intercept=(trend=='c'))
                if (fit%status/=0) error stop 'Direct ARIMA fit failed'
                j=p+q+1
                if (trend=='c') j=j+1
                a=-2.0_dp*fit%llf+2.0_dp*real(j,dp)
                b=-2.0_dp*fit%llf+log(real(n,dp))*real(j,dp)
                h=-2.0_dp*fit%llf+2.0_dp*log(log(real(n,dp)))*real(j,dp)
                call match_value(grid%llf(p,q),fit%llf,1.0e-11_dp)
                call match_value(grid%aic(p,q),a,1.0e-11_dp)
                call match_value(grid%bic(p,q),b,1.0e-11_dp)
                call match_value(grid%hqic(p,q),h,1.0e-11_dp)
                do j=1,3
                    select case(j)
                    case(1)
                        expected=grid%aic(p,q)
                    case(2)
                        expected=grid%bic(p,q)
                    case(3)
                        expected=grid%hqic(p,q)
                    end select
                    if (ieee_is_finite(ref(j,p,q))) then
                        d=abs(expected-ref(j,p,q))/(1.0_dp+abs(ref(j,p,q)))
                        maxdiff=max(d,maxdiff)
                        if (d > 2.0e-6_dp) then
                            print *, 'Python mismatch case/order/IC',it,p,q,j,expected,ref(j,p,q),d
                            error stop 'Python statsmodels IC mismatch'
                        end if
                        matched=matched+1
                        imputed=imputed+1
                    end if
                end do
            end do
        end do
        if (any(grid%aic_min_order /= refmin(:,1)) .or. &
            any(grid%bic_min_order /= refmin(:,2)) .or. &
            any(grid%hqic_min_order /= refmin(:,3))) then
            print *, 'Selected Python order mismatch, case',it
            error stop 'Python order minima mismatch'
        end if
        if (any(grid%selected_order /= grid%bic_min_order)) &
            error stop 'ic=all should select BIC by default'
        ! Verify each minimum by independent full-grid traversal.
        best=huge(1.0_dp)
        do p=0,nar
            do q=0,nma
                if (.not.ieee_is_finite(grid%aic(p,q))) cycle
                best(1)=min(best(1),grid%aic(p,q))
                best(2)=min(best(2),grid%bic(p,q))
                best(3)=min(best(3),grid%hqic(p,q))
            end do
        end do
        call match_value(grid%aic(grid%aic_min_order(1),grid%aic_min_order(2)),best(1),1.0e-12_dp)
        call match_value(grid%bic(grid%bic_min_order(1),grid%bic_min_order(2)),best(2),1.0e-12_dp)
        call match_value(grid%hqic(grid%hqic_min_order(1),grid%hqic_min_order(2)),best(3),1.0e-12_dp)
        checks=checks+3
        if (it==1) then
            bad=arma_order_select_ic(y,max_ar=nar,max_ma=nma,ic='aic',trend=trend)
            if (bad%status/=0 .or. any(bad%selected_order/=refmin(:,1))) &
                error stop 'AIC selected-order dispatch failed'
            bad=arma_order_select_ic(y,max_ar=nar,max_ma=nma,ic='hqic',trend=trend)
            if (bad%status/=0 .or. any(bad%selected_order/=refmin(:,3))) &
                error stop 'HQIC selected-order dispatch failed'
            checks=checks+2
        end if
        deallocate(y)
    end do
    close(unit)
    ! Exercise partial models and input diagnostics through umbrella API.
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    bad=arma_order_select_ic([1.0_dp,2.0_dp],max_ar=0,max_ma=0)
    if (bad%status==0) error stop 'Short series must fail'
    bad=arma_order_select_ic([1.0_dp,nan,2.0_dp,3.0_dp,1.0_dp,2.0_dp])
    if (bad%status==0) error stop 'NaN must fail'
    bad=arma_order_select_ic([(real(it,dp),it=1,12)],max_ar=-1,max_ma=0)
    if (bad%status==0) error stop 'Negative maximum lag must fail'
    bad=arma_order_select_ic([(real(it,dp),it=1,12)],max_ar=0,max_ma=0,ic='foo')
    if (bad%status==0) error stop 'Unknown IC must fail'
    bad=arma_order_select_ic([(real(it,dp),it=1,12)],max_ar=0,max_ma=0,trend='x')
    if (bad%status==0) error stop 'Unknown trend must fail'
    bad=arma_order_select_ic([(real(it,dp),it=1,12)],max_ar=0,max_ma=0,tol=-0.1_dp)
    if (bad%status==0) error stop 'Negative tolerance must fail'
    checks=checks+6
    print '(a,i0,a,i0,a,i0)', 'ARMA order selection: ',nc,' grids, ',checks,' checks, ',imputed,' Python IC comparisons'
    print '(a,i0,a,es12.4)', '  Python IC comparisons within tolerance: ',matched,'; max scaled discrepancy: ',maxdiff
contains
    subroutine match_value(actual,reference,tolerance)
        real(dp), intent(in) :: actual          !! Fortran computed criterion
        real(dp), intent(in) :: reference       !! independently recomputed criterion
        real(dp), intent(in) :: tolerance       !! scaled numerical tolerance
        d=abs(actual-reference)/(1.0_dp+abs(reference))
        if (.not.ieee_is_finite(d) .or. d>tolerance) then
            print *, 'Mismatch actual/reference',actual,reference
            error stop 'Internal criterion regression'
        end if
        checks=checks+1
    end subroutine match_value
end program test_arma_order
