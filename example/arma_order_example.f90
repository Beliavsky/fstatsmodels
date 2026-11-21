! SPDX-License-Identifier: MIT
program arma_order_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_order_select_ic, arma_order_selection_results
    implicit none
    integer, parameter :: dp=real64
    type(arma_order_selection_results) :: selection
    real(dp) :: y(90)
    integer :: t
    y=0.0_dp
    do t=2,size(y)
        y(t)=0.40_dp*y(t-1)+sin(0.91_dp*real(t,dp))+ &
            0.27_dp*cos(0.29_dp*real(t,dp))
    end do
    selection=arma_order_select_ic(y,max_ar=2,max_ma=1,ic='bic',trend='n')
    if (selection%status/=0) error stop trim(selection%message)
    print '(a,2(i0,1x))', 'AIC best (p,q): ',selection%aic_min_order
    print '(a,2(i0,1x))', 'BIC best (p,q): ',selection%bic_min_order
    print '(a,2(i0,1x))', 'HQIC best (p,q): ',selection%hqic_min_order
    print '(a,i0,a,i0)', 'Fitted ',selection%converged,'; failed ',selection%failed
end program arma_order_example
