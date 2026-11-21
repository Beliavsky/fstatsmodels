! SPDX-License-Identifier: MIT
program lag_polynomials_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : lpol_fima, lpol_fiar, lpol_sdiff, lpol2index, &
        index2lpol, lag_polynomial_sparse
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: ma(:), ar(:), seasonal(:), restored(:)
    type(lag_polynomial_sparse) :: sparse

    ma=lpol_fima(0.4_dp,n=6)
    ar=lpol_fiar(0.4_dp,n=6)
    seasonal=lpol_sdiff(12)
    sparse=lpol2index(seasonal)
    restored=index2lpol(sparse%coefficients,sparse%indices)
    if (sparse%status/=0 .or. size(restored)/=13) error stop 'Lag polynomial reconstruction failed'
    if (any(restored/=seasonal)) error stop 'Lag polynomial values changed'
    print '(a,6(1x,f10.6))','Fractional MA, d=0.4:',ma
    print '(a,6(1x,f10.6))','Fractional AR, d=0.4:',ar
    print '(a,i0,a,2(1x,i0))','Seasonal period 12 has ',size(sparse%indices), &
        ' nonzero coefficients at lags',sparse%indices
end program lag_polynomials_example
