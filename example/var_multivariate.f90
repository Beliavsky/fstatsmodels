program var_multivariate
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : var_fit, var_results, &
        var_select_order, var_order_results, granger_causality_results
    implicit none
    integer, parameter :: dp=real64, n=150
    real(dp) :: y(n,2), t
    real(dp), allocatable :: predictions(:,:), irfs(:,:,:), shares(:,:,:)
    type(var_results) :: fit
    type(var_order_results) :: selection
    type(granger_causality_results) :: gc
    integer :: i

    y=0.0_dp
    do i=2,n
        t=real(i,dp)
        y(i,1)=0.20_dp+0.55_dp*y(i-1,1)+0.12_dp*y(i-1,2)+ &
                    0.5_dp*sin(.371_dp*t*t)
        y(i,2)=-0.10_dp+0.25_dp*y(i-1,1)+0.30_dp*y(i-1,2)+ &
                     0.4_dp*cos(.251_dp*t*t)
    end do
    fit=var_fit(y,lags=1,trend='c')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'VAR fit failed'
    end if
    predictions=fit%forecast(4)
    irfs=fit%irf(5,orth=.true.)
    shares=fit%fevd(5)
    gc=fit%granger_causality([2],[1])
    selection=var_select_order(y,maxlags=3,ic='bic')
    if (selection%status/=0) then
        print *,trim(selection%message)
        error stop 'VAR selection failed'
    end if

    print '(a,i0)','VAR lag order: ',fit%k_ar
    print '(a,2f12.6)','First-step forecast: ',predictions(1,:)
    print '(a,2f12.6)','First-step orthogonalized shock response: ',irfs(:,1,1)
    print '(a,2f12.6)','FEVD for second series at horizon 5: ',shares(2,5,:)
    print '(a,f12.6)','Granger F statistic: ',gc%statistic
    print '(a,i0)','BIC selected lag: ',selection%selected_lag
end program var_multivariate
