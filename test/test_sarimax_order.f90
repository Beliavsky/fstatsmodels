program test_sarimax_order
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: sarimax_mle, sarimax_results, &
        sarimax_select_order, sarimax_order_selection_results
    implicit none
    integer, parameter :: dp=real64, n=180
    real(dp) :: e(n), z(n), y(n), t
    type(sarimax_order_selection_results) :: choice, choice2
    type(sarimax_results) :: direct
    integer :: i
    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.91_dp*t*t)+0.55_dp*cos(0.357_dp*t*t)+0.23_dp*sin(2.35_dp*t)
        z(i)=e(i)
        if (i>4) z(i)=z(i)+0.70_dp*z(i-4)
        y(i)=z(i)
        if (i>4) y(i)=y(i)+y(i-4)
    end do
    choice=sarimax_select_order(y,[0,0,0],[1,1,1,4],ic='bic', &
        initialization='diffuse',max_iter=200)
    print '(a,i0,a,i0,a,*(i0,1x))', 'status=',choice%status, &
        ' converged=',choice%converged,' order: ',choice%selected_seasonal_order
    print '(a,f14.6)','best BIC ',choice%criterion_value
    if (choice%status/=0) then
        print *,trim(choice%message)
        error stop 'SARIMAX order search failed'
    end if
    if (choice%attempted/=4) error stop 'expected 4 candidates'
    if (choice%converged<2) error stop 'expected multiple converged fits'
    if (any(choice%selected_seasonal_order/=[1,1,0,4])) error stop 'wrong seasonal lag order'
    if (abs(choice%criterion_value-choice%fit%bic)>1.0e-10_dp) error stop 'BIC mismatch'
    if (abs(choice%criterion_value-450.8899042544_dp)>3.0e-3_dp) error stop 'BIC reference mismatch'
    if (.not.choice%fit%diffuse_initialized) error stop 'best fit not diffuse'
    direct=sarimax_mle(y,[0,0,0],[1,1,0,4],max_iter=200,initialization='diffuse')
    if (direct%status/=0) error stop 'direct model failed'
    if (abs(direct%bic-choice%criterion_value)>1.0e-7_dp) error stop 'best fit inconsistency'
    choice2=sarimax_select_order(y,[0,0,0],[1,1,1,4],ic='hqic', &
        initialization='diffuse',max_iter=200)
    if (choice2%status/=0) error stop 'HQIC search failed'
    if (any(choice2%selected_seasonal_order/=[1,1,0,4])) error stop 'incorrect HQIC choice'
    if (abs(choice2%criterion_value-439.4998022179_dp)>3.0e-3_dp) error stop 'HQIC reference mismatch'
    choice2=sarimax_select_order(y,[0,0,0],[1,1,1,4],ic='aic', &
        initialization='diffuse',max_iter=200)
    if (choice2%status/=0) error stop 'AIC search failed'
    if (any(choice2%selected_seasonal_order/=[1,1,1,4])) error stop 'incorrect AIC choice'
    if (abs(choice2%criterion_value-431.6006659010_dp)>3.0e-3_dp) error stop 'AIC reference mismatch'
    choice2=sarimax_select_order(y,[0,0,0],[1,1,1,4],ic='unknown')
    if (choice2%status==0) error stop 'invalid IC was accepted'
    print '(a)','test_sarimax_order PASSED'
end program test_sarimax_order
