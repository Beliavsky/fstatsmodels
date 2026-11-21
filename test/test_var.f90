! Reference values from tools/reference_var.py using statsmodels 0.14.6.
program test_var
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : var_fit, var_select_order, var_results, &
        var_order_results, granger_causality_results
    implicit none
    integer, parameter :: dp=real64, n=220, k=3
    real(dp) :: y(n,k), e(k), t, a(k,k), b(k,k), c(k)
    real(dp), allocatable :: forecast(:,:), fcv(:,:,:), irf(:,:,:), ortho(:,:,:)
    real(dp), allocatable :: fevd(:,:,:), interval(:,:,:)
    real(dp) :: expected(7,3)
    integer :: i, j, h
    type(var_results) :: fit, no_constant, linear_trend, quadratic_trend, invalid, zero_lag
    type(var_order_results) :: choice
    type(granger_causality_results) :: test

    a(1,:)=[.52_dp,.10_dp,-.08_dp]
    a(2,:)=[.07_dp,.34_dp,.13_dp]
    a(3,:)=[-.06_dp,.15_dp,.38_dp]
    b(1,:)=[-.20_dp,.05_dp,.03_dp]
    b(2,:)=[.02_dp,-.12_dp,-.06_dp]
    b(3,:)=[.10_dp,.02_dp,-.18_dp]
    c=[.23_dp,-.14_dp,.31_dp]
    y=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(1)=.58_dp*sin(.73_dp*t*t)+.16_dp*cos(1.37_dp*t)+.08_dp*sin(2.13_dp*t*t)
        e(2)=.47_dp*cos(.33_dp*t*t)+.15_dp*sin(1.21_dp*t)+.21_dp*e(1)
        e(3)=.33_dp*sin(.17_dp*t*t)+.31_dp*cos(1.80_dp*t)+.15_dp*e(1)-.10_dp*e(2)
        y(i,:)=c+e
        if (i>=2) y(i,:)=y(i,:)+matmul(a,y(i-1,:))
        if (i>=3) y(i,:)=y(i,:)+matmul(b,y(i-2,:))
    end do
    fit=var_fit(y,lags=2)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'VAR(2) fit failed'
    end if
    expected(:,1)=[.2991737022358_dp,.5846008261189_dp,.1052847132252_dp, &
       -.1025311234546_dp,-.3224932093809_dp,.1371720591633_dp,-.0428422356741_dp]
    expected(:,2)=[-.0641938607774_dp,-.0183913857039_dp,.4243843598865_dp, &
        .0448833427225_dp,.0317126058817_dp,-.2457245527512_dp,-.0581639670668_dp]
    expected(:,3)=[.4970415997920_dp,-.0420501250063_dp,.1120342584793_dp, &
        .1555710862531_dp,.1547645855740_dp,.1532348964333_dp,-.4308487460084_dp]
    call assert_close('VAR coefficients',maxval(abs(fit%params-expected)),2.0e-9_dp)
    call assert_close('unbiased sigma(1,1)',fit%sigma_u(1,1)-.2035065008900_dp,2.0e-9_dp)
    call assert_close('unbiased sigma(3,2)',fit%sigma_u(3,2)+.0057273141949_dp,2.0e-9_dp)
    call assert_close('loglikelihood',fit%llf+254.321716090417_dp,2.0e-8_dp)
    call assert_close('aic',fit%aic+5.9877438956462_dp,2.0e-9_dp)
    call assert_close('bic',fit%bic+5.6617145547354_dp,2.0e-9_dp)
    call assert_close('hqic',fit%hqic+5.8560558743987_dp,2.0e-9_dp)
    call assert_close('fpe',fit%fpe-.0025094852165_dp,2.0e-9_dp)
    if (fit%nobs/=218 .or. fit%df_resid/=211) error stop 'wrong VAR dimensions'

    forecast=fit%forecast(4)
    call assert_close('forecast(1,1)',forecast(1,1)-.9898127035443_dp,2.0e-9_dp)
    call assert_close('forecast(2,2)',forecast(2,2)+.1629294459575_dp,2.0e-9_dp)
    call assert_close('forecast(3,3)',forecast(3,3)-.3560479907674_dp,2.0e-9_dp)
    call assert_close('forecast(4,1)',forecast(4,1)-.1284975344169_dp,2.0e-9_dp)
    fcv=fit%forecast_cov(4)
    call assert_close('forecast covariance h=1',fcv(1,1,1)-.20350650089003_dp,2.0e-9_dp)
    call assert_close('forecast covariance h=3',fcv(2,2,3)-.15486074698698_dp,2.0e-9_dp)
    call assert_close('forecast covariance h=4',fcv(1,3,4)-.04925103242493_dp,2.0e-9_dp)
    irf=fit%irf(4)
    call assert_close('IRF impact identity',irf(3,3,1)-1.0_dp,2.0e-9_dp)
    call assert_close('IRF horizon 2',irf(3,1,3)-.1215797988729_dp,2.0e-9_dp)
    call assert_close('IRF horizon 4',irf(1,2,5)+.0371823718201_dp,2.0e-9_dp)
    ortho=fit%irf(4,orth=.true.)
    call assert_close('Cholesky impact',ortho(1,1,1)-.45111694812989_dp,2.0e-9_dp)
    call assert_close('orth IRF horizon 3',ortho(2,2,4)+.04315124324817_dp,2.0e-9_dp)
    fevd=fit%fevd(4)
    call assert_close('FEVD first',fevd(2,1,1)-.0630112821892_dp,2.0e-9_dp)
    call assert_close('FEVD fourth',fevd(3,4,3)-.8296277994395_dp,2.0e-9_dp)
    do h=1,4
        do j=1,k
            call assert_close('FEVD sum-to-one',sum(fevd(j,h,:))-1.0_dp,2.0e-12_dp)
        end do
    end do
    interval=fit%forecast_interval(4)
    if (any(shape(interval)/=[4,3,2])) error stop 'forecast interval dimensions'
    if (.not.all(interval(:,:,1)<forecast)) error stop 'lower interval is not below mean'
    if (.not.all(interval(:,:,2)>forecast)) error stop 'upper interval is not above mean'
    if (size(fit%forecast(1,history=y(n-1:n,:)),1)/=1) error stop 'forecast history override'
    call assert_close('history forecast equivalence', &
        maxval(abs(fit%forecast(4,history=y(n-1:n,:))-forecast)),2.0e-9_dp)

    test=fit%granger_causality([1,3],[2])
    if (test%status/=0) then
        print *, trim(test%message)
        error stop 'Granger F failed'
    end if
    if (test%df_num/=4 .or. test%df_denom/=633) error stop 'Granger F degrees of freedom'
    call assert_close('Granger F',test%statistic-4.077769791603908_dp,2.0e-8_dp)
    call assert_close('Granger pvalue',test%pvalue-.002849799100503299_dp,2.0e-9_dp)
    test=fit%granger_causality([1,3],[2],kind='wald')
    if (test%status/=0) error stop 'Granger Wald failed'
    call assert_close('Granger chi2',test%statistic-16.31107916641563_dp,2.0e-8_dp)
    call assert_close('Granger chi2 pvalue',test%pvalue-.002628924456906335_dp,2.0e-9_dp)

    choice=var_select_order(y,5,ic='bic')
    if (choice%status/=0) then
        print *, trim(choice%message)
        error stop 'VAR selection failed'
    end if
    if (choice%selected_lag/=2 .or. choice%fit%k_ar/=2) error stop 'VAR BIC lag selection'
    if (choice%successful/=6) error stop 'VAR BIC candidates'
    choice=var_select_order(y,5,ic='aic')
    if (choice%selected_lag/=3) error stop 'VAR AIC selection'
    choice=var_select_order(y,5,ic='hqic')
    if (choice%selected_lag/=3) error stop 'VAR HQIC selection'
    choice=var_select_order(y,5,ic='fpe')
    if (choice%selected_lag/=3) error stop 'VAR FPE selection'

    zero_lag=var_fit(y,0,trend='c')
    if (zero_lag%status/=0) error stop 'zero-lag VAR failed'
    do j=1,k
        call assert_close('VAR(0) mean',zero_lag%params(1,j)-sum(y(:,j))/real(n,dp),2.0e-9_dp)
    end do
    if (any(shape(zero_lag%irf(0))/=[3,3,1])) error stop 'VAR(0) IRF shape'
    if (any(shape(zero_lag%forecast_cov(0))/=[3,3,0])) error stop 'VAR(0) empty forecast covariance'
    no_constant=var_fit(y,2,trend='n')
    if (no_constant%status/=0) error stop 'VAR n fit'
    call assert_close('VAR n coef',no_constant%params(1,1)-.6354755031990_dp,2.0e-9_dp)
    linear_trend=var_fit(y,2,trend='ct')
    if (linear_trend%status/=0) error stop 'VAR ct fit'
    call assert_close('VAR trend',linear_trend%params(2,1)-.00019816329499692_dp,2.0e-9_dp)
    quadratic_trend=var_fit(y,2,trend='ctt')
    if (quadratic_trend%status/=0) error stop 'VAR ctt fit'
    call assert_close('VAR quadratic',quadratic_trend%params(3,1)+.000017171883813608_dp,2.0e-9_dp)
    invalid=var_fit(y,1000)
    if (invalid%status==0) error stop 'accepted excessive lags'
    invalid=var_fit(y,-1)
    if (invalid%status==0) error stop 'accepted negative lags'
    invalid=var_fit(y,1,trend='bad')
    if (invalid%status==0) error stop 'accepted invalid trend'
    test=fit%granger_causality([0],[2])
    if (test%status==0) error stop 'accepted invalid causality indices'
    print '(a)','test_var PASSED'
contains
    subroutine assert_close(name, error, tol)
        character(len=*), intent(in) :: name   !! failure label
        real(dp), intent(in) :: error          !! numerical deviation
        real(dp), intent(in) :: tol            !! absolute tolerance
        if (.not.ieee_is_finite(error) .or. abs(error)>tol) then
            print *, name, ' deviation=', error, ' tolerance=',tol
            error stop 'VAR numerical mismatch'
        end if
    end subroutine assert_close
end program test_var
