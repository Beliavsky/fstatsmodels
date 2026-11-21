! Generated reference constants from Python statsmodels by tools/make_test_fixtures.py.
program test_tsa
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite,ieee_is_nan
    use statsmodels, only : acf, acovf, pacf_yw, acorr_ljungbox, durbin_watson, &
        autoreg_fit, autoreg_results, regression_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(24),t
    real(dp), allocatable :: q(:),p(:),c(:),pr(:), pred(:)
    type(autoreg_results) :: ar
    integer :: i
    real(dp), parameter :: expected_acf(7) = [ &
       1.00000000000000000e+00_dp, 8.05110035250782285e-01_dp, 5.46393454942243562e-01_dp, &
       3.60020968857782619e-01_dp, 2.94981962204047377e-01_dp, 2.88646851158498863e-01_dp, &
       2.79901249335806401e-01_dp ]
    real(dp), parameter :: expected_acf_adjusted(7) = [ &
       1.00000000000000000e+00_dp, 8.40114819392120737e-01_dp, 5.96065587209720138e-01_dp, &
       4.11452535837465883e-01_dp, 3.53978354644856885e-01_dp, 3.64606548831788002e-01_dp, &
       3.73201665781075220e-01_dp ]
    real(dp), parameter :: expected_pacf_adjusted(7) = [ &
       1.00000000000000000e+00_dp, 8.40114819392120626e-01_dp, -3.72959477162383479e-01_dp, &
       1.47081505249600203e-01_dp, 2.28754460894475847e-01_dp, 2.51069504437325224e-02_dp, &
       1.28486734526280684e-02_dp ]
    real(dp), parameter :: expected_pacf_mle(7) = [ &
       1.00000000000000000e+00_dp, 8.05110035250782285e-01_dp, -2.89395513297510398e-01_dp, &
       8.00480542580932070e-02_dp, 1.62309932807697649e-01_dp, 3.67710907697275449e-02_dp, &
       6.17602974493631184e-03_dp ]
    real(dp), parameter :: expected_lb_q(6) = [ &
       1.75860066682428666e+01_dp, 2.60538513930029687e+01_dp, 2.99052714483740658e+01_dp, &
       3.26201194187774632e+01_dp, 3.53564252568111002e+01_dp, 3.80723751819756089e+01_dp ]
    real(dp), parameter :: expected_lb_p(6) = [ &
       2.74601561511276876e-05_dp, 2.20028052029968575e-06_dp, 1.44484794688971937e-06_dp, &
       1.42866246466459812e-06_dp, 1.27724875880213562e-06_dp, 1.08735017347009328e-06_dp ]
    real(dp), parameter :: expected_ar_c_params(3) = [ &
       3.82823440628830780e-01_dp, 1.52891150071062198e+00_dp, -6.52672161050566135e-01_dp ]
    real(dp), parameter :: expected_ar_c_bse(3) = [ &
       2.18421133302393156e-01_dp, 1.71124720693218463e-01_dp, 1.80108629695821643e-01_dp ]
    real(dp), parameter :: expected_ar_c_pvalues(3) = [ &
       7.96560945326157954e-02_dp, 4.09073721146976950e-19_dp, 2.90340362000332476e-04_dp ]
    real(dp), parameter :: expected_ar_c_forecast(4) = [ &
       5.52862956934453109e+00_dp, 5.28010920397756234e+00_dp, 4.84726051892597720e+00_dp, &
       4.34767551021227483e+00_dp ]
    real(dp), parameter :: expected_ar_c_sigma2 = 2.40893157754413056e-01_dp
    real(dp), parameter :: expected_ar_c_aic = 3.91184564635719596e+01_dp
    real(dp), parameter :: expected_ar_c_bic = 4.34826262770052239e+01_dp
    real(dp), parameter :: expected_ar_n_params(2) = [ &
       1.60241588877050400e+00_dp, -6.03404209190055330e-01_dp ]
    real(dp), parameter :: expected_ar_n_bse(2) = [ &
       1.77110735662660196e-01_dp, 1.89916175872426457e-01_dp ]
    real(dp), parameter :: expected_ar_n_pvalues(2) = [ &
       1.46229686412815329e-19_dp, 1.48697603777941901e-03_dp ]
    real(dp), parameter :: expected_ar_n_forecast(4) = [ &
       5.78650997433174119e+00_dp, 5.98528825366694228e+00_dp, 6.09931652151535975e+00_dp, &
       6.16209357923822587e+00_dp ]
    real(dp), parameter :: expected_ar_n_sigma2 = 2.74529558327477330e-01_dp
    real(dp), parameter :: expected_ar_n_aic = 3.99939759101749530e+01_dp
    real(dp), parameter :: expected_ar_n_bic = 4.32671032702499048e+01_dp

    do i=1,size(x)
        t=real(i,dp)
        x(i)=0.2_dp*t+sin(0.83_dp*t)+0.23_dp*cos(1.7_dp*t)
    end do
    c=acf(x,6)
    call array_close(c,expected_acf,1.0e-11_dp,'ACF')
    c=acf(x,6,adjusted=.true.)
    call array_close(c,expected_acf_adjusted,1.0e-11_dp,'adjusted ACF')
    pr=pacf_yw(x,6)
    call array_close(pr,expected_pacf_adjusted,1.0e-11_dp,'PACF adjusted')
    pr=pacf_yw(x,6,adjusted=.false.)
    call array_close(pr,expected_pacf_mle,1.0e-11_dp,'PACF mle')
    call acorr_ljungbox(x,6,q,p)
    call array_close(q,expected_lb_q,1.0e-11_dp,'LjungBox statistic')
    call array_close(p,expected_lb_p,1.0e-11_dp,'LjungBox pvalue')
    call acorr_ljungbox(x,3,q,p,model_df=2)
    call ensure(ieee_is_nan(p(1)) .and. ieee_is_nan(p(2)), 'model_df pvalues NaN')
    call ensure(ieee_is_finite(p(3)),'model_df last pvalue')
    call close(durbin_watson([1.0_dp,2.0_dp,3.0_dp]), 2.0_dp/14.0_dp,1.0e-12_dp,'DurbinWatson')
    ar=autoreg_fit(x,2,'c')
    call ensure(ar%status==0,'AR(c) fit')
    call array_close(ar%regression%params,expected_ar_c_params,1.0e-11_dp,'AutoReg c params')
    call array_close(ar%regression%bse,expected_ar_c_bse,1.0e-11_dp,'AutoReg c SE')
    call array_close(ar%regression%pvalues,expected_ar_c_pvalues,1.0e-11_dp,'AutoReg c pvals')
    call close(ar%sigma2,expected_ar_c_sigma2,1.0e-11_dp,'AutoReg c sigma2')
    call close(ar%regression%aic,expected_ar_c_aic,1.0e-11_dp,'AutoReg c AIC')
    call close(ar%regression%bic,expected_ar_c_bic,1.0e-11_dp,'AutoReg c BIC')
    pred=ar%forecast(4)
    call array_close(pred,expected_ar_c_forecast,1.0e-11_dp,'AutoReg c forecast')
    ar=autoreg_fit(x,2,'n')
    call ensure(ar%status==0,'AR(n) fit')
    call array_close(ar%regression%params,expected_ar_n_params,1.0e-11_dp,'AutoReg n params')
    call array_close(ar%regression%bse,expected_ar_n_bse,1.0e-11_dp,'AutoReg n SE')
    call array_close(ar%regression%pvalues,expected_ar_n_pvalues,1.0e-11_dp,'AutoReg n pvals')
    call close(ar%sigma2,expected_ar_n_sigma2,1.0e-11_dp,'AutoReg n sigma2')
    call close(ar%regression%aic,expected_ar_n_aic,1.0e-11_dp,'AutoReg n AIC')
    call close(ar%regression%bic,expected_ar_n_bic,1.0e-11_dp,'AutoReg n BIC')
    pred=ar%forecast(4)
    call array_close(pred,expected_ar_n_forecast,1.0e-11_dp,'AutoReg n forecast')
    print '(a)', 'test_tsa: PASS'
contains
    subroutine close(a,b,tol,label)
        real(dp), intent(in) :: a,b,tol
        character(len=*), intent(in) :: label
        if (.not. ieee_is_finite(a)) then
            print *,trim(label),' non-finite value:',a
            error stop 'nonfinite'
        end if
        if (abs(a-b)>tol*(1.0_dp+abs(b))) then
            print *,trim(label),' actual:',a,' expected:',b
            error stop 'mismatch'
        end if
    end subroutine close
    subroutine array_close(a,b,tol,label)
        real(dp), intent(in) :: a(:),b(:),tol
        character(len=*), intent(in) :: label
        integer :: z
        if (size(a)/=size(b)) error stop 'different sizes'
        do z=1,size(a)
            call close(a(z),b(z),tol,label)
        end do
    end subroutine array_close
    subroutine ensure(valid,label)
        logical, intent(in) :: valid
        character(len=*), intent(in) :: label
        if (.not. valid) then
            print *,trim(label)
            error stop 'assertion failed'
        end if
    end subroutine ensure
end program test_tsa
