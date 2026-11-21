! Numerical reference points computed by tools/reference_diagnostics.py
! from Python statsmodels 0.14.6, scipy 1.17.0 and NumPy 2.x.
program test_diagnostics
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : ols, regression_results, hypothesis_results, diagnostic_results, normality_results, &
        het_breuschpagan, het_white, acorr_breusch_godfrey, jarque_bera
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80
    integer :: i, k
    real(dp) :: x(n,2), xdesign(n,3), y(n), innov(n), epsilon(n), t
    real(dp) :: r(3), constraints(2,3), target(2)
    type(regression_results) :: fit
    type(hypothesis_results) :: hypothesis
    type(diagnostic_results) :: diagnostic
    type(normality_results) :: jb
    character(len=12), parameter :: cts(2)=[character(len=12)::'nonrobust','HC3']
    real(dp), parameter :: ref_t(2)=[3.42948218227749848e+01_dp,3.37143683192603092e+01_dp]
    real(dp), parameter :: ref_t_p(2)=[2.12654108175206479e-48_dp,3.56006665648434161e-249_dp]
    real(dp), parameter :: ref_t_sd(2)=[1.84669279083377880e-02_dp,1.87848692946939420e-02_dp]
    real(dp), parameter :: ref_f(2)=[6.75804156536598043e+02_dp,6.16126298740351217e+02_dp]
    real(dp), parameter :: ref_f_p(2)=[1.46465642258512886e-49_dp,4.21201896388681108e-48_dp]
    real(dp), parameter :: ref_w(2)=[1.35160831307319609e+03_dp,1.23225259748070243e+03_dp]
    real(dp), parameter :: ref_w_p(2)=[3.17675680476104039e-294_dp,2.62874404330711014e-268_dp]
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin((t+4.0_dp)/9.0_dp)+t/60.0_dp
        x(i,2)=cos(t/7.0_dp)+t/100.0_dp
        innov(i)=(0.10_dp+0.04_dp*abs(x(i,1)))*(sin(2.13_dp*t)+0.35_dp*cos(0.23_dp*t))
        epsilon(i)=innov(i)
        if (i>1) epsilon(i)=epsilon(i)+0.3_dp*epsilon(i-1)
        y(i)=1.3_dp+0.7_dp*x(i,1)-0.2_dp*x(i,2)+epsilon(i)
    end do
    xdesign(:,1)=1.0_dp
    xdesign(:,2:3)=x
    r=[0.0_dp,1.0_dp,-1.0_dp]
    constraints(1,:)=[0.0_dp,1.0_dp,-1.0_dp]
    constraints(2,:)=[0.0_dp,1.0_dp,1.0_dp]
    target=[0.25_dp,0.30_dp]
    do k=1,2
        fit=ols(y,x,add_intercept=.true.,cov_type=trim(cts(k)))
        if (fit%status/=0) error stop 'OLS fit failed'
        if (size(fit%exog,2)/=3) error stop 'fit must preserve design matrix'
        call assert_close('coeff intercept',fit%params(1),1.30322931676476395e+00_dp,1.0e-9_dp)
        hypothesis=fit%t_test(r,q=0.25_dp)
        if (hypothesis%status/=0) then
            print *,trim(hypothesis%message)
            error stop 't_test failed'
        end if
        call assert_close('t effect',hypothesis%effect,8.83320002230475132e-01_dp,1.0e-9_dp)
        call assert_close('t sd',hypothesis%sd,ref_t_sd(k),1.0e-9_dp)
        call assert_close('t statistic',hypothesis%statistic,ref_t(k),1.0e-9_dp)
        call assert_close('t p-value',hypothesis%pvalue,ref_t_p(k),2.0e-8_dp)
        hypothesis=fit%f_test(constraints,target)
        if (hypothesis%status/=0) then
            print *,trim(hypothesis%message)
            error stop 'f_test failed'
        end if
        call assert_close('F statistic',hypothesis%statistic,ref_f(k),1.0e-8_dp)
        call assert_close('F p-value',hypothesis%pvalue,ref_f_p(k),1.0e-7_dp)
        hypothesis=fit%wald_test(constraints,target)
        if (hypothesis%status/=0) error stop 'wald_test failed'
        call assert_close('Wald chi square',hypothesis%statistic,ref_w(k),1.0e-8_dp)
        call assert_close('Wald p-value',hypothesis%pvalue,ref_w_p(k),1.0e-7_dp)
        if (k/=1) cycle
        diagnostic=het_breuschpagan(fit%resid,fit%exog)
        call check_diag('BP Koenker',diagnostic,[ &
            5.16820863568413280e+00_dp,7.54636407765576084e-02_dp, &
            2.65897727217475399e+00_dp,7.64455055820245089e-02_dp])
        diagnostic=het_breuschpagan(fit%resid,fit%exog,robust=.false.)
        call check_diag('BP original',diagnostic,[ &
            3.61927166599456029e+00_dp,1.63713745092213536e-01_dp, &
            2.65897727217475266e+00_dp,7.64455055820245644e-02_dp])
        diagnostic=het_white(fit%resid,fit%exog)
        call check_diag('White',diagnostic,[ &
            5.56047682279523947e+00_dp,3.51359940934957926e-01_dp, &
            1.10552907198860595e+00_dp,3.64847155563901571e-01_dp])
        diagnostic=acorr_breusch_godfrey(fit,3)
        call check_diag('BG3',diagnostic,[ &
            6.86448716959520908e+01_dp,8.32517779679423151e-15_dp, &
            1.49116779939557290e+02_dp,2.73146588559730023e-31_dp])
        jb=jarque_bera(fit%resid)
        if (jb%status/=0) error stop 'Jarque-Bera failed'
        call assert_close('JB stat',jb%statistic,1.45407572912258876e+00_dp,1.0e-9_dp)
        call assert_close('JB p',jb%pvalue,4.83338586071136445e-01_dp,1.0e-9_dp)
        call assert_close('JB skew',jb%skew,-1.38682041294817815e-01_dp,1.0e-9_dp)
        call assert_close('JB kurtosis',jb%kurtosis,2.40059038677546521e+00_dp,1.0e-9_dp)
        hypothesis=fit%t_test([0.0_dp,0.0_dp,0.0_dp])
        if (hypothesis%status==0) error stop 'zero restriction must fail'
        hypothesis=fit%f_test(constraints(:,1:2))
        if (hypothesis%status==0) error stop 'restriction dimension mismatch must fail'
        hypothesis=fit%f_test(reshape([0.0_dp,0.0_dp, 1.0_dp,2.0_dp, -1.0_dp,-2.0_dp],[2,3]))
        if (hypothesis%status==0) error stop 'dependent constraints must fail'
        diagnostic=het_breuschpagan(fit%resid,x)
        if (diagnostic%status==0) error stop 'BP requires constant column'
        diagnostic=het_white(fit%resid,x)
        if (diagnostic%status==0) error stop 'White requires constant column'
        diagnostic=acorr_breusch_godfrey(fit,0)
        if (diagnostic%status==0) error stop 'BG requires positive nlags'
        jb=jarque_bera([1.0_dp,1.0_dp,1.0_dp])
        if (jb%status==0) error stop 'JB constant input must fail'
    end do
    fit=ols(y,x)
    if (fit%status/=0) error stop 'no-intercept OLS failed'
    diagnostic=acorr_breusch_godfrey(fit,2)
    call check_diag('BG2 no-const',diagnostic,[ &
        7.81227895733934901e+01_dp,1.08605492333044919e-17_dp, &
        2.28926029320866231e+00_dp,1.08380858433425417e-01_dp])
    print *, 'test_diagnostics: PASS'
contains
    subroutine assert_close(name,actual,expected,tol)
        character(len=*), intent(in) :: name      !! check label
        real(dp), intent(in) :: actual           !! computed value
        real(dp), intent(in) :: expected         !! Python reference
        real(dp), intent(in) :: tol              !! relative tolerance
        if (.not. ieee_is_finite(actual)) then
            print *,trim(name), ' nonfinite result'
            error stop 'reference mismatch'
        end if
        if (abs(actual-expected)>tol*max(abs(expected),1.0e-300_dp)) then
            print *,trim(name), ' actual, expected:',actual,expected
            error stop 'reference mismatch'
        end if
    end subroutine assert_close

    subroutine check_diag(name,result,expected)
        character(len=*), intent(in) :: name            !! diagnostic name
        type(diagnostic_results), intent(in) :: result  !! Fortran test values
        real(dp), intent(in) :: expected(4)            !! statsmodels reference values
        if (result%status/=0) then
            print *,trim(name),trim(result%message)
            error stop 'diagnostic computation failed'
        end if
        call assert_close(trim(name)//' LM',result%lm,expected(1),1.0e-8_dp)
        call assert_close(trim(name)//' LM p',result%lm_pvalue,expected(2),1.0e-8_dp)
        call assert_close(trim(name)//' F',result%fvalue,expected(3),1.0e-8_dp)
        call assert_close(trim(name)//' F p',result%f_pvalue,expected(4),1.0e-8_dp)
    end subroutine check_diag
end program test_diagnostics
