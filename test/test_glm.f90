! Golden values from tools/reference_glm.py (statsmodels 0.14.6).
program test_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : glm_binomial, glm_poisson, glm_results
    implicit none
    integer, parameter :: dp=real64, n=96
    integer, parameter :: bernoulli(n) = [ &
        0, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, &
        1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, &
        0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 1, &
        1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, &
        0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0 ]
    integer, parameter :: counts(n) = [ &
        2, 1, 1, 3, 0, 1, 4, 2, 2, 2, 0, 1, 2, 1, 4, 1, &
        7, 1, 1, 0, 2, 3, 0, 1, 2, 0, 3, 3, 1, 3, 0, 2, &
        3, 0, 0, 0, 0, 2, 1, 0, 1, 1, 1, 0, 0, 0, 1, 2, &
        2, 1, 1, 1, 1, 0, 2, 2, 3, 4, 1, 2, 2, 2, 5, 0, &
        3, 5, 3, 7, 5, 3, 2, 3, 4, 3, 0, 4, 2, 2, 2, 1, &
        1, 0, 5, 2, 3, 2, 0, 1, 3, 0, 1, 4, 0, 2, 1, 2 ]
    real(dp) :: x(n,2), xdesign(n,3), t, xnew(2,2)
    real(dp), allocatable :: predictions(:)
    integer :: i
    type(glm_results) :: fit
    real(dp), parameter :: ref_b_params(3) = [ &
        -7.48963968643125977e-01_dp, 1.16494823544095016e+00_dp, -6.71714879171862789e-01_dp ]
    real(dp), parameter :: ref_b_bse(3) = [ &
        4.40713162078763709e-01_dp, 3.60688363416581781e-01_dp, 2.92686363052758580e-01_dp ]
    real(dp), parameter :: ref_b_p(3) = [ &
        8.92369973851147302e-02_dp, 1.23880493955697848e-03_dp, 2.17331877433674277e-02_dp ]
    real(dp), parameter :: ref_p_params(3) = [ &
        1.70023475386254092e-01_dp, 4.76170136931767518e-01_dp, -1.40297912752060772e-01_dp ]
    real(dp), parameter :: ref_p_bse(3) = [ &
        1.66905957575368635e-01_dp, 1.12876157016185516e-01_dp, 1.05944877002614068e-01_dp ]
    real(dp), parameter :: ref_p_p(3) = [ &
        3.08355722824117828e-01_dp, 2.45912986828247454e-05_dp, 1.85418747259879613e-01_dp ]
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin((t+4.0_dp)/9.0_dp)+t/60.0_dp
        x(i,2)=cos(t/7.0_dp)+t/100.0_dp
    end do
    xdesign(:,1)=1.0_dp
    xdesign(:,2:)=x
    xnew=reshape([0.4_dp,-0.2_dp,0.2_dp,-0.6_dp],[2,2])

    fit=glm_binomial(real(bernoulli,dp),x,add_intercept=.true.)
    if (fit%status/=0 .or. .not. fit%converged) then
        print *, trim(fit%message)
        error stop 'Binomial GLM failed'
    end if
    call check_array('logistic coefficients',fit%params,ref_b_params)
    call check_array('logistic bse',fit%bse,ref_b_bse)
    call check_array('logistic p values',fit%pvalues,ref_b_p)
    call check('logistic llf',fit%llf,-5.45072292421789513e+01_dp)
    call check('logistic aic',fit%aic,1.15014458484357903e+02_dp)
    call check('logistic bic_llf',fit%bic_llf,1.22707503058761404e+02_dp)
    call check('logistic deviance',fit%deviance,1.09014458484357903e+02_dp)
    call check('logistic pearson',fit%pearson_chi2,9.30896678734444123e+01_dp)
    predictions=fit%predict(xnew)
    call check_array('logistic predict',predictions,[3.97156396456283478e-01_dp,3.59180060404496904e-01_dp])
    if (fit%iterations<1 .or. fit%iterations>100) error stop 'Binomial iterations invalid'

    fit=glm_binomial(real(bernoulli,dp),xdesign)
    if (fit%status/=0) error stop 'Binomial with explicit constant failed'
    call check_array('explicit logistic coefficients',fit%params,ref_b_params)
    fit=glm_binomial(real(bernoulli,dp),x,add_intercept=.true.,max_iter=1)
    if (fit%status==0) error stop 'Nonconverged logistic fit must not report success'
    fit=glm_binomial(real(counts,dp),x,add_intercept=.true.)
    if (fit%status==0) error stop 'Invalid binomial response accepted'

    fit=glm_poisson(real(counts,dp),x,add_intercept=.true.)
    if (fit%status/=0 .or. .not. fit%converged) then
        print *, trim(fit%message)
        error stop 'Poisson GLM failed'
    end if
    call check_array('poisson coefficients',fit%params,ref_p_params)
    call check_array('poisson bse',fit%bse,ref_p_bse)
    call check_array('poisson p values',fit%pvalues,ref_p_p)
    call check('poisson llf',fit%llf,-1.54514503041947108e+02_dp)
    call check('poisson aic',fit%aic,3.15029006083894217e+02_dp)
    call check('poisson bic_llf',fit%bic_llf,3.22722050658297746e+02_dp)
    call check('poisson deviance',fit%deviance,1.13282142514481478e+02_dp)
    call check('poisson pearson',fit%pearson_chi2,9.92462367881210099e+01_dp)
    predictions=fit%predict(xnew)
    call check_array('poisson predict',predictions,[1.39435500676338564e+00_dp,1.17230066182858961e+00_dp])
    if (fit%iterations<1 .or. fit%iterations>100) error stop 'Poisson iterations invalid'
    fit=glm_poisson(real(counts,dp),xdesign)
    if (fit%status/=0) error stop 'Poisson with explicit constant failed'
    call check_array('explicit poisson coefficients',fit%params,ref_p_params)
    fit=glm_poisson(-real(counts,dp),x,add_intercept=.true.)
    if (fit%status==0) error stop 'Negative Poisson counts accepted'
    print *, 'test_glm: PASS'
contains
    subroutine check(label, got, expected)
        character(len=*), intent(in) :: label !! test name
        real(dp), intent(in) :: got           !! actual value
        real(dp), intent(in) :: expected      !! Python reference
        if (.not. ieee_is_finite(got)) error stop 'GLM returned nonfinite value'
        if (abs(got-expected)>1.0e-6_dp*max(abs(expected),1.0e-8_dp)) then
            print *, trim(label),got,expected
            error stop 'GLM mismatch with statsmodels'
        end if
    end subroutine check
    subroutine check_array(label, got, expected)
        character(len=*), intent(in) :: label !! test name
        real(dp), intent(in) :: got(:)        !! actual array
        real(dp), intent(in) :: expected(:)   !! Python reference values
        integer :: j
        if (size(got)/=size(expected)) error stop 'GLM array shape mismatch'
        do j=1,size(got)
            call check(label,got(j),expected(j))
        end do
    end subroutine check_array
end program test_glm
