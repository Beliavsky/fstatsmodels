! SPDX-License-Identifier: MIT
! v0.31.0: independent Python statsmodels 0.14.6 QuantReg references.
program test_quantile
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: quantreg_fit, quantreg_results
    implicit none
    integer, parameter :: dp=real64, n=180
    real(dp) :: x(n,2), design(n,3), y(n), t, newx(2,2)
    real(dp), allocatable :: ci(:,:), fitted(:)
    real(dp), parameter :: qset(6) = [0.2_dp, 0.5_dp, 0.8_dp, &
                                     0.2_dp, 0.5_dp, 0.8_dp]
    character(len=6), parameter :: covariance(6) = [character(len=6) :: &
                                      'robust','iid','robust','iid','robust','iid']
    character(len=3), parameter :: kernels(6) = [character(len=3) :: &
                                      'epa','gau','biw','cos','par','epa']
    character(len=11), parameter :: bandwidths(6) = [character(len=11) :: &
                        'hsheather','bofinger','chamberlain','chamberlain','hsheather','hsheather']
    real(dp), parameter :: expected_params(3,6) = reshape([ &
        0.61912226952882587_dp, 1.395106397859277_dp, -0.60942200497268662_dp, &
        0.94430174823702517_dp, 1.309001738247789_dp, -0.59269331839551276_dp, &
        1.1912398945833855_dp, 1.415155466576703_dp, -0.64043899201180809_dp, &
        0.61912226952882587_dp, 1.395106397859277_dp, -0.60942200497268662_dp, &
        0.94430174823702517_dp, 1.309001738247789_dp, -0.59269331839551276_dp, &
        1.1912398945833855_dp, 1.415155466576703_dp, -0.64043899201180809_dp &
    ], [3,6])
    real(dp), parameter :: expected_bse(3,6) = reshape([ &
        0.039982963185477373_dp, 0.056331534614326613_dp, 0.064895912021448843_dp, &
        0.057826495220994964_dp, 0.086672543928024426_dp, 0.086391349286544031_dp, &
        0.043471733218832895_dp, 0.067642821074246892_dp, 0.064506187817147842_dp, &
        0.02720883342763392_dp, 0.040781631352105385_dp, 0.040649322137591454_dp, &
        0.038044203594220859_dp, 0.057022095055652436_dp, 0.056837096359999152_dp, &
        0.04339555596689653_dp, 0.065042904925289483_dp, 0.06483188404713805_dp &
    ], [3,6])
    real(dp), parameter :: expected_h(1,6) = reshape([ &
        0.25924330017816621_dp, 0.39854652132036528_dp, 0.14632355133129277_dp, &
        0.14351204923895275_dp, 0.29089774058659718_dp, 0.26432205896351724_dp &
    ], [1,6])
    real(dp), parameter :: expected_sparsity(1,6) = reshape([ &
        1.1476383691154268_dp, 1.2912758873056573_dp, 1.1892694608646843_dp, &
        0.75947259107931675_dp, 0.84953380911676923_dp, 1.2112880700733675_dp &
    ], [1,6])
    real(dp), parameter :: expected_prsquared(1,6) = reshape([ &
        0.58937694467262491_dp, 0.62158892757762763_dp, 0.63633905421919068_dp, &
        0.58937694467262491_dp, 0.62158892757762763_dp, 0.63633905421919068_dp &
    ], [1,6])
    type(quantreg_results) :: fit
    integer :: i, j

    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/13.0_dp)+0.004_dp*t
        x(i,2)=cos(t/17.0_dp)+0.002_dp*t
        y(i)=0.85_dp+1.35_dp*x(i,1)-0.6_dp*x(i,2) &
            +0.25_dp*sin(t*0.71_dp)+0.32_dp*cos(t*0.29_dp) &
            +0.15_dp*sin(t*0.077_dp)**2+0.18_dp*cos(t*0.91_dp)
    end do
    design(:,1)=1.0_dp
    design(:,2:)=x

    do j=1,6
        fit=quantreg_fit(y,x,q=qset(j),add_intercept=.true.,vcov=trim(covariance(j)), &
             kernel=trim(kernels(j)),bandwidth=trim(bandwidths(j)),max_iter=2000,p_tol=1.0e-9_dp)
        if (fit%status /= 0) then
            print *, 'Reference model',j,': ', trim(fit%message)
            error stop 'Quantile regression did not converge'
        end if
        if (.not. fit%converged .or. .not. fit%inserted_intercept) error stop 'QuantReg metadata mismatch'
        if (fit%nobs /= n .or. fit%df_resid /= n-3) error stop 'QuantReg residual df mismatch'
        call check_vector('params',fit%params,expected_params(:,j),2.0e-6_dp)
        call check_vector('bse',fit%bse,expected_bse(:,j),2.0e-6_dp)
        call check_value('bandwidth',fit%bandwidth,expected_h(1,j),2.0e-7_dp)
        call check_value('sparsity',fit%sparsity,expected_sparsity(1,j),2.0e-6_dp)
        call check_value('prsquared',fit%prsquared,expected_prsquared(1,j),2.0e-7_dp)
        if (.not. all(ieee_is_finite(fit%pvalues)) .or. any(fit%pvalues < 0.0_dp) .or. &
            any(fit%pvalues > 1.0_dp)) error stop 'Invalid quantile p-values'
        if (maxval(abs(fit%resid-(y-fit%fittedvalues))) > 2.0e-12_dp) error stop 'Incorrect residuals'
        ci=fit%conf_int()
        if (size(ci,1) /= 3 .or. size(ci,2) /= 2) error stop 'Confidence interval shape'
        if (any(ci(:,1)>=fit%params) .or. any(ci(:,2)<=fit%params)) error stop 'Confidence intervals invalid'
        if (any(.not.ieee_is_finite(ci))) error stop 'Nonfinite confidence interval'
    end do

    fit=quantreg_fit(y,design,q=0.5_dp, max_iter=2000, p_tol=1.0e-9_dp)
    if (fit%status /= 0 .or. fit%inserted_intercept) error stop 'Explicit intercept fit failed'
    call check_vector('explicit-constant',fit%params,expected_params(:,2),2.0e-6_dp)
    newx(1,:)=[0.1_dp,-0.3_dp]
    newx(2,:)=[0.5_dp,0.2_dp]
    fitted=fit%predict(reshape([1.0_dp, 1.0_dp, 0.1_dp, 0.5_dp, &
                              -0.3_dp, 0.2_dp],[2,3]))
    if (size(fitted) /= 2) error stop 'QuantReg prediction shape'
    if (maxval(abs(fitted - [fit%params(1)+fit%params(2)*0.1_dp-fit%params(3)*0.3_dp, &
                            fit%params(1)+fit%params(2)*0.5_dp+fit%params(3)*0.2_dp])) &
         > 1.0e-11_dp) error stop 'QuantReg prediction value'
    fit=quantreg_fit(y,x,add_intercept=.true.)
    if (fit%status /= 0) error stop 'Default median quantile regression failed'
    fitted=fit%predict(newx)
    if (size(fitted) /= 2) error stop 'Auto-intercept prediction shape'
    if (size(fit%predict(reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp],[1,4]))) /= 0) &
        error stop 'Invalid prediction shape accepted'
    ci=fit%conf_int(alpha=0.1_dp)
    if (size(ci,1) /= 3) error stop 'Custom confidence interval failed'
    ci=fit%conf_int(alpha=2.0_dp)
    if (size(ci,1) /= 0) error stop 'Invalid confidence alpha accepted'

    fit=quantreg_fit(y,x,q=0.0_dp)
    if (fit%status==0) error stop 'q=0 accepted'
    fit=quantreg_fit(y,x,q=1.0_dp)
    if (fit%status==0) error stop 'q=1 accepted'
    fit=quantreg_fit(y,x,vcov='invalid')
    if (fit%status==0) error stop 'Invalid vcov accepted'
    fit=quantreg_fit(y,x,kernel='invalid')
    if (fit%status==0) error stop 'Invalid kernel accepted'
    fit=quantreg_fit(y,x,bandwidth='invalid')
    if (fit%status==0) error stop 'Invalid bandwidth accepted'
    fit=quantreg_fit(y,x,add_intercept=.true.,max_iter=2,p_tol=1.0e-15_dp)
    if (fit%status==0) error stop 'Prematurely stopped IRLS accepted'
    fit=quantreg_fit(y,spread(x(:,1),2,2),add_intercept=.true.)
    if (fit%status==0) error stop 'Rank-deficient design accepted'
    fit=quantreg_fit(y,x(:n-1,:))
    if (fit%status==0) error stop 'Incorrect y/X shapes accepted'

    print *, 'test_quantile: PASS'
contains
    subroutine check_value(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label   !! component label
        real(dp), intent(in) :: actual           !! observed statistic
        real(dp), intent(in) :: expected         !! Python reference
        real(dp), intent(in) :: tolerance        !! relative/absolute tolerance
        if (.not.ieee_is_finite(actual)) error stop 'Nonfinite QuantReg value'
        if (abs(actual-expected)>tolerance*max(1.0_dp,abs(expected))) then
            print *, trim(label),': ',actual,expected
            error stop 'QuantReg disagrees with statsmodels'
        end if
    end subroutine check_value

    subroutine check_vector(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label   !! vector component label
        real(dp), intent(in) :: actual(:)        !! Fortran values
        real(dp), intent(in) :: expected(:)      !! reference values
        real(dp), intent(in) :: tolerance        !! relative/absolute tolerance
        integer :: i
        if (size(actual)/=size(expected)) error stop 'QuantReg vector shape mismatch'
        do i=1,size(actual)
            call check_value(label,actual(i),expected(i),tolerance)
        end do
    end subroutine check_vector
end program test_quantile
