! SPDX-License-Identifier: MIT
! Frozen Python statsmodels 0.14.6 KernelReg/KDEMultivariate CV bandwidth references.
program test_kernel_bandwidth_cv
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: kernel_reg_fit, kernel_reg_results, &
        kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, nreg=42, nkde=38
    real(dp) :: x(nreg,1), y(nreg), sample(nkde,2), ireal
    real(dp), allocatable :: pred(:)
    type(kernel_reg_results) :: reg
    type(kde_multivariate_results) :: kde
    integer :: i

    do i=1,nreg
        ireal=real(i,dp)
        x(i,1)=-2.0_dp+4.0_dp*real(mod(17*(i-1),nreg),dp)/real(nreg-1,dp)
        y(i)=sin(1.4_dp*x(i,1))+0.12_dp*x(i,1)**2+0.22_dp*cos(0.7_dp*ireal)
    end do
    reg=kernel_reg_fit(y,x,reg_type='lc',bw_method='cv_ls')
    call check_status('KernelReg lc CV',reg%status,reg%message)
    call check('KernelReg lc CV bandwidth',reg%bw(1),0.22218080580464888_dp,4.0e-3_dp)
    call check('KernelReg lc CV criterion',reg%cv_score,0.042991086311557028_dp,2.0e-5_dp)
    if (reg%cv_iterations<2 .or. reg%bw_method/='cv_ls') error stop 'lc CV metadata'

    reg=kernel_reg_fit(y,x,reg_type='ll',bw_method='cv_ls')
    call check_status('KernelReg ll CV',reg%status,reg%message)
    call check('KernelReg ll CV bandwidth',reg%bw(1),0.26548084805251548_dp,4.0e-3_dp)
    call check('KernelReg ll CV criterion',reg%cv_score,0.037750407224734522_dp,2.0e-5_dp)
    pred=reg%predict(x(1:3,:))
    if (size(pred)/=3 .or. .not.all(ieee_is_finite(pred))) error stop 'Bad CV regression predictions'

    do i=1,nkde
        ireal=real(i,dp)
        sample(i,1)=-1.0_dp+0.08_dp*ireal+0.37_dp*sin(0.42_dp*ireal)
        sample(i,2)=0.75_dp*cos(0.27_dp*ireal)+0.022_dp*ireal
    end do
    kde=kde_multivariate_fit(sample,bw_method='cv_ml')
    call check_status('KDE CV ML',kde%status,kde%message)
    call check('KDE CV ML bw1',kde%bw(1),0.14553900439651962_dp,5.0e-3_dp)
    call check('KDE CV ML bw2',kde%bw(2),0.15313041112330888_dp,5.0e-3_dp)
    call check('KDE CV ML criterion',kde%cv_score,-91.870914830616286_dp,3.0e-5_dp)
    if (kde%cv_iterations<2 .or. kde%bw_method/='cv_ml') error stop 'KDE CV ML metadata'
    pred=kde%pdf(sample(1:2,:))
    if (size(pred)/=2 .or. any(pred<0.0_dp)) error stop 'KDE CV ML density'

    kde=kde_multivariate_fit(sample,bw_method='cv_ls')
    call check_status('KDE CV LS',kde%status,kde%message)
    call check('KDE CV LS bw1',kde%bw(1),0.11165242836013548_dp,5.0e-3_dp)
    call check('KDE CV LS bw2',kde%bw(2),0.16445605321946785_dp,5.0e-3_dp)
    call check('KDE CV LS criterion',kde%cv_score,-0.42581882305714885_dp,3.0e-5_dp)

    reg=kernel_reg_fit(y,x,bw=[0.5_dp])
    call check_status('KernelReg original fixed bandwidth',reg%status,reg%message)
    if (reg%bw_method/='user-specified' .or. reg%bw(1)/=0.5_dp) &
        error stop 'KernelReg fixed bandwidth backward compatibility'
    kde=kde_multivariate_fit(sample,bw=[0.3_dp,0.4_dp])
    call check_status('KDE original fixed bandwidth',kde%status,kde%message)
    if (kde%bw_method/='user-specified') error stop 'KDE fixed bandwidth backward compatibility'
    reg=kernel_reg_fit(y,x,bw=[0.5_dp],bw_method='cv_ls')
    if (reg%status==0) error stop 'Ambiguous KernelReg CV settings accepted'
    kde=kde_multivariate_fit(sample,bw=[0.3_dp,0.4_dp],bw_method='cv_ml')
    if (kde%status==0) error stop 'Ambiguous KDE CV settings accepted'
    print *, 'test_kernel_bandwidth_cv: PASS'
contains
    subroutine check_status(label,status,message)
        character(len=*), intent(in) :: label    !! name of check
        integer, intent(in) :: status            !! fit status
        character(len=*), intent(in) :: message  !! fit diagnostic
        if (status/=0) then
            print *, label, trim(message)
            error stop 'CV bandwidth fitting failed'
        end if
    end subroutine check_status
    subroutine check(label,actual,expected,tol)
        character(len=*), intent(in) :: label    !! name of check
        real(dp), intent(in) :: actual           !! computed value
        real(dp), intent(in) :: expected         !! statsmodels reference
        real(dp), intent(in) :: tol              !! relative error tolerance, with floor 1
        if (.not.ieee_is_finite(actual)) error stop 'Nonfinite CV statistic'
        if (abs(actual-expected)>tol*max(1.0_dp,abs(expected))) then
            print *, label, actual, expected
            error stop 'CV bandwidth Python reference mismatch'
        end if
    end subroutine check
end program test_kernel_bandwidth_cv
