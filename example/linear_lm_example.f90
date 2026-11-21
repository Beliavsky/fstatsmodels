! SPDX-License-Identifier: MIT
program linear_lm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : linear_lm, diagnostic_results
    implicit none
    integer, parameter :: dp = real64
    integer :: i
    real(dp) :: x(100,3), residuals(100), t
    type(diagnostic_results) :: squared, cubed

    do i=1,100
        t=real(i-1,dp)/99.0_dp
        x(i,:)=[1.0_dp,2.0_dp*t-1.0_dp,sin(4.0_dp*t)]
        residuals(i)=0.3_dp*x(i,2)**2+0.2_dp*x(i,3)**2+0.12_dp*cos(real(11*i,dp))
    end do
    squared=linear_lm(residuals,x)
    cubed=linear_lm(residuals,x,func=cube_transform)
    if (squared%status/=0 .or. cubed%status/=0) error stop 'linear_lm example failed'
    print '(a,f12.6,a,es12.4)', 'Squared alternative: LM=',squared%lm,' p=',squared%lm_pvalue
    print '(a,f12.6,a,es12.4)', 'Squared alternative: F =',squared%fvalue,' p=',squared%f_pvalue
    print '(a,f12.6,a,es12.4)', 'Cubic alternative: LM  =',cubed%lm,' p=',cubed%lm_pvalue
contains
    function cube_transform(x) result(z)
        real(dp), intent(in) :: x(:,:)  !! original predictors other than the first
        real(dp), allocatable :: z(:,:) !! custom nonlinear predictors
        z=x**3
    end function cube_transform
end program linear_lm_example
