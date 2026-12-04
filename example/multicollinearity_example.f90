! SPDX-License-Identifier: MIT
program multicollinearity_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : vif, vif_ridge, collinear_index, multicol_success
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(8,4), factors(3), values(4), ridge(3,4)
    integer, allocatable :: removed(:), retained(:)
    integer :: i, status
    x(:,1) = 1.0_dp
    do i=1,8
        x(i,2) = real(i,dp)
        x(i,3) = real(mod(i,2),dp)
    end do
    x(:,4) = 2.0_dp*x(:,2)+x(:,3)
    values = vif(x,has_constant='skip',status=status)
    if (status/=multicol_success) error stop 'VIF failed'
    print *, 'VIF: ',values
    factors = [0.0_dp,0.01_dp,0.1_dp]
    ridge = vif_ridge(x,factors,has_constant='skip',status=status)
    if (status/=multicol_success) error stop 'Ridge VIF failed'
    do i=1,size(factors)
        print *, 'Ridge penalty: ',factors(i),' VIF: ',ridge(i,:)
    end do
    call collinear_index(x,removed,retained,status=status)
    if (status/=multicol_success) error stop 'Column selection failed'
    print *, 'Removed columns: ',removed
    print *, 'Retained columns: ',retained
    if (size(removed)/=1 .or. size(retained)/=3) error stop 'Unexpected rank'
    if (any(removed/=[4]) .or. any(retained/=[1,2,3])) error stop 'Unexpected columns'
end program multicollinearity_example
