program unitroot_tests
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : zivot_andrews, range_unit_root_test, &
        za_results, range_unitroot_results
    implicit none
    integer, parameter :: dp=real64
    integer :: i
    real(dp) :: x(120)
    type(za_results) :: za
    type(range_unitroot_results) :: rur
    x(1)=0.0_dp
    do i=2,size(x)
        x(i)=0.85_dp*x(i-1)+0.01_dp*real(i,dp)+sin(0.87_dp*real(i,dp))
    end do
    x(69:)=x(69:)+2.0_dp
    za=zivot_andrews(x,regression='ct',maxlag=3,autolag='bic')
    rur=range_unit_root_test(x)
    if (za%status/=0 .or. rur%status/=0) error stop 'Unit-root test failed'
    print '(a,2f12.6,i6)', 'Zivot-Andrews statistic, pvalue, break:', &
        za%statistic,za%pvalue,za%break_index
    print '(a,2f12.6)', 'Range test statistic and pvalue:',rur%statistic,rur%pvalue
end program unitroot_tests
