program movstat_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : movmean, movmoment, movvar, movorder
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(8), avg(8), var(8), median(8), minimum(8), maximum(8)
    integer :: i
    x = [10.0_dp, 11.0_dp, 10.5_dp, 9.5_dp, 12.0_dp, 11.5_dp, 13.0_dp, 14.0_dp]
    avg = movmean(x, windowsize=3)
    var = movvar(x, windowsize=3, ddof=1)
    median = movorder(x, 'med', windsize=3)
    minimum = movorder(x, 'min', windsize=3)
    maximum = movorder(x, 'max', windsize=3)
    print '(a)', '  i      x    mean  sample var  median     min     max'
    do i = 1, size(x)
        print '(i3,2f8.2,f12.4,3f8.2)', i, x(i), avg(i), var(i), median(i), minimum(i), maximum(i)
    end do
    print '(a,8f8.2)', 'Leading mean:  ', movmean(x, 4, 'leading')
    print '(a,8f8.2)', 'Centered mean: ', movmean(x, 4, 'centered')
    print '(a,8f8.2)', 'Second moment: ', movmoment(x, 2, 3)
end program movstat_example
