program anovarm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : anova_rm, anova_rm_results
    implicit none
    integer, parameter :: dp = real64
    type(anova_rm_results) :: fit
    real(dp) :: y(24)
    integer :: subject(24), within(24,2)
    integer :: s, a, b, row, j

    row = 0
    do s = 1,6
        do b = 1,2
            do a = 1,2
                row = row+1
                subject(row) = 100+s
                within(row,:) = [a,b]
                y(row) = 3.0_dp+0.15_dp*s+0.9_dp*a-0.6_dp*b+ &
                    0.23_dp*a*b+0.12_dp*sin(real(row+s,dp))
            end do
        end do
    end do
    fit = anova_rm(y,subject,within)
    if (fit%status /= 0) error stop 'Repeated-measures ANOVA failed'
    print '(a)', 'Within-subject ANOVA: factor mask 1=A, 2=B, 3=A:B'
    print '(a)', 'mask   F-value      df1      df2     p-value'
    do j = 1,size(fit%effect_mask)
        print '(i3,2x,f12.5,2x,f6.1,2x,f6.1,2x,es12.4)', &
            fit%effect_mask(j),fit%f_value(j),fit%df_num(j),fit%df_den(j),fit%p_value(j)
    end do
end program anovarm_example
