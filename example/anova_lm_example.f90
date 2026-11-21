! SPDX-License-Identifier: MIT
program anova_lm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : anova_lm, anova_lm_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=24
    real(dp) :: x(n,4), y(n)
    integer :: i, a, b, row
    type(anova_lm_results) :: table
    ! Two factors with sum-to-zero contrasts plus interaction; unequal cell sizes.
    x(:,1)=1.0_dp
    do i=1,n
        a=merge(-1,1,mod(i,3)==0)
        b=merge(-1,1,mod(i,4)<2)
        x(i,2)=real(a,dp)
        x(i,3)=real(b,dp)
        x(i,4)=real(a*b,dp)
        y(i)=5.0_dp+0.8_dp*x(i,2)-0.5_dp*x(i,3) &
             +0.4_dp*x(i,4)+0.17_dp*sin(real(i,dp))
    end do
    do i=1,3
        table=anova_lm(y,x,[0,1,2,3],typ=i, &
            term_factor_mask=[1,2,3],term_names=['A  ','B  ','A:B'])
        if (table%status/=0) then
            print '(a)',trim(table%message)
            error stop 'anova_lm failed'
        end if
        print '(a,i0,a)','Type ',i,' ANOVA'
        print '(a)','Term                  df       sum_sq          F          p'
        do row=1,size(table%term_id)
            print '(a16,f7.1,3es13.4)',table%term_name(row),table%df(row), &
                table%sum_sq(row),table%f_value(row),table%p_value(row)
        end do
        print '(a,i0,a,es14.5)','Residual df=',table%df_resid,' SSR=',table%ss_resid
    end do
end program anova_lm_example
