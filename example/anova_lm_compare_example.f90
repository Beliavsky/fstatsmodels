! SPDX-License-Identifier: MIT
program anova_lm_compare_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, anova_lm, anova_lm_compare_results
    implicit none
    integer, parameter :: dp=real64, n=48
    real(dp) :: y(n), small(n,1), medium(n,2), full(n,4), a, b
    type(regression_results) :: models(3)
    type(anova_lm_compare_results) :: table
    integer :: i

    do i=1,n
        a=sin(0.19_dp*real(i,dp))
        b=cos(0.31_dp*real(i,dp))
        y(i)=2.0_dp + 0.7_dp*a - 0.35_dp*b + 0.2_dp*a*b + 0.25_dp*sin(real(i,dp))
        full(i,:)=[1.0_dp,a,b,a*b]
    end do
    small=full(:,1:1)
    medium=full(:,1:2)
    models(1)=ols(y,small)
    models(2)=ols(y,medium)
    models(3)=ols(y,full)
    table=anova_lm(models)
    if (table%status/=0) then
        print '(2a)','Nested ANOVA failed: ',trim(table%message)
        error stop
    end if
    print '(a,es14.5)','Common error-variance estimate: ',table%scale
    print '(a)','Model    df_resid       SSR           df_diff      SS_diff           F             p'
    do i=1,table%nmodels
        if (i==1) then
            print '(i4,i11,es17.7,a)',i,table%df_resid(i),table%ssr(i),'  (baseline)'
        else
            print '(i4,i11,es17.7,f10.1,3es15.5)',i,table%df_resid(i),table%ssr(i), &
                table%df_diff(i),table%ss_diff(i),table%f_value(i),table%p_value(i)
        end if
    end do
end program anova_lm_compare_example
