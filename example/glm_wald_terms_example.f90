! SPDX-License-Identifier: MIT
program glm_wald_terms_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_poisson, glm_wald_term_results
    implicit none
    integer, parameter :: n=24
    real(dp) :: y(n),x(n,3)
    integer :: i
    type(glm_results) :: fit
    type(glm_wald_term_results) :: terms
    do i=1,n
        x(i,1)=real(mod(i,3),dp)/2.0_dp
        x(i,2)=real(mod(i,4),dp)/3.0_dp
        x(i,3)=real(mod(i,5),dp)/4.0_dp
        y(i)=real(1+mod(7*i,11),dp)
    end do
    fit=glm_poisson(y,x,add_intercept=.true.)
    if(fit%status/=0) error stop 'Poisson fit failed'
    terms=fit%wald_test_terms([character(len=12)::'intercept','treatment','treatment','control'], &
        combine_terms=['treatment'])
    if(terms%status/=0) error stop 'Wald term construction failed'
    print *, 'Term                         chi-square         p-value        df'
    do i=1,size(terms%rows)
        if(terms%rows(i)%test%status/=0) error stop 'Term inference undefined'
        print '(a24,2es16.6,i6)',terms%rows(i)%name,terms%rows(i)%test%statistic, &
            terms%rows(i)%test%pvalue,terms%rows(i)%test%df_num
    end do
end program glm_wald_terms_example
