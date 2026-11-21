! SPDX-License-Identifier: MIT
program example_inter_rater
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : rater_counts_results, kappa_results, &
        aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa
    implicit none
    integer, parameter :: dp=real64
    integer :: raw(12,3), i, status
    real(dp) :: fk, rk
    type(rater_counts_results) :: ag, tt
    type(kappa_results) :: fit

    ! Subjects (rows) with three independent integer-coded raters (columns).
    do i=1,12
        raw(i,1)=mod(i,3)
        raw(i,2)=mod(i+merge(0,1,mod(i,4)/=0),3)
        raw(i,3)=mod(i+merge(0,2,mod(i,5)/=0),3)
    end do
    ag=aggregate_raters(raw,n_cat=3)
    if (ag%status/=0) error stop 'Could not aggregate raw ratings'
    fk=fleiss_kappa(ag%counts,status=status)
    if (status/=0) error stop 'Invalid Fleiss estimate'
    rk=randolph_kappa(ag%counts,status)
    if (status/=0) error stop 'Invalid Randolph estimate'

    tt=to_table(raw(:,:2),n_cat=3)
    if (tt%status/=0) error stop 'Could not form two-rater contingency table'
    fit=cohens_kappa(tt%counts,wt='quadratic')
    if (fit%status/=0) error stop 'Invalid Cohen estimate'

    print '(a,f10.6)', 'Fleiss kappa:            ',fk
    print '(a,f10.6)', 'Randolph kappa:          ',rk
    print '(a,f10.6)', 'Weighted Cohen kappa:    ',fit%kappa
    print '(a,2f10.6)', '95 percent confidence interval:',fit%kappa_low,fit%kappa_upp
    print '(a,f10.6)', 'Two-sided null p-value:  ',fit%pvalue_two_sided
end program example_inter_rater
