! SPDX-License-Identifier: MIT
program multinomial_proportions_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : multinomial_proportions_confint, multinomial_interval_result
    implicit none
    integer :: counts(8),j
    type(multinomial_interval_result) :: goodman, sison
    counts=[20,12,18,15,11,12,15,13]
    goodman=multinomial_proportions_confint(counts,alpha=0.05_real64,method='goodman')
    sison=multinomial_proportions_confint(counts,alpha=0.05_real64,method='sison-glaz')
    if (goodman%status/=0) error stop 'Goodman intervals failed'
    if (sison%status/=0) error stop 'Sison-Glaz intervals failed'
    print '(A)', 'Simultaneous 95% confidence intervals for multinomial proportions'
    print '(A)', 'category     count     Goodman low    Goodman high    Sison low     Sison high'
    do j=1,size(counts)
        print '(I7,3X,I6,4(3X,F11.7))',j,counts(j), &
            goodman%confint(j,1),goodman%confint(j,2), &
            sison%confint(j,1),sison%confint(j,2)
    end do
    print '(A,I0,A,F10.7)', 'Sison-Glaz c = ',sison%c,'; interpolation gamma = ',sison%gamma
end program multinomial_proportions_example
