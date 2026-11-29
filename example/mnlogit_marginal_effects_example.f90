! SPDX-License-Identifier: MIT
program mnlogit_marginal_effects_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: mnlogit_fit, mnlogit_results, mnlogit_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64, n=30
    type(mnlogit_results) :: fit
    type(mnlogit_marginal_effects_results) :: me
    real(dp) :: x(n,2)
    integer :: y(n),i,c
    do i=1,n
        x(i,1)=real(mod(7*i,19)-9,dp)/5.0_dp
        x(i,2)=real(mod(i,2),dp)
        y(i)=mod(i+mod(i,7),3)
    end do
    fit=mnlogit_fit(y,x,add_intercept=.true.)
    if (fit%status/=0) then
        print *, fit%message
        error stop 'Multinomial fit failed'
    end if
    me=fit%get_margeff(dummy=.true.)
    if (me%status/=0) then
        print *, me%message
        error stop 'Marginal effects failed'
    end if
    print *, 'Average probability effects (continuous and 0-to-1 binary change)'
    do c=1,fit%n_categories
        print '(a,i0)', 'Category ',c-1
        do i=1,size(me%regressor_index)
            print '(a,i0,4(a,f10.6))', 'Design column ',me%regressor_index(i), &
                ': effect ',me%margeff(i,c),', SE ',me%margeff_se(i,c), &
                ', lower ',me%lower(i,c),', upper ',me%upper(i,c)
        end do
    end do
end program mnlogit_marginal_effects_example
