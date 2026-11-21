! SPDX-License-Identifier: MIT
program conditional_multinomial
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: conditional_mnlogit_fit, conditional_mnlogit_results
    implicit none
    integer, parameter :: dp=real64,ng=24,nper=5,n=ng*nper
    integer :: y(n),group(n),g,i,m
    real(dp) :: x(n,2)
    type(conditional_mnlogit_results) :: fit
    m=0
    do g=1,ng
        do i=1,nper
            m=m+1
            group(m)=2000-17*g
            y(m)=mod(i+2*g,3)
            x(m,1)=sin(0.57_dp*real(i,dp)+0.39_dp*real(g,dp))
            x(m,2)=cos(0.91_dp*real(i,dp)-0.28_dp*real(g,dp))
        end do
    end do
    fit=conditional_mnlogit_fit(y,x,group)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'ConditionalMNLogit failed'
    end if
    print *, 'ConditionalMNLogit: n, informative groups',fit%nobs_used,fit%n_groups_used
    print *, 'Parameters (columns correspond to outcomes 1 and 2):'
    do i=1,2
        print '(2F14.7)',fit%params(i,:)
    end do
    print *, 'Conditional log likelihood',fit%llf
end program conditional_multinomial
