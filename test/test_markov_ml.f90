! SPDX-License-Identifier: MIT
! Synthetic maximum-likelihood estimation checks; fixture likelihoods from statsmodels.
program test_markov_ml
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_markov_switching, only: markov_regression_fit, markov_autoregression_fit, &
        markov_switching_results
    implicit none
    integer, parameter :: dp=real64
    character(len=32), parameter :: names(*)=[character(len=32) :: &
        'reg_constant','reg_switchvar','reg_exog','ar1_constant','ar1_switch']
    type(markov_switching_results) :: fit
    real(dp), allocatable :: y(:),x(:,:)
    real(dp) :: reference
    character(len=260) :: filename
    integer :: t,u,ios,kind,n,m,sv,sa
    do t=1,size(names)
        filename='test/data/markov_ml_'//trim(names(t))//'.txt'
        open(newunit=u,file=trim(filename),status='old',iostat=ios)
        if (ios/=0) error stop 'Missing ML benchmark fixture'
        read(u,*) kind,n,m,sv,sa
        read(u,*) reference
        allocate(y(n),x(n,m))
        read(u,*) y
        if (m>0) read(u,*) x
        close(u)
        if (kind==0) then
            fit=markov_regression_fit(y,2,exog=x,switching_variance=sv==1, &
                max_iter=600,tol=1.e-9_dp)
        else
            fit=markov_autoregression_fit(y,2,1,switching_ar=sa==1, &
                switching_variance=sv==1,max_iter=600,tol=1.e-9_dp)
        end if
        print '(a,a,f15.6,a,f15.6,a,i0,a,l1)',trim(names(t)),': ll=',fit%llf, &
            ' ref=',reference,' iter=',fit%iterations,' converged=',fit%converged
        if (fit%status/=0) then
            print *, trim(fit%message)
            error stop 'ML fit status'
        end if
        if (.not.fit%converged) error stop 'EM did not converge'
        if (fit%llf<reference-0.10_dp) error stop 'EM log likelihood below statsmodels reference'
        if (any(fit%sigma2<=0.0_dp)) error stop 'EM variance invalid'
        if (maxval(abs(sum(fit%transition,dim=1)-1.0_dp))>1.e-10_dp) error stop 'EM transition invalid'
        if (maxval(abs(sum(fit%smoothed_probabilities,dim=1)-1.0_dp))>1.e-10_dp) &
            error stop 'EM smoothing weights invalid'
        print '(a,*(f12.5,1x))','mu:',fit%intercept
        print '(a,*(f12.5,1x))','P0:',fit%transition(:,1)
        print '(a,*(f12.5,1x))','variance:',fit%sigma2
        if (kind==1) print '(a,*(f12.5,1x))','AR1:',fit%ar(1,:)
        deallocate(y,x)
    end do
end program test_markov_ml
