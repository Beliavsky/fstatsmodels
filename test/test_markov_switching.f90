! SPDX-License-Identifier: MIT
! Compare 18 fixed-parameter models with independently generated
! Python statsmodels 0.14.6 Hamilton/Kim numerical reference fixtures.
program test_markov_switching
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_markov_switching, only : markov_regression_fit, &
        markov_autoregression_fit, markov_switching_results, markov_forecast_results
    implicit none
    integer, parameter :: dp=real64
    character(len=32), parameter :: names(*)=[character(len=32) :: &
        'reg2_common','reg2_switchvar','reg2_nointercept', &
        'reg2_exog_switch','reg2_exog_common','reg2_commonintercept', &
        'reg3_common','reg3_switchvar','reg3_exog','reg3_commonmean', &
        'ar1_common','ar1_switch','ar1_nointercept','ar1_commonmean', &
        'ar2_switch','ar2_common','ar3_switch','ar1_3regime','ar2_3regime', &
        'ar4_common','ar2_nointercept']
    integer :: i
    do i=1,size(names)
        call check_fixture(trim(names(i)))
    end do
    call check_rejection()
    print '(a,i0,a)', 'PASS: ',size(names),' statsmodels Markov regression/autoregression comparisons'
contains
    subroutine check_fixture(name)
        character(len=*), intent(in) :: name    !! Fixture basename
        character(len=250) :: filepath
        character(len=1) :: trend
        integer :: u,ios,kind,k,p,n,m,ic,sv,si,se,sa,ne,ns
        real(dp) :: expected_llf
        real(dp), allocatable :: transition(:,:),p0(:),mu(:),beta(:,:),ar(:,:),v(:),y(:),x(:,:)
        real(dp), allocatable :: loglike(:),pred(:,:),filt(:,:),smooth(:,:),fitted(:),fj(:,:),sj(:,:)
        type(markov_switching_results) :: fit
        filepath='test/data/markov_ref_'//trim(name)//'.txt'
        open(newunit=u,file=trim(filepath),status='old',action='read',iostat=ios)
        if (ios/=0) then
            print *, 'Cannot open ',trim(filepath)
            error stop 1
        end if
        read(u,*) kind,k,p,n,m,ic,sv,si,se,sa
        ne=n-p;ns=k**(p+1)
        allocate(transition(k,k),p0(k),mu(k),beta(m,k),ar(p,k),v(k),y(n),x(n,m))
        read(u,*) transition
        read(u,*) p0
        read(u,*) mu
        if (m>0) read(u,*) beta
        if (p>0) read(u,*) ar
        read(u,*) v
        read(u,*) y
        if (m>0) read(u,*) x
        read(u,*) expected_llf
        allocate(loglike(ne),pred(k,ne),filt(k,ne),smooth(k,ne),fitted(ne))
        read(u,*) loglike
        read(u,*) pred
        read(u,*) filt
        read(u,*) smooth
        read(u,*) fitted
        if (p>0) then
            allocate(fj(ns,ne),sj(ns,ne))
            read(u,*) fj
            read(u,*) sj
        end if
        close(u)
        trend='n';if (ic==1) trend='c'
        if (kind==0) then
            fit=markov_regression_fit(y,k,transition=transition,intercept=mu,sigma2=v, &
                exog=x,beta=beta,switching_variance=sv==1, &
                switching_intercept=si==1,switching_exog=se==1, &
                initial_probabilities=p0,trend=trend,optimized=.false.)
        else
            fit=markov_autoregression_fit(y,k,p,transition=transition, &
                intercept=mu,ar=ar,sigma2=v,switching_variance=sv==1, &
                switching_intercept=si==1,switching_ar=sa==1, &
                initial_probabilities=p0,trend=trend,optimized=.false.)
        end if
        if (fit%status/=0) then
            print *, name,': ',trim(fit%message)
            error stop 2
        end if
        call near_scalar(name//' llf',fit%llf,expected_llf,2.e-7_dp)
        call near_vector(name//' loglike',fit%loglikeobs,loglike,2.e-7_dp)
        call near_matrix(name//' predicted',fit%predicted_probabilities,pred,2.e-7_dp)
        call near_matrix(name//' filtered',fit%filtered_probabilities,filt,2.e-7_dp)
        call near_matrix(name//' smoothed',fit%smoothed_probabilities,smooth,2.e-7_dp)
        call near_vector(name//' fitted',fit%fittedvalues,fitted,2.e-7_dp)
        if (p>0) then
            call near_matrix(name//' filtered joint',fit%filtered_joint,fj,2.e-7_dp)
            call near_matrix(name//' smoothed joint',fit%smoothed_joint,sj,2.e-7_dp)
        end if
        print '(a,a,a,f15.8)', 'OK ',trim(name),' llf=',fit%llf
    end subroutine check_fixture

    subroutine near_scalar(label,x,y,tolerance)
        character(len=*), intent(in) :: label !! Test description
        real(dp), intent(in) :: x,y,tolerance !! Observed, expected, absolute tolerance
        if (abs(x-y)>tolerance) then
            print '(a,2es24.15)',trim(label)//' mismatch: ',x,y
            error stop 3
        end if
    end subroutine near_scalar

    subroutine near_vector(label,x,y,tolerance)
        character(len=*), intent(in) :: label       !! Test description
        real(dp), intent(in) :: x(:),y(:),tolerance !! Observed, expected and tolerance
        if (size(x)/=size(y)) error stop 'Vector shape mismatch'
        if (maxval(abs(x-y))>tolerance) then
            print '(a,es24.15)',trim(label)//' max diff=',maxval(abs(x-y))
            error stop 4
        end if
    end subroutine near_vector

    subroutine near_matrix(label,x,y,tolerance)
        character(len=*), intent(in) :: label            !! Test description
        real(dp), intent(in) :: x(:,:),y(:,:),tolerance  !! Observed, expected and tolerance
        if (any(shape(x)/=shape(y))) error stop 'Matrix shape mismatch'
        if (maxval(abs(x-y))>tolerance) then
            print '(a,es24.15)',trim(label)//' max diff=',maxval(abs(x-y))
            error stop 5
        end if
    end subroutine near_matrix

    subroutine check_rejection()
        type(markov_switching_results) :: fit
        type(markov_forecast_results) :: fc
        real(dp) :: y(10),pmat(2,2)
        integer :: j
        do j=1,10
            y(j)=sin(real(j,dp))
        end do
        pmat=reshape([0.8_dp,0.2_dp,0.6_dp,0.4_dp],[2,2])
        fit=markov_regression_fit(y,1)
        if (fit%status/=1) error stop 'Regime-count validation failed'
        fit=markov_regression_fit(y,2,transition=reshape([.8_dp,.2_dp,.5_dp,.8_dp],[2,2]))
        if (fit%status/=1) error stop 'Transition validation failed'
        fit=markov_regression_fit(y,2,transition=pmat,intercept=[-1.0_dp,1.0_dp], &
            sigma2=[1.0_dp,1.0_dp],optimized=.false.)
        if (fit%status/=0) error stop 'Known-parameter model should work'
        fc=fit%forecast(3)
        if (fc%status/=0) error stop 'Markov regression forecast failed'
        if (any(abs(sum(fc%regime_probabilities,dim=1)-1.0_dp)>1.e-12_dp)) error stop 'Forecast probabilities'
        fit=markov_regression_fit(y,2,trend='n',switching_intercept=.false.,optimized=.false.)
        if (fit%status/=0.or.any(abs(fit%intercept)>0.0_dp)) error stop 'No-trend regression constraint'
        fit=markov_autoregression_fit(y,2,1,trend='n',switching_intercept=.false.,optimized=.false.)
        if (fit%status/=0.or.any(abs(fit%intercept)>0.0_dp)) error stop 'No-trend AR constraint'
        fit=markov_autoregression_fit(y,2,5)
        if (fit%status/=1) error stop 'AR order validation failed'
        fit=markov_autoregression_fit(y,2,1,transition=pmat,intercept=[-1.0_dp,1.0_dp], &
            ar=reshape([0.3_dp,0.4_dp],[1,2]),sigma2=[1.0_dp,1.0_dp],optimized=.false.)
        if (fit%status/=0) error stop 'Known-parameter autoregression should work'
        fc=fit%forecast(3)
        if (fc%status/=1) error stop 'AR forecast should not claim implementation'
        print '(a)', 'OK input validation and regression forecasting'
    end subroutine check_rejection
end program test_markov_switching
