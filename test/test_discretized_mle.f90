program test_discretized_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : discretized_count, discretized_count_model, &
        discretized_model_fit, discretized_model_fit_results, &
        discretized_model_loglike, count_distribution_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ios,ncases,icase,category,scale_flag,n,k,j,checks,cov_count
    integer, allocatable :: y(:)
    real(dp), allocatable :: expected(:),probabilities(:)
    real(dp) :: scale,llf,maxparamdiff,maxprobdiff,maxlldiff,diff,nominal
    type(discretized_count_model) :: model,copy
    type(discretized_model_fit_results) :: fit,poor
    type(count_distribution_results) :: predicted

    checks=0
    cov_count=0
    maxparamdiff=0.0_dp
    maxprobdiff=0.0_dp
    maxlldiff=0.0_dp
    open(newunit=u,file='test/data/discretized_mle_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open DiscretizedModel MLE fixture'
    read(u,*,iostat=ios) ncases
    if (ios/=0 .or. ncases/=60) error stop 'Unexpected MLE fixture header'
    do icase=1,ncases
        read(u,*,iostat=ios) category,scale_flag,scale,n,k
        if (ios/=0 .or. k<1 .or. n<2) error stop 'Invalid reference dimensions'
        allocate(y(n),expected(k),probabilities(10))
        read(u,*,iostat=ios) y
        if (ios/=0) error stop 'Cannot read reference observations'
        read(u,*,iostat=ios) expected
        if (ios/=0) error stop 'Cannot read reference parameters'
        read(u,*,iostat=ios) llf
        if (ios/=0) error stop 'Cannot read reference log-likelihood'
        read(u,*,iostat=ios) probabilities
        if (ios/=0) error stop 'Cannot read reference predictions'
        select case(category)
        case(1)
            model=discretized_count('expon',scale=scale)
        case(2)
            model=discretized_count('gamma',shape=[1.0_dp],scale=scale)
        case(3)
            model=discretized_count('weibull',shape=[1.0_dp],scale=scale)
        case(4)
            model=discretized_count('lognorm',shape=[1.0_dp],scale=scale)
        case default
            error stop 'Unsupported reference family'
        end select
        call check(model%status==0,'Reference distribution constructed')
        fit=discretized_model_fit(y,model,maxiter=1500,estimate_scale=(scale_flag==1))
        if (fit%status/=0 .or. .not.fit%converged) then
            print *, 'Case',icase,'category',category,'scale_flag',scale_flag
            print *, 'Fit status',fit%status,trim(fit%message)
            if (allocated(fit%params)) print *, 'Parameters',fit%params
            error stop 'MLE did not converge'
        end if
        call check(size(fit%params)==k,'Fitted parameter count')
        diff=maxval(abs(fit%params-expected)/(1.0_dp+abs(expected)))
        maxparamdiff=max(maxparamdiff,diff)
        if (diff>1.0e-3_dp) then
            print *, 'Case',icase,'parameters',fit%params,'reference',expected,'rel diff',diff
            error stop 'MLE parameters disagree with reference'
        end if
        checks=checks+k
        diff=abs(fit%llf-llf)/(1.0_dp+abs(llf))
        maxlldiff=max(maxlldiff,diff)
        if (diff>1.0e-7_dp) then
            print *, 'Case',icase,'llf',fit%llf,'reference',llf,'scaled diff',diff
            error stop 'MLE log-likelihood mismatch'
        end if
        checks=checks+1
        nominal=discretized_model_loglike(y,model,fit%params,estimate_scale=(scale_flag==1))
        call check(abs(nominal-fit%llf)<=1.0e-9_dp*(1.0_dp+abs(fit%llf)), &
                   'Standalone log-likelihood')
        call check(abs(fit%aic-(2.0_dp*real(k,dp)-2.0_dp*fit%llf))<1.0e-10_dp,'AIC')
        call check(abs(fit%bic-(log(real(n,dp))*real(k,dp)-2.0_dp*fit%llf))<1.0e-10_dp,'BIC')
        call check(fit%nobs==n,'Observation count')
        call check(fit%evaluations>0 .and. fit%iterations>0,'Optimization diagnostics')
        copy=fit%get_distr()
        call check(copy%status==0,'Fitted distribution retrieval')
        predicted=fit%predict(10)
        call check(predicted%status==0,'Fitted probability prediction')
        diff=maxval(abs(predicted%pmf-probabilities))
        maxprobdiff=max(maxprobdiff,diff)
        if (diff>1.0e-4_dp) then
            print *, 'Case',icase,'PMF diff',diff
            error stop 'MLE fitted PMF mismatch'
        end if
        checks=checks+10
        call check(all(predicted%pmf>=0.0_dp),'Nonnegative probabilities')
        if (fit%has_covariance) then
            call check(all(ieee_is_finite(fit%bse)),'Finite standard errors')
            call check(all(fit%bse>=0.0_dp),'Nonnegative standard errors')
            cov_count=cov_count+1
        end if
        deallocate(y,expected,probabilities)
    end do
    close(u)
    call check(cov_count>35,'Most positive-information fits have covariance')
    model=discretized_count('expon')
    poor=discretized_model_fit([0,1,-2],model)
    call check(poor%status/=0,'Reject negative counts')
    poor=discretized_model_fit([0],model)
    call check(poor%status/=0,'Reject single count')
    poor=discretized_model_fit([0,1,2],model,start_params=[1.0_dp,2.0_dp])
    call check(poor%status/=0,'Reject wrong start-parameter length')
    poor=discretized_model_fit([0,1,2],model,start_params=[-0.2_dp])
    call check(poor%status/=0,'Reject invalid initial scale')
    poor=discretized_model_fit([0,1,2],model,maxiter=0)
    call check(poor%status/=0,'Reject maxiter zero')
    poor=discretized_model_fit([0,1,2],model,xatol=-1.0_dp)
    call check(poor%status/=0,'Reject invalid tolerance')
    poor=discretized_model_fit([0,1,2],model,estimate_scale=.false.)
    call check(poor%status==0 .and. size(poor%params)==0,'Zero-parameter fixed-scale model')
    call check(poor%converged .and. poor%iterations==0,'Zero-parameter convergence')
    poor=discretized_model_fit([0,1,2,3,1,1,2,0],model,compute_covariance=.false.)
    call check(poor%status==0 .and. .not.poor%has_covariance,'Optional covariance calculation')
    poor=discretized_model_fit([0,1,2,3,1,1,2,0],model,maxiter=1)
    call check(poor%status==0 .and. .not.poor%converged,'Maximum iteration status')
    predicted=poor%predict(0)
    call check(predicted%status/=0,'Reject invalid requested prediction length')
    nominal=discretized_model_loglike([0,-1],model,[1.0_dp])
    call check(.not.ieee_is_finite(nominal),'Reject invalid log-likelihood data')
    nominal=discretized_model_loglike([0,1],model,[-1.0_dp])
    call check(.not.ieee_is_finite(nominal),'Reject invalid log-likelihood parameters')

    ! Callback shapes can legitimately be negative (e.g. log rate).
    model=discretized_count(callback_cdf,callback_sf,shape=[-0.5_dp],scale=1.0_dp)
    call check(model%status==0,'Arbitrary continuous callback model')
    poor=discretized_model_fit([0,1,2,3,0,0,1,1,2,0,1,1,3,0], &
        model,estimate_scale=.false.,start_params=[-0.5_dp])
    call check(poor%status==0 .and. poor%converged,'Fit callback shape without positivity bound')
    call check(poor%params(1)<0.0_dp,'Fitted callback parameter can be negative')

    print '(a,i0,a,i0)','DiscretizedModel MLE: reference datasets=',ncases,', checks=',checks
    print '(a,es14.6)','Maximum scaled parameter difference: ',maxparamdiff
    print '(a,es14.6)','Maximum scaled loglikelihood difference: ',maxlldiff
    print '(a,es14.6)','Maximum absolute prediction difference: ',maxprobdiff
    print '(a,i0)','Covariance estimates available: ',cov_count
    print '(a)','DiscretizedModel MLE: ALL TESTS PASSED'
contains
    subroutine check(ok,message)
        logical, intent(in) :: ok            !! Invariant expected to hold
        character(len=*), intent(in) :: message !! Error description
        if (.not.ok) then
            print *, trim(message)
            error stop 'DiscretizedModel assertion failed'
        end if
        checks=checks+1
    end subroutine check

    real(dp) function callback_sf(x,shape,scale) result(value)
        real(dp), intent(in) :: x         !! Continuous coordinate
        real(dp), intent(in) :: shape(:)  !! Log exponential rate
        real(dp), intent(in) :: scale     !! Fixed scale
        value=exp(-max(0.0_dp,x)*exp(shape(1))/scale)
    end function callback_sf

    real(dp) function callback_cdf(x,shape,scale) result(value)
        real(dp), intent(in) :: x         !! Continuous coordinate
        real(dp), intent(in) :: shape(:)  !! Log exponential rate
        real(dp), intent(in) :: scale     !! Fixed scale
        value=1.0_dp-exp(-max(0.0_dp,x)*exp(shape(1))/scale)
    end function callback_cdf
end program test_discretized_mle
