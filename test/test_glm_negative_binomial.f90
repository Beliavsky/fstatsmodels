program test_glm_negative_binomial
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_negative_binomial_log, glm_negative_binomial_results, glm_nb_loglike
    implicit none
    character(len=500) :: filename
    integer :: u,ncase,ic,n,p,k,inserted,i,checked
    real(dp) :: alpha, maxdiff, difference, scale, val
    real(dp) :: statistics(6)
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),freq(:),var(:),&
        params(:),cov(:,:),bse(:),fitted(:),pzero(:),predicts(:)
    type(glm_negative_binomial_results) :: fit, invalid
    logical :: ok

    filename='test/fixtures/glm_negative_binomial_reference.dat'
    call get_command_argument(1,filename,status=i)
    if (len_trim(filename)==0) filename='test/fixtures/glm_negative_binomial_reference.dat'
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncase
    checked=0
    maxdiff=0.0_dp
    do ic=1,ncase
        read(u,*) n,p,alpha,inserted
        k=p+inserted
        allocate(y(n),x(n,p),off(n),expo(n),freq(n),var(n),params(k),cov(k,k),&
            bse(k),fitted(n),pzero(n))
        read(u,*) y
        read(u,*) x
        read(u,*) off
        read(u,*) expo
        read(u,*) freq
        read(u,*) var
        read(u,*) params
        read(u,*) cov
        read(u,*) bse
        read(u,*) fitted
        read(u,*) pzero
        read(u,*) statistics
        fit=glm_negative_binomial_log(y,x,alpha,add_intercept=(inserted==1),&
            offset=off,exposure=expo,freq_weights=freq,var_weights=var,max_iter=300,tol=1.0e-10_dp)
        if (fit%status/=0 .or. .not.fit%converged) then
            print *, 'NB GLM FAILED TO FIT case',ic,fit%status,trim(fit%message)
            error stop 1
        end if
        call check(fit%params,params,1.0e-7_dp,'parameters',ic)
        call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),2.0e-7_dp,'covariance',ic)
        call check(fit%bse,bse,2.0e-7_dp,'standard errors',ic)
        call check(fit%fittedvalues,fitted,2.0e-7_dp,'fitted means',ic)
        call check(fit%zero_probability,pzero,2.0e-7_dp,'zero probabilities',ic)
        call check([fit%llf,fit%deviance,fit%pearson_chi2,fit%aic,fit%bic_llf,&
            real(fit%df_resid,dp)],statistics,3.0e-7_dp,'fit statistics',ic)
        val=glm_nb_loglike(y,fit%fittedvalues,alpha,freq*var)
        call check([val],[fit%llf],2.0e-11_dp,'standalone log likelihood',ic)
        predicts=fit%predict(x,offset=off,exposure=expo,valid=ok)
        if (.not.ok) error stop 'Prediction rejected valid training inputs'
        call check(predicts,fitted,2.0e-7_dp,'predict method',ic)
        predicts=fit%predict(x(1:1,:),offset=off(1:1),exposure=expo(1:1),valid=ok)
        if (.not.ok) error stop 'One-row prediction rejected'
        call check(predicts,fitted(1:1),2.0e-7_dp,'one-row prediction',ic)
        if (ic==1) then
            invalid=glm_negative_binomial_log(y,x,0.0_dp)
            if (invalid%status==0) error stop 'Zero alpha accepted'
            invalid=glm_negative_binomial_log(y,x,alpha,var_weights=-var)
            if (invalid%status==0) error stop 'Negative variance weights accepted'
            invalid=glm_negative_binomial_log(y,x,alpha,offset=off,exposure=expo, &
                freq_weights=freq,var_weights=var,max_iter=0)
            if (invalid%status==0) error stop 'Invalid iteration limit accepted'
            predicts=fit%predict(x(1:1,:),exposure=[-1.0_dp],valid=ok)
            if (ok .or. size(predicts)/=0) error stop 'Invalid prediction exposure accepted'
            invalid=glm_negative_binomial_log(y,x,-0.25_dp)
            if (invalid%status==0) error stop 'Negative alpha accepted'
            invalid=glm_negative_binomial_log(y,x,alpha,exposure=-expo)
            if (invalid%status==0) error stop 'Negative exposure accepted'
            invalid=glm_negative_binomial_log(y,x,alpha,freq_weights=freq+0.4_dp)
            if (invalid%status==0) error stop 'Fractional frequency weights accepted'
            invalid=glm_negative_binomial_log(y,x,alpha,offset=off(1:n-1))
            if (invalid%status==0) error stop 'Mismatched offsets accepted'
        end if
        if (ic==21) then
            ! The reference includes a no-offset/no-exposure/no-weight case.
            invalid=glm_negative_binomial_log(y,x,alpha,add_intercept=(inserted==1))
            if (invalid%status/=0) error stop 'Optional defaults failed'
            call check(invalid%params,fit%params,1.0e-9_dp,'optional defaults',ic)
            invalid=glm_negative_binomial_log(y,x,add_intercept=(inserted==1))
            if (invalid%status/=0 .or. abs(invalid%alpha-1.0_dp)>1.0e-15_dp) &
                error stop 'Default alpha=1 failed'
        end if
        deallocate(y,x,off,expo,freq,var,params,cov,bse,fitted,pzero)
    end do
    close(u)
    print '(a,i0,a,i0,a,es12.4)', 'PASS: NB2 GLM reference cases=',ncase, &
        ' comparisons=',checked,' max scaled discrepancy=',maxdiff
contains
    subroutine check(actual,reference,tolerance,name,number)
        real(dp), intent(in) :: actual(:)           !! Fortran numerical vector
        real(dp), intent(in) :: reference(:)        !! Python statsmodels vector
        real(dp), intent(in) :: tolerance           !! Maximum scaled difference allowed
        character(len=*), intent(in) :: name       !! Test label
        integer, intent(in) :: number              !! Case index
        if (size(actual)/=size(reference)) error stop 'Incorrect result vector length'
        scale=max(1.0_dp,maxval(abs(reference)))
        difference=maxval(abs(actual-reference))/scale
        maxdiff=max(maxdiff,difference)
        checked=checked+size(actual)
        if (difference>tolerance) then
            print *, 'FAIL:',name,' case ',number,' maximum scaled error',difference,' tolerance',tolerance
            print *, 'actual: ',actual(1:min(size(actual),8))
            print *, 'ref:    ',reference(1:min(size(reference),8))
            error stop 1
        end if
    end subroutine check
end program test_glm_negative_binomial
