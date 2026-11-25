program test_zigp
    !! Numerical regression tests against Python statsmodels ZeroInflatedGeneralizedPoisson.
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : zero_inflated_generalized_poisson_fit, zigp_results, &
        zigp_loglike_score, zigp_information, zigp_probabilities
    implicit none
    integer :: unit,ncases,case_id,n,k,q,p,i,j,make_const,with_offset,with_exposure, &
        use_start,m,checks=0
    integer, allocatable :: y(:)
    real(dp), allocatable :: x(:,:),z(:,:),off(:),exposure(:),trial(:),trial_score(:), &
        trial_info(:,:),expected(:),expected_cov(:,:),expected_bse(:), &
        expected_mu(:),expected_var(:),expected_main(:),expected_pi(:),expected_p0(:), &
        expected_prob(:,:),got_score(:),got_info(:,:),prob(:,:),mu(:),vars(:), &
        inflation(:),main(:)
    real(dp) :: trial_ll,ll,stats(3),max_error=0.0_dp
    logical :: ok
    type(zigp_results) :: fit, fit_default, bad
    character(len=1024) :: path
    path='test/fixtures/zigp_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    do case_id=1,ncases
        read(unit,*) n,k,q,p,make_const,with_offset,with_exposure,use_start
        m=k+q+1
        allocate(y(n),x(n,k),z(n,q),off(n),exposure(n),trial(m),trial_score(m), &
            trial_info(m,m),expected(m),expected_cov(m,m),expected_bse(m), &
            expected_mu(n),expected_var(n),expected_main(n),expected_pi(n),expected_p0(n), &
            expected_prob(n,7))
        do i=1,n
            read(unit,*) y(i),x(i,:),z(i,:),off(i),exposure(i)
        end do
        read(unit,*) trial
        read(unit,*) trial_ll
        read(unit,*) trial_score
        do i=1,m
            read(unit,*) trial_info(i,:)
        end do
        read(unit,*) expected
        do i=1,m
            read(unit,*) expected_cov(i,:)
        end do
        read(unit,*) expected_bse
        read(unit,*) expected_mu
        read(unit,*) expected_var
        read(unit,*) expected_main
        read(unit,*) expected_pi
        read(unit,*) expected_p0
        do i=1,n
            read(unit,*) expected_prob(i,:)
        end do
        read(unit,*) stats

        call zigp_loglike_score(y,x,z,trial,ll,got_score,ok,p,off,exposure)
        if (.not.ok) error stop 'Trial likelihood invalid'
        call check(ll,trial_ll,'trial loglike',case_id,2.0e-10_dp)
        call check_vec(got_score,trial_score,'trial score',case_id,3.0e-8_dp)
        call zigp_information(y,x,z,trial,got_info,ok,p,off,exposure)
        if (.not.ok) error stop 'Trial observed information invalid'
        call check_mat(got_info,trial_info,'trial info',case_id,3.0e-7_dp)
        prob=zigp_probabilities(x,z,expected,[(j,j=0,6)],p,off,exposure,ok)
        if (.not.ok) error stop 'Probability mass invalid'
        call check_mat(prob,expected_prob,'probability mass',case_id,3.0e-7_dp)
        if (make_const==1) then
            if (use_start==1) then
                fit=zero_inflated_generalized_poisson_fit(y,x(:,2:),z,p,off,exposure, &
                    add_intercept=.true.,start_params=trial,tol=2.0e-7_dp)
            else
                fit=zero_inflated_generalized_poisson_fit(y,x(:,2:),z,p,off,exposure, &
                    add_intercept=.true.,tol=2.0e-7_dp)
            end if
            if (.not.fit%inserted_intercept) error stop 'Intercept insertion not recorded'
        else
            if (use_start==1) then
                fit=zero_inflated_generalized_poisson_fit(y,x,z,p,off,exposure, &
                    start_params=trial,tol=2.0e-7_dp)
            else
                fit=zero_inflated_generalized_poisson_fit(y,x,z,p,off,exposure,tol=2.0e-7_dp)
            end if
        end if
        if (fit%status/=0) then
            print *, 'FAILED case',case_id,' GP-',p,' status',fit%status,fit%message, &
                'gradient/n',fit%gradient_inf_norm,'iterations',fit%iterations
            error stop 'ZIGP fit did not converge'
        end if
        if (fit%nobs/=n.or.fit%n_infl/=q.or.fit%n_exog/=k.or.fit%p/=p) &
            error stop 'Incorrect model dimensions'
        call check_vec(fit%params,expected,'MLE coefficients',case_id,8.0e-4_dp)
        call check_vec(fit%bse,expected_bse,'MLE standard errors',case_id,1.0e-3_dp)
        call check_mat(fit%cov_params,expected_cov,'MLE covariance',case_id,1.0e-3_dp)
        call check_vec(fit%fittedvalues,expected_mu,'fitted mixture means',case_id,7.0e-4_dp)
        call check_vec(fit%fitted_variance,expected_var,'fitted mixture variances',case_id,1.0e-3_dp)
        call check_vec(fit%main_mean,expected_main,'main fitted means',case_id,1.0e-3_dp)
        call check_vec(fit%inflation_prob,expected_pi,'fitted structural-zero probabilities',case_id,7.0e-4_dp)
        call check_vec(fit%prob_zero,expected_p0,'fitted zero probabilities',case_id,7.0e-4_dp)
        call check(fit%llf,stats(1),'MLE loglike',case_id,1.0e-7_dp)
        call check(fit%aic,stats(2),'AIC',case_id,1.0e-7_dp)
        call check(fit%bic,stats(3),'BIC',case_id,1.0e-7_dp)
        if (case_id==1) then
            fit_default=zero_inflated_generalized_poisson_fit(y,x,p=p,offset=off, &
                exposure=exposure,start_params=trial,tol=2.0e-7_dp)
            if (fit_default%status/=0.or..not.fit_default%default_inflation) &
                error stop 'Default constant inflation model fit failed'
            call check_vec(fit_default%params,fit%params,'constant gate equivalence',case_id,3.0e-5_dp)
            mu=fit_default%predict(x(1:1,:),offset=off(1:1),exposure=exposure(1:1),valid=ok)
            if (.not.ok) error stop 'Default-gate single-row prediction failed'
            call check(mu(1),expected_mu(1),'default-gate prediction',case_id,3.0e-5_dp)
            bad=zero_inflated_generalized_poisson_fit(y,x,p=3)
            if (bad%status/=1) error stop 'Invalid GP power must fail'
            bad=zero_inflated_generalized_poisson_fit(y,x,p=p,exposure=0.0_dp*exposure)
            if (bad%status/=1) error stop 'Zero exposure must fail'
            bad=zero_inflated_generalized_poisson_fit([-1,y(2:)],x,p=p)
            if (bad%status/=1) error stop 'Negative count must fail'
            bad=zero_inflated_generalized_poisson_fit(y,x,p=p,start_params=[0.0_dp])
            if (bad%status/=1) error stop 'Bad start parameter shape must fail'
        end if
        if (make_const==1) then
            mu=fit%predict(x(:,2:),z,off,exposure,ok)
            main=fit%predict_main(x(:,2:),z,off,exposure,ok)
            inflation=fit%predict_inflation(x(:,2:),z,off,exposure,ok)
            vars=fit%variance(x(:,2:),z,off,exposure,ok)
            prob=fit%predict_prob(x(:,2:),[(j,j=0,6)],z,off,exposure,ok)
        else
            mu=fit%predict(x,z,off,exposure,ok)
            main=fit%predict_main(x,z,off,exposure,ok)
            inflation=fit%predict_inflation(x,z,off,exposure,ok)
            vars=fit%variance(x,z,off,exposure,ok)
            prob=fit%predict_prob(x,[(j,j=0,6)],z,off,exposure,ok)
        end if
        if (.not.ok) error stop 'Prediction failed'
        call check_vec(mu,expected_mu,'predict mean',case_id,7.0e-4_dp)
        call check_vec(main,expected_main,'predict main',case_id,8.0e-4_dp)
        call check_vec(inflation,expected_pi,'predict inflation',case_id,8.0e-4_dp)
        call check_vec(vars,expected_var,'predict variance',case_id,1.0e-3_dp)
        call check_mat(prob,expected_prob,'predict masses',case_id,1.0e-3_dp)
        deallocate(y,x,z,off,exposure,trial,trial_score,trial_info,expected, &
            expected_cov,expected_bse,expected_mu,expected_var,expected_main, &
            expected_pi,expected_p0,expected_prob)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es11.3)', 'PASS ZIGP: ',ncases,' datasets, ',checks, &
        ' numerical comparisons, maximum scaled discrepancy ',max_error
contains
    subroutine check(value,reference,subject,idx,tolerance)
        real(dp), intent(in) :: value !! Computed number
        real(dp), intent(in) :: reference !! Python number
        character(len=*), intent(in) :: subject !! Quantity being checked
        integer, intent(in) :: idx !! Case number
        real(dp), intent(in) :: tolerance !! Maximum error
        real(dp) :: err
        err=abs(value-reference)/(1.0_dp+abs(reference))
        if (.not.(err<=tolerance)) then
            print *, 'Mismatch ',trim(subject),' case ',idx,' got ',value,' expected ',reference, ' err ',err
            error stop 'ZIGP numerical mismatch'
        end if
        max_error=max(max_error,err)
        checks=checks+1
    end subroutine check
    subroutine check_vec(values,reference,subject,idx,tolerance)
        real(dp), intent(in) :: values(:) !! Computed vector
        real(dp), intent(in) :: reference(:) !! Reference vector
        character(len=*), intent(in) :: subject !! Quantity
        integer, intent(in) :: idx !! Case
        real(dp), intent(in) :: tolerance !! Error tolerance
        integer :: ii
        if (size(values)/=size(reference)) error stop 'ZIGP vector dimensions differ'
        do ii=1,size(values)
            call check(values(ii),reference(ii),subject,idx,tolerance)
        end do
    end subroutine check_vec
    subroutine check_mat(values,reference,subject,idx,tolerance)
        real(dp), intent(in) :: values(:,:) !! Computed matrix
        real(dp), intent(in) :: reference(:,:) !! Reference matrix
        character(len=*), intent(in) :: subject !! Quantity
        integer, intent(in) :: idx !! Case
        real(dp), intent(in) :: tolerance !! Error tolerance
        integer :: ii
        if (any(shape(values)/=shape(reference))) error stop 'ZIGP matrix dimensions differ'
        do ii=1,size(values,1)
            call check_vec(values(ii,:),reference(ii,:),subject,idx,tolerance)
        end do
    end subroutine check_mat
end program test_zigp
