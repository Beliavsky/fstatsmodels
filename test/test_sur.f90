! SPDX-License-Identifier: MIT
! SUR reference checks, using dense NumPy normal equations and statsmodels.GLS.
program test_sur
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : sur_fit, seemingly_unrelated_fit, sur_results, ols, regression_results
    implicit none
    integer, parameter :: dp=real64
    type(sur_results) :: fit,bad
    type(regression_results) :: single
    real(dp), allocatable :: y(:,:), x(:,:,:), covariance(:,:), sigma(:,:), &
        beta_ref(:),bse_ref(:),sigma_ref(:,:),cov_ref(:,:),pred_ref(:,:),res_ref(:,:), &
        predicted(:,:), bad_sigma(:,:),x_deficient(:,:,:)
    real(dp) :: metrics(5),worst,nan
    integer, allocatable :: nreg(:)
    integer :: u,case_id,ncases,n,m,kmax,mode,i,j,e,p,iterations,checks
    character(len=512) :: fixture
    logical :: ok

    fixture='test/fixtures/sur_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0
    worst=0.0_dp
    do case_id=1,ncases
        read(u,*) n,m,kmax,mode
        allocate(nreg(m),y(n,m),x(n,kmax,m),sigma(m,m))
        read(u,*) nreg
        p=sum(nreg)
        allocate(beta_ref(p),bse_ref(p),sigma_ref(m,m),cov_ref(p,p),pred_ref(n,m),res_ref(n,m))
        do i=1,m
            read(u,*) sigma(i,:)
        end do
        do i=1,n
            read(u,*) y(i,:),((x(i,j,e),j=1,kmax),e=1,m)
        end do
        read(u,*) beta_ref
        read(u,*) bse_ref
        do i=1,m
            read(u,*) sigma_ref(i,:)
        end do
        do i=1,p
            read(u,*) cov_ref(i,:)
        end do
        do i=1,n
            read(u,*) pred_ref(i,:)
        end do
        do i=1,n
            read(u,*) res_ref(i,:)
        end do
        read(u,*) metrics
        read(u,*) iterations

        select case(mode)
        case(0)
            fit=sur_fit(y,x,nreg,sigma=sigma)
        case(1)
            fit=sur_fit(y,x,nreg)
        case(2)
            fit=seemingly_unrelated_fit(y,x,nreg,iterative=.true.)
        case default
            error stop 'SUR fixture mode invalid'
        end select
        if (fit%status/=0) then
            print *, case_id, trim(fit%message)
            error stop 'SUR failed valid reference case'
        end if
        if (fit%iterations/=iterations) then
            print *, case_id,fit%iterations,iterations
            error stop 'SUR incorrect iterations'
        end if
        if (fit%estimated_sigma .neqv. (mode/=0)) error stop 'SUR estimated sigma flag'
        if (.not.fit%converged) error stop 'SUR failed convergence flag'
        if (fit%nobs/=n.or.fit%nequations/=m) error stop 'SUR metadata mismatch'
        if (any(fit%nreg/=nreg)) error stop 'SUR regressor counts mismatch'
        call check_array(fit%params,beta_ref,'SUR coefficients',case_id,3.0e-8_dp)
        call check_array(fit%bse,bse_ref,'SUR standard errors',case_id,3.0e-8_dp)
        call check_matrix(fit%sigma,sigma_ref,'SUR sigma',case_id,3.0e-8_dp)
        call check_matrix(fit%cov_params,cov_ref,'SUR covariance',case_id,3.0e-8_dp)
        call check_matrix(fit%fittedvalues,pred_ref,'SUR fitted values',case_id,3.0e-8_dp)
        call check_matrix(fit%resid,res_ref,'SUR residuals',case_id,3.0e-8_dp)
        call check(fit%llf,metrics(1),'SUR likelihood',case_id,3.0e-8_dp)
        call check(fit%aic,metrics(2),'SUR AIC',case_id,3.0e-8_dp)
        call check(fit%bic,metrics(3),'SUR BIC',case_id,3.0e-8_dp)
        call check(fit%logdet_sigma,metrics(4),'SUR log determinant',case_id,3.0e-8_dp)
        if (fit%gradient_inf_norm>3.0e-7_dp) error stop 'SUR score not stationary'
        predicted=fit%predict(x(1:1,:,:),ok)
        if (.not.ok.or.size(predicted,1)/=1.or.size(predicted,2)/=m) error stop 'SUR single prediction'
        call check_array(predicted(1,:),pred_ref(1,:),'SUR one-row prediction',case_id,3.0e-8_dp)
        if (mod(case_id-1,11)==0) then
            do e=1,m
                single=ols(y(:,e),x(:,1:nreg(e),e))
                if (single%status/=0) error stop 'Separate OLS failed'
                call check_array(fit%params(fit%offsets(e):fit%offsets(e+1)-1), &
                    single%params,'SUR equal designs = OLS',case_id,3.0e-9_dp)
            end do
        end if
        if (case_id==1) then
            bad_sigma=sigma
            bad_sigma(1,2)=bad_sigma(1,2)+0.125_dp
            bad=sur_fit(y,x,nreg,sigma=bad_sigma)
            if (bad%status==0) error stop 'SUR accepted asymmetric sigma'
            bad_sigma=sigma
            bad_sigma(2,:)=bad_sigma(1,:)
            bad_sigma(:,2)=bad_sigma(:,1)
            bad=sur_fit(y,x,nreg,sigma=bad_sigma)
            if (bad%status==0) error stop 'SUR accepted singular sigma'
            bad=sur_fit(y,x,nreg,sigma=sigma,iterative=.true.)
            if (bad%status==0) error stop 'SUR accepted iterated known sigma'
            bad=sur_fit(y(:2,:),x(:2,:,:),nreg)
            if (bad%status==0) error stop 'SUR accepted n <= regressors'
            x_deficient=x
            x_deficient(:,2,1)=x_deficient(:,1,1)
            bad=sur_fit(y,x_deficient,nreg)
            if (bad%status==0) error stop 'SUR accepted rank deficient equation'
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            x_deficient=x
            x_deficient(1,1,1)=nan
            bad=sur_fit(y,x_deficient,nreg)
            if (bad%status==0) error stop 'SUR accepted NaN in design'
            predicted=fit%predict(x(:,1:1,:),ok)
            if (ok) error stop 'SUR accepted undersized prediction design'
        end if
        deallocate(nreg,y,x,sigma,beta_ref,bse_ref,sigma_ref,cov_ref,pred_ref,res_ref)
    end do
    close(u)
    print '(a,i0,a,i0,a,es12.4)', 'PASS SUR datasets=',ncases, &
        ', comparisons=',checks,', maximum scaled discrepancy=',worst
contains
    subroutine check(actual,reference,label,case_id,tol)
        real(dp), intent(in) :: actual    !! Fortran result
        real(dp), intent(in) :: reference !! Python reference
        character(len=*), intent(in) :: label !! Description
        integer, intent(in) :: case_id   !! Data set number
        real(dp), intent(in) :: tol      !! Maximum scaled difference
        real(dp) :: err
        err=abs(actual-reference)/max(1.0_dp,abs(actual),abs(reference))
        checks=checks+1
        worst=max(worst,err)
        if (.not.(err<=tol)) then
            print *,case_id,label,actual,reference,err
            error stop 'SUR reference numerical mismatch'
        end if
    end subroutine check
    subroutine check_array(actual,reference,label,case_id,tol)
        real(dp), intent(in) :: actual(:)    !! Computed vector
        real(dp), intent(in) :: reference(:) !! Reference vector
        character(len=*), intent(in) :: label !! Comparison description
        integer, intent(in) :: case_id       !! Dataset index
        real(dp), intent(in) :: tol          !! Tolerance
        integer :: k
        if (size(actual)/=size(reference)) error stop 'SUR vector shape'
        do k=1,size(actual)
            call check(actual(k),reference(k),label,case_id,tol)
        end do
    end subroutine check_array
    subroutine check_matrix(actual,reference,label,case_id,tol)
        real(dp), intent(in) :: actual(:,:)    !! Computed matrix
        real(dp), intent(in) :: reference(:,:) !! Reference matrix
        character(len=*), intent(in) :: label !! Description
        integer, intent(in) :: case_id        !! Dataset index
        real(dp), intent(in) :: tol           !! Tolerance
        integer :: i,j
        if (any(shape(actual)/=shape(reference))) error stop 'SUR matrix shape'
        do j=1,size(actual,2)
            do i=1,size(actual,1)
                call check(actual(i,j),reference(i,j),label,case_id,tol)
            end do
        end do
    end subroutine check_matrix
end program test_sur
