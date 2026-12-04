! SPDX-License-Identifier: MIT
! Numerical parity with statsmodels.treatment.treatment_effects (return_results=False).
program test_treatment_effects
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : teffects_fit, treatment_effects_fit, treatment_effects_results
    implicit none
    integer, parameter :: dp=real64
    type(treatment_effects_results) :: fit,bad
    real(dp), allocatable :: y(:),x(:,:),z(:,:),p(:),logit_beta(:),beta0(:),beta1(:)
    real(dp) :: reference(3,11),errmax,nan
    integer, allocatable :: treatment(:),bad_treatment(:)
    integer :: u,n,k,q,ncases,case_id,j,which,checks,group
    character(len=30) :: choices(11)
    character(len=512) :: path
    choices=[character(len=30) :: 'ipw','ipw','ipw', 'ra','ra','ra', &
        'aipw','aipw_wls','ipw_ra','ipw_ra','ipw_ra']
    path='test/fixtures/treatment_effects_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0
    errmax=0.0_dp
    do case_id=1,ncases
        read(u,*) n,k,q
        allocate(y(n),x(n,k),z(n,q),p(n),treatment(n),logit_beta(q),beta0(k),beta1(k))
        do j=1,n
            read(u,*) y(j),treatment(j),x(j,:),z(j,:),p(j)
        end do
        read(u,*) logit_beta
        read(u,*) beta0
        read(u,*) beta1
        do j=1,11
            read(u,*) reference(:,j)
        end do
        do which=1,11
            group=-1
            if (which==2 .or. which==5 .or. which==10) group=0
            if (which==3 .or. which==6 .or. which==11) group=1
            fit=teffects_fit(y,x,treatment,trim(choices(which)),propensity=p,effect_group=group)
            if (fit%status/=0) then
                print *, 'Dataset ',case_id,' method ',trim(choices(which)),trim(fit%message)
                error stop 'Treatment estimator failed on reference data'
            end if
            if (fit%effect_group/=group) error stop 'Target group metadata mismatch'
            if (fit%nobs/=n .or. fit%n0+fit%n1/=n) error stop 'Wrong observation counts'
            call check(fit%ate,reference(1,which),'ATE',case_id,5.0e-8_dp)
            call check(fit%pom0,reference(2,which),'POM0',case_id,5.0e-8_dp)
            call check(fit%pom1,reference(3,which),'POM1',case_id,5.0e-8_dp)
            call check(fit%ate,fit%pom1-fit%pom0,'POM difference',case_id,5.0e-14_dp)
            if (which==4 .or. which==7) then
                call check_array(fit%params0,beta0,'Control OLS coefficients',case_id,1.0e-8_dp)
                call check_array(fit%params1,beta1,'Treated OLS coefficients',case_id,1.0e-8_dp)
            end if
            if (which==7 .and. mod(case_id,2)==0) then
                bad=treatment_effects_fit(y,x,treatment,'AIPW',propensity_exog=z)
                if (bad%status/=0) then
                    print *,trim(bad%message)
                    error stop 'Internally fitted logistic propensity failed'
                end if
                if (.not.bad%fitted_propensity) error stop 'Logistic fit flag'
                call check_array(bad%propensity,p,'Logistic propensity',case_id,2.0e-7_dp)
                call check_array(bad%propensity_params,logit_beta,'Logit beta',case_id,2.0e-6_dp)
                call check(bad%ate,reference(1,7),'Internally fitted AIPW',case_id,2.0e-7_dp)
            end if
        end do
        if (case_id==1) then
            bad=teffects_fit(y,x,treatment,'aipw')
            if (bad%status==0) error stop 'AIPW accepted missing propensity'
            bad=teffects_fit(y,x,treatment,'ra')
            if (bad%status/=0) error stop 'RA should not need propensity'
            call check(bad%ate,reference(1,4),'RA without propensity',case_id,1.0e-8_dp)
            bad=teffects_fit(y,x,treatment,'aipw',propensity=p,effect_group=1)
            if (bad%status/=0.or..not.bad%inference_valid) error stop 'AIPW ATT target failed'
            bad=teffects_fit(y,x,treatment,'unknown',propensity=p)
            if (bad%status==0) error stop 'Accepted unknown treatment method'
            bad=teffects_fit(y(:3),x(:3,:),treatment(:3),'ra')
            if (bad%status==0) error stop 'Accepted undersized data'
            bad_treatment=treatment
            bad_treatment(1)=2
            bad=teffects_fit(y,x,bad_treatment,'ra')
            if (bad%status==0) error stop 'Accepted nonbinary treatment indicator'
            bad=teffects_fit(y,x,treatment,'ipw',propensity=p(:n-1))
            if (bad%status==0) error stop 'Accepted truncated propensity array'
            p(1)=0.0_dp
            bad=teffects_fit(y,x,treatment,'ipw',propensity=p)
            if (bad%status==0) error stop 'Accepted zero propensity'
            p(1)=1.0_dp
            bad=teffects_fit(y,x,treatment,'ipw',propensity=p)
            if (bad%status==0) error stop 'Accepted unit propensity'
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            p(1)=nan
            bad=teffects_fit(y,x,treatment,'ipw',propensity=p)
            if (bad%status==0) error stop 'Accepted NaN propensity'
        end if
        deallocate(y,x,z,p,treatment,logit_beta,beta0,beta1)
    end do
    close(u)
    print '(a,i0,a,i0,a,es12.4)', 'PASS treatment effects datasets=',ncases, &
        ', comparisons=',checks,', maximum scaled discrepancy=',errmax
contains
    subroutine check(actual,reference,label,case_id,tol)
        real(dp), intent(in) :: actual    !! Value computed in Fortran
        real(dp), intent(in) :: reference !! Python reference
        character(len=*), intent(in) :: label !! Test label
        integer, intent(in) :: case_id   !! Dataset number
        real(dp), intent(in) :: tol      !! Scaled numerical tolerance
        real(dp) :: error_scaled
        error_scaled=abs(actual-reference)/max(1.0_dp,abs(actual),abs(reference))
        checks=checks+1
        errmax=max(errmax,error_scaled)
        if (.not.(error_scaled<=tol)) then
            print *,case_id,label,actual,reference,error_scaled
            error stop 'Treatment effect numerical mismatch'
        end if
    end subroutine check
    subroutine check_array(actual,reference,label,case_id,tol)
        real(dp), intent(in) :: actual(:)    !! Fortran vector
        real(dp), intent(in) :: reference(:) !! Python vector
        character(len=*), intent(in) :: label !! Test label
        integer, intent(in) :: case_id       !! Dataset index
        real(dp), intent(in) :: tol          !! Scaled tolerance
        integer :: i
        if (size(actual)/=size(reference)) error stop 'Treatment effects vector shape'
        do i=1,size(actual)
            call check(actual(i),reference(i),label,case_id,tol)
        end do
    end subroutine check_array
end program test_treatment_effects
