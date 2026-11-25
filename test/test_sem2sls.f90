! SPDX-License-Identifier: MIT
! Numerical tests against Python statsmodels.sandbox.sysreg.Sem2SLS.
program test_sem2sls
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : sem2sls_fit, sem2sls_results
    implicit none
    type(sem2sls_results) :: fit,bad
    integer :: u,case_id,ncases,n,m,kmax,l,ivflag,checks,i,j,e,p
    integer, allocatable :: nreg(:),mask_int(:,:)
    logical, allocatable :: endog(:,:)
    real(dp), allocatable :: x(:,:,:),z(:,:),y(:,:),xhat_ref(:,:,:),coeff_ref(:), &
        cov2_ref(:,:),se2_ref(:),coviv_ref(:,:),seiv_ref(:),pred2_ref(:,:), &
        pred_ref(:,:),resid_ref(:,:),r2_ref(:,:),scale2_ref(:),scaleiv_ref(:),pred(:,:),zbad(:,:)
    real(dp) :: worst,nan
    logical :: ok
    character(len=512) :: fixture

    fixture='test/fixtures/sem2sls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncases
    checks=0
    worst=0.0_dp
    do case_id=1,ncases
        read(u,*) n,m,kmax,l,ivflag
        allocate(nreg(m),mask_int(kmax,m),endog(kmax,m),z(n,l),y(n,m),x(n,kmax,m))
        read(u,*) nreg
        read(u,*) mask_int
        endog=mask_int/=0
        p=sum(nreg)
        allocate(coeff_ref(p),se2_ref(p),seiv_ref(p),scale2_ref(m),scaleiv_ref(m), &
            r2_ref(kmax,m),xhat_ref(n,kmax,m),pred2_ref(n,m),pred_ref(n,m), &
            resid_ref(n,m),cov2_ref(p,p),coviv_ref(p,p))
        do i=1,n
            read(u,*) z(i,:),y(i,:),((x(i,j,e),j=1,kmax),e=1,m)
        end do
        read(u,*) coeff_ref
        read(u,*) se2_ref
        read(u,*) seiv_ref
        read(u,*) scale2_ref
        read(u,*) scaleiv_ref
        read(u,*) r2_ref
        read(u,*) xhat_ref
        read(u,*) pred2_ref
        read(u,*) pred_ref
        read(u,*) resid_ref
        read(u,*) cov2_ref
        read(u,*) coviv_ref
        fit=sem2sls_fit(y,x,nreg,z,endog)
        if (fit%status/=0) then
            print *, 'Reference case=',case_id,' error=',trim(fit%message)
            error stop 'Sem2SLS failed valid dataset'
        end if
        if ((fit%iv_cov_valid .neqv. (ivflag==1)) .or. fit%nobs/=n .or. &
            fit%nequations/=m .or. fit%n_instruments/=l .or. &
            fit%n_endogenous/=count(endog)) error stop 'Sem2SLS metadata failure'
        call check_vector(fit%params,coeff_ref,'params',case_id)
        call check_vector(fit%bse_stage2,se2_ref,'naive stage2 bse',case_id)
        call check_vector(fit%bse_iv,seiv_ref,'conventional IV bse',case_id)
        call check_vector(fit%scale_stage2,scale2_ref,'stage2 scale',case_id)
        call check_vector(fit%scale_iv,scaleiv_ref,'structural IV scale',case_id)
        call check_matrix(fit%first_stage_r2,r2_ref,'first-stage R-squared',case_id)
        call check_cube(fit%projected_exog,xhat_ref,'projected design',case_id)
        call check_matrix(fit%projected_fitted,pred2_ref,'projected predictions',case_id)
        call check_matrix(fit%fittedvalues,pred_ref,'structural predictions',case_id)
        call check_matrix(fit%resid,resid_ref,'structural residuals',case_id)
        call check_matrix(fit%cov_stage2,cov2_ref,'stage2 covariance',case_id)
        call check_matrix(fit%cov_iv,coviv_ref,'IV covariance',case_id)
        pred=fit%predict(x(1:1,:,:),ok)
        if (.not.ok .or. size(pred,1)/=1 .or. size(pred,2)/=m) &
            error stop 'Sem2SLS one-observation prediction failure'
        call check_vector(pred(1,:),pred_ref(1,:),'single prediction',case_id)
        if (case_id==1) then
            bad=sem2sls_fit(y,x,nreg(:m-1),z,endog)
            if (bad%status==0) error stop 'Sem2SLS allowed mismatched nreg'
            bad=sem2sls_fit(y,x,nreg,z(:n-1,:),endog)
            if (bad%status==0) error stop 'Sem2SLS allowed mismatched instrument rows'
            bad=sem2sls_fit(y,x,nreg,z,endog(:kmax-1,:))
            if (bad%status==0) error stop 'Sem2SLS allowed mismatched mask'
            bad=sem2sls_fit(y,x,nreg,z,endog(:,1:m-1))
            if (bad%status==0) error stop 'Sem2SLS allowed mismatched mask equations'
            zbad=z
            zbad(:,2)=zbad(:,1)
            bad=sem2sls_fit(y,x,nreg,zbad,endog)
            if (bad%status==0) error stop 'Sem2SLS allowed linearly dependent instruments'
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            zbad=z
            zbad(1,1)=nan
            bad=sem2sls_fit(y,x,nreg,zbad,endog)
            if (bad%status==0) error stop 'Sem2SLS allowed NaN instruments'
            pred=fit%predict(x(:,:,:m-1),ok)
            if (ok) error stop 'Sem2SLS allowed incorrect prediction equation count'
        end if
        deallocate(nreg,mask_int,endog,z,y,x,coeff_ref,se2_ref,seiv_ref,scale2_ref,scaleiv_ref, &
            r2_ref,xhat_ref,pred2_ref,pred_ref,resid_ref,cov2_ref,coviv_ref)
    end do
    close(u)
    print '(a,i0,a,i0,a,es12.4)', 'PASS Sem2SLS cases=',ncases, &
        ', numerical comparisons=',checks,', largest scaled error=',worst
contains
    subroutine check(got,ref,name,id)
        real(dp), intent(in) :: got   !! Fortran result
        real(dp), intent(in) :: ref   !! Reference value
        character(len=*), intent(in) :: name !! Metric description
        integer, intent(in) :: id !! Reference case
        real(dp) :: err
        err=abs(got-ref)/max(1.0_dp,abs(got),abs(ref))
        checks=checks+1
        worst=max(err,worst)
        if (.not.(err<=1.0e-7_dp)) then
            print *, 'case ',id,' ',name,': ',got,ref,' error=',err
            error stop 'Sem2SLS numerical mismatch'
        end if
    end subroutine check
    subroutine check_vector(got,ref,name,id)
        real(dp), intent(in) :: got(:)  !! Values
        real(dp), intent(in) :: ref(:)  !! References
        character(len=*), intent(in) :: name !! Metric name
        integer, intent(in) :: id       !! Case number
        integer :: a
        if (size(got)/=size(ref)) error stop 'Vector dimension error'
        do a=1,size(got)
            call check(got(a),ref(a),name,id)
        end do
    end subroutine check_vector
    subroutine check_matrix(got,ref,name,id)
        real(dp), intent(in) :: got(:,:) !! Values
        real(dp), intent(in) :: ref(:,:) !! References
        character(len=*), intent(in) :: name !! Metric name
        integer, intent(in) :: id !! Case number
        integer :: a,b
        if (any(shape(got)/=shape(ref))) error stop 'Matrix dimension error'
        do b=1,size(got,2)
            do a=1,size(got,1)
                call check(got(a,b),ref(a,b),name,id)
            end do
        end do
    end subroutine check_matrix
    subroutine check_cube(got,ref,name,id)
        real(dp), intent(in) :: got(:,:,:) !! Values
        real(dp), intent(in) :: ref(:,:,:) !! References
        character(len=*), intent(in) :: name !! Metric name
        integer, intent(in) :: id !! Case number
        integer :: a,b,c
        if (any(shape(got)/=shape(ref))) error stop 'Cube dimension error'
        do c=1,size(got,3)
            do b=1,size(got,2)
                do a=1,size(got,1)
                    call check(got(a,b,c),ref(a,b,c),name,id)
                end do
            end do
        end do
    end subroutine check_cube
end program test_sem2sls
