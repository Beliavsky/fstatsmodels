! Reference checks for statsmodels.regression.feasible_gls.GLSHet.
program test_feasible_gls
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : feasible_gls_fit, gls_het_fit, feasible_gls_results
    implicit none
    real(dp), allocatable :: y(:),x(:,:),z(:,:),w(:),beta(:),bse(:),cov(:,:), &
        fitted(:),resid(:),wref(:),mh(:,:),vh(:,:),vcoef(:),vfit(:),pred(:),vpred(:)
    real(dp) :: scale,ssr,llf,rsq,worst
    integer :: nc,case_id,n,k,q,it,ilink,iweight,mc,vc,unit,checks
    character(len=512) :: path
    character(len=16) :: link
    type(feasible_gls_results) :: fit,bad

    path='test/fixtures/feasible_gls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) nc
    checks=0
    worst=0.0_dp
    do case_id=1,nc
        read(unit,*) n,k,q,it,ilink,iweight,mc,vc
        allocate(y(n),x(n,k),z(n,q),w(n),beta(k+mc),bse(k+mc), &
                 cov(k+mc,k+mc),fitted(n),resid(n),wref(n),mh(k+mc,it), &
                 vh(q+vc,it-1))
        read(unit,*) y
        read(unit,*) x
        read(unit,*) z
        read(unit,*) w
        read(unit,*) beta
        read(unit,*) bse
        read(unit,*) cov
        read(unit,*) fitted
        read(unit,*) resid
        read(unit,*) wref
        read(unit,*) mh
        if (it>1) then
            read(unit,*) vh
            allocate(vcoef(q+vc),vfit(n))
            read(unit,*) vcoef
            read(unit,*) vfit
        else
            read(unit,'(a)') path  ! Consume the empty variance-history record.
        end if
        read(unit,*) scale,ssr,llf,rsq
        link='identity'
        if (ilink==1) link='log'
        if (iweight==1) then
            fit=feasible_gls_fit(y,x,z,max_iter=it,variance_link=trim(link),weights=w, &
                                 add_intercept=mc==1,add_variance_intercept=vc==1)
        else
            fit=feasible_gls_fit(y,x,z,max_iter=it,variance_link=trim(link), &
                                 add_intercept=mc==1,add_variance_intercept=vc==1)
        end if
        if (fit%status/=0) then
            print *, 'Case ',case_id,' : ',trim(fit%message)
            error stop 'GLSHet fit failed'
        end if
        if (fit%iterations/=it) error stop 'GLSHet iterations mismatch'
        call cv(fit%mean_model%params,beta,'regression coefficients',case_id)
        call cv(fit%mean_model%bse,bse,'regression standard errors',case_id)
        call cm(fit%mean_model%cov_params,cov,'regression covariance',case_id)
        call cv(fit%mean_model%fittedvalues,fitted,'fitted values',case_id)
        call cv(fit%mean_model%resid,resid,'residuals',case_id)
        call cv(fit%weights,wref,'WLS precision weights',case_id)
        call cm(fit%mean_param_history,mh,'coefficient history',case_id)
        if (it>1) then
            if (.not.fit%updated_variance) error stop 'GLSHet variance update missing'
            call cm(fit%variance_param_history,vh,'variance coefficients history',case_id)
            call cv(fit%variance_model%params,vcoef,'final variance coefficients',case_id)
            call cv(fit%fitted_variance,vfit,'modeled variances',case_id)
            vpred=fit%predict_variance(z(1:1,:))
            call check(vpred(1),vfit(1),'one-row predicted variance',case_id)
        else
            if (fit%updated_variance) error stop 'unexpected GLSHet variance update'
        end if
        pred=fit%predict(x(1:1,:))
        call check(pred(1),fitted(1),'one-row mean prediction',case_id)
        call check(fit%mean_model%scale,scale,'scale',case_id)
        call check(fit%mean_model%ssr,ssr,'weighted sum of squares',case_id)
        call check(fit%mean_model%llf,llf,'log likelihood',case_id)
        call check(fit%mean_model%rsquared,rsq,'weighted R-squared',case_id)
        if (case_id==1) then
            bad=gls_het_fit(y,x,z,max_iter=0)
            if (bad%status==0) error stop 'Accepted invalid iteration count'
            bad=feasible_gls_fit(y,x,z,variance_link='inverse')
            if (bad%status==0) error stop 'Accepted unknown link'
            bad=feasible_gls_fit(y,x,z,weights=w(:n-1))
            if (bad%status==0) error stop 'Accepted invalid weights shape'
            w(1)=-1.0_dp
            bad=feasible_gls_fit(y,x,z,weights=w)
            if (bad%status==0) error stop 'Accepted negative initial weight'
            w(1)=1.0_dp
            bad=feasible_gls_fit(y,x,z(:n-1,:))
            if (bad%status==0) error stop 'Accepted mismatched variance design'
            y(1)=ieee_value(0.0_dp,ieee_quiet_nan)
            bad=feasible_gls_fit(y,x,z)
            if (bad%status==0) error stop 'Accepted nonfinite response'
        end if
        deallocate(y,x,z,w,beta,bse,cov,fitted,resid,wref,mh,vh)
        if (allocated(vcoef)) deallocate(vcoef)
        if (allocated(vfit)) deallocate(vfit)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es12.4)', 'PASS feasible GLS cases=',nc, &
        ', numerical comparisons=',checks,', largest scaled error=',worst
contains
    subroutine check(got,ref,name,id)
        real(dp), intent(in) :: got    !! Fortran value
        real(dp), intent(in) :: ref    !! Python reference
        character(len=*), intent(in) :: name !! Metric
        integer, intent(in) :: id     !! Dataset ID
        real(dp) :: err
        err=abs(got-ref)/max(1.0_dp,abs(got),abs(ref))
        checks=checks+1
        worst=max(worst,err)
        if (.not.(err<=1.0e-8_dp)) then
            print *, id,trim(name),got,ref,' relative=',err
            error stop 'GLSHet reference discrepancy'
        end if
    end subroutine check
    subroutine cv(got,ref,name,id)
        real(dp), intent(in) :: got(:) !! Fortran vector
        real(dp), intent(in) :: ref(:) !! Reference vector
        character(len=*), intent(in) :: name !! Metric
        integer, intent(in) :: id !! Dataset ID
        integer :: j
        if (size(got)/=size(ref)) error stop 'GLSHet vector dimension mismatch'
        do j=1,size(got)
            call check(got(j),ref(j),name,id)
        end do
    end subroutine cv
    subroutine cm(got,ref,name,id)
        real(dp), intent(in) :: got(:,:) !! Fortran matrix
        real(dp), intent(in) :: ref(:,:) !! Reference matrix
        character(len=*), intent(in) :: name !! Metric
        integer, intent(in) :: id !! Dataset ID
        integer :: i,j
        if (any(shape(got)/=shape(ref))) error stop 'GLSHet matrix dimension mismatch'
        do j=1,size(got,2)
            do i=1,size(got,1)
                call check(got(i,j),ref(i,j),name,id)
            end do
        end do
    end subroutine cm
end program test_feasible_gls
