! SPDX-License-Identifier: MIT
program test_qif
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_qif, only : qif_fit, qif_objective, qif_results, qif_objective_results
    implicit none
    type(qif_results) :: fit
    type(qif_objective_results) :: obj
    real(dp), allocatable :: y(:),x(:,:),start(:),grad(:),cmat(:,:),mean(:),dscore(:,:)
    real(dp), allocatable :: ref_params(:),ref_bse(:),ref_cov(:,:)
    integer, allocatable :: groups(:)
    real(dp) :: qref, qfit_ref, scale_ref, error, maxerr, maxfit, rel
    integer :: n,p,ng,kind,mode,case_id,total,unit,i,j,d,nchecks
    character(len=16) :: family,cov
    character(len=512) :: filename
    character(len=60) :: msg

    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/qif_statsmodels_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) total
    maxerr=0.0_dp
    maxfit=0.0_dp
    nchecks=0
    do case_id=1,total
        read(unit,*) n,p,kind,mode
        d=p*(mode+1)
        allocate(y(n),x(n,p),groups(n),start(p),grad(p),cmat(d,d),mean(d), &
                 dscore(d,p),ref_params(p),ref_bse(p),ref_cov(p,p))
        do i=1,n
            read(unit,*) groups(i),y(i),x(i,:)
        end do
        read(unit,*) start
        read(unit,*) qref
        read(unit,*) grad
        read(unit,*) ((cmat(i,j),j=1,d),i=1,d)
        read(unit,*) mean
        read(unit,*) ((dscore(i,j),j=1,p),i=1,d)
        read(unit,*) ref_params
        read(unit,*) ref_bse
        read(unit,*) ((ref_cov(i,j),j=1,p),i=1,p)
        read(unit,*) qfit_ref,scale_ref
        select case (kind)
        case(0)
            family='gaussian'
        case(1)
            family='poisson'
        case(2)
            family='binomial'
        end select
        select case (mode)
        case(0)
            cov='independence'
        case(1)
            cov='exchangeable'
        case(2)
            cov='autoregressive'
        end select
        obj=qif_objective(y,x,groups,start,family,cov)
        if (obj%status/=0) then
            print *, 'Objective failed case ',case_id,trim(obj%message)
            error stop 10
        end if
        call verify([obj%qif],[qref],2.e-8_dp,'objective',maxerr)
        call verify(obj%gradient,grad,2.e-8_dp,'gradient',maxerr)
        call verify(obj%mean_score,mean,2.e-8_dp,'moments',maxerr)
        do i=1,d
            call verify(obj%cmat(i,:),cmat(i,:),2.e-8_dp,'moment covariance',maxerr)
            call verify(obj%score_deriv(i,:),dscore(i,:),2.e-8_dp,'moment derivatives',maxerr)
        end do
        fit=qif_fit(y,x,groups,family,cov,start_params=start,gtol=1.e-7_dp,tol=1.e-11_dp)
        if (fit%status/=0) then
            print *, 'Fit failed case ',case_id,trim(fit%message),fit%iterations
            error stop 11
        end if
        call verify(fit%params,ref_params,2.e-4_dp,'fitted coefficients',maxfit)
        call verify(fit%bse,ref_bse,2.e-4_dp,'standard errors',maxfit)
        do i=1,p
            call verify(fit%cov_params(i,:),ref_cov(i,:),2.e-4_dp,'parameter covariance',maxfit)
        end do
        call verify([fit%qif,fit%scale],[qfit_ref,scale_ref],2.e-4_dp,'fitted QIF/scale',maxfit)
        call verify(fit%predict(x),fit%fittedvalues,2.e-12_dp,'predict',maxerr)
        if (fit%nobs/=n .or. fit%n_groups<=0) error stop 'Inconsistent QIF result metadata'
        if (.not.allocated(fit%qif_history)) error stop 'Missing QIF iteration history'
        deallocate(y,x,groups,start,grad,cmat,mean,dscore,ref_params,ref_bse,ref_cov)
    end do
    close(unit)
    allocate(y(8),x(8,2),groups(8),start(2))
    y=1.0_dp
    x(:,1)=1.0_dp
    x(:,2)=[(real(i,dp),i=1,8)]
    groups=[1,1,1,1,2,2,2,2]
    fit=qif_fit(y,x,groups)
    if (fit%status==0) error stop 'Too few independent clusters accepted'
    obj=qif_objective(y,x,groups,[0.0_dp],cov_struct='independence')
    if (obj%status==0) error stop 'Invalid parameter length accepted'
    groups=[1,1,2,2,3,3,4,4]
    obj=qif_objective(y,x,groups,start,cov_struct='autoregressive')
    if (obj%status==0) error stop 'Too-small AR groups accepted'
    fit=qif_fit(y,x,groups,family='unknown')
    if (fit%status==0) error stop 'Invalid family accepted'
    fit=qif_fit(y,x,groups,maxiter=0)
    if (fit%status==0) error stop 'Invalid maximum iterations accepted'
    y(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    obj=qif_objective(y,x,groups,[0.0_dp,0.0_dp])
    if (obj%status==0) error stop 'Nonfinite response accepted'
    ! An equal-size Gaussian cluster intercept makes the exchangeable basis
    ! moment covariance singular; all AR(1) bases plus an intercept have an
    ! exact linear relation for identity-link Gaussian regression.
    block
        real(dp) :: yy(120), xx(120,2)
        integer :: gg(120), h
        do h=1,120
            gg(h)=1+(h-1)/4
            xx(h,1)=1.0_dp
            xx(h,2)=sin(real(h,dp)*0.23_dp)
            yy(h)=0.4_dp+0.2_dp*xx(h,2)+0.1_dp*cos(real(h,dp)*1.27_dp)
        end do
        obj=qif_objective(yy,xx,gg,[0.1_dp,0.15_dp], &
                          cov_struct='exchangeable')
        if (obj%status==0) error stop 'Redundant exchangeable moments were not diagnosed'
        obj=qif_objective(yy,xx,gg,[0.1_dp,0.15_dp], &
                          cov_struct='autoregressive')
        if (obj%status==0) error stop 'Redundant autoregressive moments were not diagnosed'
    end block
    print '(a,i0,a,i0,a,es13.5,a,es13.5)', &
        'QIF: passed ',total,' reference datasets; ',nchecks,' assertions, max objective error ',maxerr, &
        ', max fitted error ',maxfit
contains
    subroutine verify(a,b,limit,label,maxerror)
        real(dp), intent(in) :: a(:)        !! Fortran estimate
        real(dp), intent(in) :: b(:)        !! Python independent reference
        real(dp), intent(in) :: limit      !! relative tolerance
        character(len=*), intent(in) :: label !! check name
        real(dp), intent(inout) :: maxerror !! cumulative scaled error
        integer :: k
        if (size(a)/=size(b)) error stop 'QIF result size differs from fixture'
        do k=1,size(a)
            if (.not.ieee_is_finite(a(k))) then
                print *, 'Nonfinite QIF value ',case_id,trim(label),k
                error stop 20
            end if
            error=abs(a(k)-b(k))/(1.0_dp+abs(b(k)))
            maxerror=max(maxerror,error)
            if (error>limit) then
                print *, 'QIF mismatch ',case_id,trim(label),k,a(k),b(k),error
                error stop 21
            end if
            nchecks=nchecks+1
        end do
    end subroutine verify
end program test_qif
