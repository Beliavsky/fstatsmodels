! SPDX-License-Identifier: MIT
program test_gee_scad
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_gee, only : gee_fit_regularized, gee_scad_fit, gee_regularized_results, &
        gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64
    character(len=1024) :: filename
    character(len=16) :: family, cov_struct
    character(len=40) :: worst_label
    type(gee_regularized_results) :: fit, fit2
    type(gee_results) :: ordinary
    real(dp), allocatable :: x(:,:),y(:),off(:),flat(:),refb(:),refse(:),refcov(:,:)
    integer, allocatable :: groups(:)
    real(dp) :: pen, ref_rho, ref_scale, worst, d
    integer :: file,stat,icase,ncase,n,p,f,c,i,j,idx,nh,checks,worst_case
    filename='test/fixtures/gee_scad_statsmodels_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,filename)
    if (len_trim(filename)==0) error stop 'Pass the reference data file'
    open(newunit=file,file=trim(filename),action='read',status='old',iostat=stat)
    if (stat/=0) error stop 'Cannot open SCAD GEE reference file'
    read(file,*) ncase
    worst=0.0_dp
    worst_case=0
    worst_label='none'
    checks=0
    do icase=1,ncase
        read(file,*) n,p,f,c,pen,nh
        if (n<1 .or. p<1 .or. f<1 .or. f>3 .or. c<1 .or. c>2) error stop 'Bad reference header'
        allocate(x(n,p),y(n),off(n),flat(n*p),groups(n),refb(p),refse(p),refcov(p,p))
        read(file,*) y
        read(file,*) flat
        do i=1,n
            do j=1,p
                x(i,j)=flat((i-1)*p+j)
            end do
        end do
        read(file,*) groups
        read(file,*) off
        read(file,*) refb
        read(file,*) refse
        read(file,*) flat(1:p*p)
        do i=1,p
            do j=1,p
                refcov(i,j)=flat((i-1)*p+j)
            end do
        end do
        read(file,*) ref_rho,ref_scale
        select case (f)
        case (1)
            family='gaussian'
        case (2)
            family='binomial'
        case (3)
            family='poisson'
        end select
        if (c==1) then
            cov_struct='independence'
        else
            cov_struct='exchangeable'
        end if
        fit=gee_fit_regularized(y,x,groups,pen,family=trim(family),cov_struct=trim(cov_struct), &
            offset=off,max_iter=220,ctol=1.0e-6_dp,ztol=1.0e-3_dp)
        if (fit%status/=0) then
            print *, 'Failed case',icase,family,cov_struct,fit%message,fit%iterations,fit%dep_params
            error stop 'SCAD GEE fit failed'
        end if
        if (size(fit%history,2)/=nh) then
            print *, 'case',icase,'Fortran steps',size(fit%history,2),'Python steps',nh
            error stop 'SCAD GEE update count mismatch'
        end if
        do i=1,p
            call compare(fit%params(i),refb(i),'params')
            call compare(fit%bse(i),refse(i),'bse')
            do j=1,p
                call compare(fit%cov_robust(i,j),refcov(i,j),'cov')
            end do
        end do
        call compare(fit%dep_params,ref_rho,'working correlation')
        call compare(fit%scale,ref_scale,'dispersion')
        if (fit%n_selected/=count(fit%params/=0.0_dp)) error stop 'Active selection count mismatch'
        if (maxval(abs(fit%predict(x,offset=off)-fit%fittedvalues))>1.0e-9_dp) &
            error stop 'Regularized GEE predictions mismatch'
        deallocate(x,y,off,flat,groups,refb,refse,refcov)
    end do
    close(file)
    if (worst>5.0e-5_dp) then
        print *, 'Worst scaled error:',worst
        error stop 'GEE SCAD reference mismatch'
    end if
    print '(a,i0,a,i0,a,es13.5)', 'SCAD GEE reference PASS: ',ncase, &
          ' cases, ',checks,' numerical checks, worst scaled error ',worst
    print *, 'Worst case=',worst_case,' field=',trim(worst_label)
    block
        real(dp) :: yy(9),xx(9,2)
        integer :: gg(9)
        integer :: t
        do t=1,9
            xx(t,:)=[1.0_dp,real(t-5,dp)/5.0_dp]
            yy(t)=0.5_dp+xx(t,2)+0.03_dp*sin(real(t,dp))
            gg(t)=1+(t-1)/3
        end do
        fit=gee_scad_fit(yy,xx,gg,-1.0_dp)
        if (fit%status==0) error stop 'Negative SCAD weight accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,scad_param=1.0_dp)
        if (fit%status==0) error stop 'Invalid SCAD shape accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,eps=0.0_dp)
        if (fit%status==0) error stop 'Invalid SCAD epsilon accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,ddof_scale=9)
        if (fit%status==0) error stop 'Invalid SCAD dispersion dof accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,update_assoc=0)
        if (fit%status==0) error stop 'Invalid SCAD association frequency accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,cov_struct='unsupported')
        if (fit%status==0) error stop 'Invalid SCAD working correlation accepted'
        fit=gee_scad_fit(yy,xx,gg(1:8),0.1_dp)
        if (fit%status==0) error stop 'Invalid SCAD group array accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,offset=[1.0_dp])
        if (fit%status==0) error stop 'Invalid SCAD offset accepted'
        fit=gee_scad_fit(yy,xx,gg,0.1_dp,max_iter=1)
        if (fit%status/=2 .or. fit%converged) error stop 'SCAD iteration-limit diagnostic failed'
        ordinary=gee_fit(yy,xx,gg,family='gaussian')
        fit=gee_scad_fit(yy,xx,gg,0.0_dp,max_iter=140)
        if (fit%status/=0 .or. ordinary%status/=0) error stop 'Zero-penalty GEE failure'
        if (maxval(abs(fit%params-ordinary%params))>1.0e-7_dp) &
            error stop 'Zero-penalty SCAD does not recover GEE'
        fit=gee_scad_fit(yy,xx,gg,50.0_dp,max_iter=140)
        if (fit%status/=0 .or. fit%n_selected/=0) error stop 'SCAD all-zero shrinkage failed'
        fit=gee_scad_fit(yy,xx,gg,0.03_dp,max_iter=140)
        fit2=gee_scad_fit(yy,xx,gg,0.03_dp,max_iter=140,scale=2.0_dp)
        if (fit%status/=0 .or. fit2%status/=0) error stop 'SCAD fixed-scale fit failed'
        if (maxval(abs(fit%params-fit2%params))>1.0e-10_dp) &
            error stop 'SCAD fixed scale changed regression coefficients'
        if (abs(fit2%scale-2.0_dp)>1.0e-12_dp) error stop 'SCAD fixed scale ignored'

    end block
contains
    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual !! Fortran value
        real(dp), intent(in) :: expected !! statsmodels reference
        character(len=*), intent(in) :: label !! field checked
        if (.not. ieee_is_finite(actual)) error stop 'Nonfinite output'
        d=abs(actual-expected)/(1.0_dp+abs(expected))
        if (d>worst) then
            worst=d
            worst_label=label
            worst_case=icase
        end if
        checks=checks+1
        if (d>5.0e-5_dp) then
            print *, 'reference failure:',label,icase,actual,expected,d
            error stop 'SCAD GEE mismatch'
        end if
    end subroutine compare
end program test_gee_scad
