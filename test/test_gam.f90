! SPDX-License-Identifier: MIT
! Numerical checks against independent statsmodels GLMGam + BSplines references.
program test_gam
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels_gam, only : bsplines, glm_gam_fit, gam_bspline_smoother, gam_results
    implicit none
    integer, parameter :: dp=real64
    type(gam_bspline_smoother) :: spline, bad_spline
    type(gam_results) :: fit, bad_fit
    integer :: ncases,ic,unit,n,m,nlin,p,inc,hasoff,i,j,ier,failures,nnew
    integer, allocatable :: dfs(:),degrees(:)
    real(dp), allocatable :: xs(:,:), xx(:,:), bx(:,:), offsets(:),y(:),alpha(:),pred(:), &
        xxlinear(:,:), xxoffset(:), xxpred(:), &
        exp_params(:), exp_bse(:),exp_fit(:),exp_basis(:,:),exp_penalty(:,:), linear(:,:)
    real(dp) :: llf,dev,scale,edf,dparam,dbse,dpred,dbasis,dpen
    character(len=60) :: name
    character(len=12) :: family,spacing
    failures=0
    open(newunit=unit,file='test/data/gam_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do ic=1,ncases
        read(unit,*) name
        read(unit,*) n,m,nlin,p,inc,hasoff,family,spacing
        allocate(dfs(m),degrees(m),alpha(m),xs(n,m),linear(n,nlin),offsets(n),y(n), &
            exp_params(p),exp_bse(p),exp_fit(n),exp_basis(n,p-nlin),exp_penalty(p-nlin,p-nlin))
        read(unit,*) dfs
        read(unit,*) degrees
        read(unit,*) alpha
        do i=1,n
            read(unit,*) y(i),offsets(i),(linear(i,j),j=1,nlin),(xs(i,j),j=1,m)
        end do
        read(unit,*) exp_params
        read(unit,*) exp_bse
        read(unit,*) exp_fit
        read(unit,*) llf,dev,scale,edf
        do i=1,n
            read(unit,*) exp_basis(i,:)
        end do
        do i=1,p-nlin
            read(unit,*) exp_penalty(i,:)
        end do
        read(unit,*) nnew
        allocate(xx(nnew,m),xxlinear(nnew,nlin),xxoffset(nnew),xxpred(nnew))
        do i=1,nnew
            read(unit,*) xxoffset(i),(xxlinear(i,j),j=1,nlin),(xx(i,j),j=1,m),xxpred(i)
        end do
        spline=bsplines(xs,dfs,degrees,inc==1,spacing)
        if (spline%status/=0) then
            print '(A,1X,A)',trim(name),'SPLINE ERROR: '//trim(spline%message)
            failures=failures+1
        else
            dbasis=maxval(abs(spline%basis-exp_basis))
            dpen=maxval(abs(spline%penalty-exp_penalty))
            if (nlin==0) then
                fit=glm_gam_fit(y,spline,family,alpha,max_iter=300,tol=1.0e-12_dp)
            else if (hasoff==1) then
                fit=glm_gam_fit(y,spline,family,alpha,exog=linear,offset=offsets,max_iter=300,tol=1.0e-12_dp)
            else
                fit=glm_gam_fit(y,spline,family,alpha,exog=linear,max_iter=300,tol=1.0e-12_dp)
            end if
            if (fit%status/=0) then
                print '(A,1X,A)',trim(name),'FIT ERROR: '//trim(fit%message)
                failures=failures+1
            else
                dparam=maxval(abs(fit%params-exp_params))
                dbse=maxval(abs(fit%bse-exp_bse))
                dpred=maxval(abs(fit%fittedvalues-exp_fit))
                if (nlin==0) then
                    pred=fit%predict(spline,xs,ierr=ier)
                else if (hasoff==1) then
                    pred=fit%predict(spline,xs,exog=linear,offset=offsets,ierr=ier)
                else
                    pred=fit%predict(spline,xs,exog=linear,ierr=ier)
                end if
                if (ier/=0 .or. maxval(abs(pred-fit%fittedvalues))>1.0e-9_dp) then
                    print *, trim(name), 'predict mismatch',ier
                    failures=failures+1
                end if
                if (nlin==0) then
                    pred=fit%predict(spline,xx,ierr=ier)
                else if (hasoff==1) then
                    pred=fit%predict(spline,xx,exog=xxlinear,offset=xxoffset,ierr=ier)
                else
                    pred=fit%predict(spline,xx,exog=xxlinear,ierr=ier)
                end if
                if (ier/=0 .or. maxval(abs(pred-xxpred))>1.0e-6_dp) then
                    print *, trim(name), 'out-of-sample prediction mismatch',ier,maxval(abs(pred-xxpred))
                    failures=failures+1
                end if
                print '(A,1X,A,6(1X,ES12.3))',trim(name),'maximum errors (basis, penalty, beta, bse, fitted, llf):', &
                    dbasis,dpen,dparam,dbse,dpred,abs(fit%llf-llf)
                if (dbasis>2.0e-10_dp .or. dpen>2.0e-5_dp .or. dparam>1.0e-5_dp .or. &
                    dbse>1.0e-5_dp .or. dpred>1.0e-6_dp .or. abs(fit%llf-llf)>1.0e-5_dp .or. &
                    abs(fit%deviance-dev)>1.0e-5_dp .or. abs(fit%scale-scale)>1.0e-5_dp .or. &
                    abs(fit%edf-edf)>1.0e-5_dp) failures=failures+1
            end if
        end if
        deallocate(dfs,degrees,alpha,xs,linear,offsets,y,exp_params,exp_bse,exp_fit,exp_basis,exp_penalty, &
            xx,xxlinear,xxoffset,xxpred)
    end do
    close(unit)
    ! Negative-domain and malformed-shape tests.
    allocate(xs(10,1),dfs(1),degrees(1),y(10))
    xs(:,1)=[(real(i,dp),i=1,10)]
    dfs=[5]
    degrees=[3]
    spline=bsplines(xs,dfs,degrees)
    if (spline%status/=0) failures=failures+1
    allocate(xx(1,1))
    xx=99.0_dp
    bx=spline%transform(xx,ier)
    if (ier==0 .or. .not.ieee_is_nan(bx(1,1))) failures=failures+1
    y=1.0_dp
    bad_fit=glm_gam_fit(y,spline,'binomial',alpha=[-1.0_dp])
    if (bad_fit%status==0) failures=failures+1
    bad_spline=bsplines(xs,df=[2],degree=[3])
    if (bad_spline%status==0) failures=failures+1
    bad_spline=bsplines(xs,df=[5],degree=[3],spacing='equal')
    if (bad_spline%status==0) failures=failures+1
    xs=3.0_dp
    bad_spline=bsplines(xs,df=[5],degree=[3])
    if (bad_spline%status==0) failures=failures+1
    bad_fit=glm_gam_fit(y,spline,family='invalid')
    if (bad_fit%status==0) failures=failures+1
    bad_fit=glm_gam_fit(y,spline,'gaussian',alpha=[1.0_dp,1.0_dp])
    if (bad_fit%status==0) failures=failures+1
    y(1)=-1.0_dp
    bad_fit=glm_gam_fit(y,spline,'poisson')
    if (bad_fit%status==0) failures=failures+1
    if (failures>0) then
        print *, 'GAM CHECKS FAILED:',failures
        error stop 1
    end if
    print *, 'GAM CHECKS PASSED:',ncases,'statsmodels reference cases plus error checks'
end program test_gam
