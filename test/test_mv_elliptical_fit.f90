! SPDX-License-Identifier: MIT
program test_mv_elliptical_fit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : mv_elliptical_fit_results, mvnormal_fit, mvt_fit, mv_elliptical_fit, &
        mv_fit_success, mv_fit_budget, mv_fit_invalid, mv_fit_singular
    implicit none
    integer, parameter :: dp = real64
    type(mv_elliptical_fit_results) :: fit, other
    real(dp), allocatable :: x(:,:), w(:), mu(:), shape(:,:), post(:), lpdf(:)
    real(dp) :: startdf,r,bounds(2),df,ll,obj,maxerr, maxdferr, maxllerr, err, scale
    real(dp) :: sample(8,2), replicated(12,2), weights(8), units(2), xx(8,2), constant(8,2)
    real(dp) :: shape2(2,2), ll2
    integer :: n,p,normal,estimate,ncases,j,i,k,l,iu,checks, totaliter, nbound, nfree, nweighted
    character(len=1024) :: filename
    filename = 'test/fixtures/mv_elliptical_fit_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,filename)
    open(newunit=iu,file=trim(filename),status='old',action='read')
    read(iu,*) ncases
    checks=0
    maxerr=0.0_dp
    maxdferr=0.0_dp
    maxllerr=0.0_dp
    totaliter=0
    nbound=0
    nfree=0
    nweighted=0
    do k=1,ncases
        read(iu,*) n,p,normal,estimate
        read(iu,*) startdf,r,bounds
        allocate(x(n,p),w(n),mu(p),shape(p,p),post(n))
        do i=1,n
            read(iu,*) w(i),x(i,:)
        end do
        read(iu,*) df,ll,obj
        read(iu,*) mu
        do i=1,p
            read(iu,*) shape(i,:)
        end do
        read(iu,*) post
        if (normal==1) then
            fit=mvnormal_fit(x,weights=w,regularization=r)
        else
            fit=mvt_fit(x,df=startdf,estimate_df=estimate==1,weights=w,regularization=r, &
                df_bounds=bounds,tol=2.0e-9_dp,maxiter=4000)
        end if
        if (fit%status/=mv_fit_success) then
            print *, 'case, status, iter, df',k,fit%status,fit%iterations,fit%df
            error stop 'reference fit did not converge'
        end if
        if (.not. fit%converged .or. .not. fit%model%valid()) error stop 'invalid successful fit'
        totaliter=totaliter+fit%iterations
        if (fit%npositive/=count(w>0.0_dp)) error stop 'wrong positive observation count'
        if (fit%estimated_df .neqv. (estimate==1)) error stop 'wrong df flag'
        if (fit%nparams /= p+p*(p+1)/2+estimate) error stop 'wrong parameter count'
        if (fit%df_at_bound) nbound=nbound+1
        if (estimate==1) nfree=nfree+1
        if (any(w/=1.0_dp)) nweighted=nweighted+1
        call check(fit%weight_sum,sum(w),1.0e-14_dp,'weight sum')
        do i=1,p
            call check(fit%location(i),mu(i),2.0e-6_dp,'location')
            do j=1,p
                call check(fit%shape(i,j),shape(i,j),2.0e-6_dp,'shape')
            end do
        end do
        do i=1,n
            call check(fit%posterior_weights(i),post(i),3.0e-6_dp,'posterior precision')
        end do
        if (normal==1) then
            if (ieee_is_finite(fit%df) .or. fit%iterations/=0) error stop 'normal df/iteration'
        else
            err=abs(fit%df-df)/max(1.0_dp,abs(df))
            maxdferr=max(maxdferr,err)
            call check(fit%df,df,2.0e-6_dp,'df')
        end if
        maxllerr=max(maxllerr,abs(fit%loglike-ll)/max(1.0_dp,abs(ll)))
        call check(fit%loglike,ll,3.0e-10_dp,'log likelihood')
        lpdf=fit%model%logpdf(x)
        call check(fit%loglike,dot_product(w,lpdf),3.0e-12_dp,'model log likelihood')
        j=size(fit%objective_history)
        if (j/=fit%iterations+1) error stop 'history length'
        call check(fit%objective_history(j),obj,2.0e-10_dp,'penalized objective')
        if (any(fit%objective_history(2:j)<fit%objective_history(1:j-1)-1.0e-12_dp)) &
            error stop 'nonmonotone objective'
        if (r==0.0_dp) then
            call check(fit%aic,2.0_dp*fit%nparams-2.0_dp*ll,3.0e-10_dp,'AIC')
            call check(fit%bic,log(sum(w))*fit%nparams-2.0_dp*ll,3.0e-10_dp,'BIC')
            if (any(fit%loglike_history(2:j)<fit%loglike_history(1:j-1)-1.0e-9_dp)) &
                error stop 'nonmonotone unpenalized likelihood'
        else
            if (.not. ieee_is_nan(fit%aic) .or. .not. ieee_is_nan(fit%bic)) error stop 'penalized IC'
        end if
        deallocate(x,w,mu,shape,post)
    end do
    close(iu)

    ! Frequency weights agree with explicit replication; excluded rows may be nonfinite.
    sample(:,1)=[-2.0_dp,1.0_dp,-1.0_dp,0.0_dp,2.0_dp,4.0_dp,9.0_dp,0.0_dp]
    sample(:,2)=[0.0_dp,1.0_dp,3.0_dp,-2.0_dp,5.0_dp,1.0_dp,8.0_dp,0.0_dp]
    weights=[2.0_dp,1.0_dp,3.0_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp,0.0_dp]
    sample(8,:)=ieee_value(0.0_dp,ieee_quiet_nan)
    l=0
    do i=1,7
        do j=1,int(weights(i))
            l=l+1
            replicated(l,:)=sample(i,:)
        end do
    end do
    fit=mvt_fit(sample,df=3.0_dp,weights=weights,regularization=0.1_dp)
    other=mvt_fit(replicated,df=3.0_dp,regularization=0.1_dp)
    if (.not. fit%converged .or. .not. other%converged) error stop 'replication convergence'
    call check(maxval(abs(fit%location-other%location)),0.0_dp,1.0e-12_dp,'replication mean')
    call check(maxval(abs(fit%shape-other%shape)),0.0_dp,1.0e-12_dp,'replication shape')
    call check(fit%loglike,other%loglike,1.0e-13_dp,'replication likelihood')
    call check(fit%posterior_weights(8),0.0_dp,0.0_dp,'zero weight precision')
    other=mvt_fit(sample,df=3.0_dp,weights=weights*1.0e150_dp,regularization=0.1_dp)
    if (.not. other%converged) error stop 'weight rescaling convergence'
    call check(maxval(abs(fit%shape-other%shape)),0.0_dp,1.0e-12_dp,'weight rescaling shape')
    call check(fit%loglike,other%loglike/1.0e150_dp,1.0e-13_dp,'weight rescaling likelihood')

    ! Mixed units: diagonal shrinkage is equivariant to independent unit changes.
    units=[1.0e-140_dp,1.0e140_dp]
    xx=sample*spread_units(units)
    other=mvt_fit(xx,df=3.0_dp,weights=weights,regularization=0.1_dp)
    if (.not. other%converged) error stop 'unit rescaling convergence'
    do i=1,2
        call check(other%location(i)/units(i),fit%location(i),1.0e-12_dp,'unit rescaling mean')
        do j=1,2
            call check((other%shape(i,j)/units(i))/units(j),fit%shape(i,j),1.0e-12_dp,'unit rescaling shape')
        end do
    end do
    call check(other%loglike+sum(weights)*sum(log(units)),fit%loglike,1.0e-12_dp,'unit likelihood')

    ! Singular and small samples, with and without regularization.
    constant(:,1)=[(real(i,dp),i=1,8)]
    constant(:,2)=constant(:,1)*3.0_dp+2.0_dp
    fit=mvnormal_fit(constant)
    if (fit%status/=mv_fit_singular) error stop 'rank deficiency not detected'
    fit=mvnormal_fit(constant,regularization=0.2_dp)
    if (.not. fit%converged) error stop 'regularized rank deficiency'
    fit=mvt_fit(constant(:2,:),df=3.0_dp,regularization=0.2_dp)
    if (.not. fit%converged) error stop 'regularized small sample'
    constant(:,2)=42.0_dp
    fit=mvnormal_fit(constant)
    if (fit%status/=mv_fit_singular) error stop 'constant coordinate not detected'
    fit=mvt_fit(constant,df=3.0_dp,regularization=0.2_dp)
    if (.not. fit%converged) error stop 'regularized constant coordinate'
    call check(fit%shape(2,2),0.2_dp*42.0_dp**2,1.0e-12_dp,'constant shrinkage target')

    fit=mvnormal_fit(replicated)
    other=mvt_fit(replicated,df=1.0e300_dp)
    if (.not. other%converged) error stop 'large df convergence'
    call check(maxval(abs(fit%shape-other%shape)),0.0_dp,1.0e-12_dp,'normal limit')
    call check(fit%loglike,other%loglike,1.0e-12_dp,'normal limit likelihood')
    other=mvt_fit(replicated,df=2.0_dp,maxiter=1)
    if (other%status/=mv_fit_budget .or. other%converged .or. .not. other%model%valid()) error stop 'budget status'
    other=mvnormal_fit(sample)
    if (other%status/=mv_fit_invalid) error stop 'nonfinite positive-weight observation'
    other=mvt_fit(replicated,df=-1.0_dp)
    if (other%status/=mv_fit_invalid) error stop 'invalid df'
    other=mvt_fit(replicated,df_bounds=[4.0_dp,2.0_dp])
    if (other%status/=mv_fit_invalid) error stop 'invalid bounds'
    other=mvnormal_fit(replicated,weights=weights)
    if (other%status/=mv_fit_invalid) error stop 'invalid weight dimension'
    other=mvnormal_fit(sample,weights=-weights)
    if (other%status/=mv_fit_invalid) error stop 'negative weights'
    other=mvnormal_fit(sample,weights=0.0_dp*weights)
    if (other%status/=mv_fit_invalid) error stop 'zero total weight'
    other=mvnormal_fit(replicated,regularization=1.0_dp)
    if (other%status/=mv_fit_invalid) error stop 'invalid regularization'
    other=mv_elliptical_fit(replicated,estimate_df=.true.,df_bounds=[2.0_dp,4.0_dp])
    if (.not. other%converged .or. other%df<2.0_dp .or. other%df>4.0_dp) error stop 'unified df fit'
    print '(a,i0,a,i0,a,i0,a,i0)', 'PASS: ',ncases,' fits; ',nfree,' estimated df; ',nbound,' at bounds; ', &
        nweighted,' non-unit weights'
    print '(a,i0,a,i0)', 'Scalar checks: ',checks,'; accepted iterations: ',totaliter
    print '(a,es15.7)', 'Maximum scaled discrepancy: ',maxerr
    print '(a,es15.7)', 'Maximum scaled df discrepancy: ',maxdferr
    print '(a,es15.7)', 'Maximum scaled likelihood discrepancy: ',maxllerr
contains
    subroutine check(actual,expected,tolerance,label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        real(dp), intent(in) :: tolerance
        character(len=*), intent(in) :: label
        real(dp) :: e
        e=abs(actual-expected)/max(1.0_dp,abs(expected))
        if (.not. ieee_is_finite(e) .or. e>tolerance) then
            print *, 'case ',k,trim(label),actual,expected,e,tolerance
            error stop 'reference discrepancy'
        end if
        checks=checks+1
        maxerr=max(maxerr,e)
    end subroutine check
    pure function spread_units(unit) result(out)
        real(dp), intent(in) :: unit(:)
        real(dp) :: out(8,size(unit))
        out=spread(unit,1,8)
    end function spread_units
end program test_mv_elliptical_fit
