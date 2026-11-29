! SPDX-License-Identifier: MIT
program test_kernel_ridge
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : kernel_ridge_fit, kernel_ridge_select, kernel_ridge_results, kernel_ridge_selection
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,ngrids,ic,n,p,m,inter,degree,i,j,st,ns,nr,checks
    real(dp) :: scale,ridge,coef0,summ(5),maxerr,bestscore
    real(dp), allocatable :: y(:),x(:,:),z(:,:),a(:),f(:),r(:),h(:),loo(:),pred(:),refpred(:)
    real(dp), allocatable :: scales(:),penalties(:),scores(:,:)
    type(kernel_ridge_results) :: fit,bad
    type(kernel_ridge_selection) :: sel
    character(len=16) :: kernel,criterion
    character(len=512) :: file

    checks=0
    maxerr=0.0_dp
    file='test/fixtures/kernel_ridge_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) ncases,ngrids
    do ic=1,ncases
        read(u,*) n,p,m,kernel,inter,degree
        read(u,*) scale,ridge,coef0
        call read_data()
        allocate(a(n),f(n),r(n),h(n),loo(n),refpred(m))
        read(u,*) a
        read(u,*) f
        read(u,*) r
        read(u,*) h
        read(u,*) loo
        read(u,*) refpred
        read(u,*) summ
        if (kernel=='custom') then
            fit=kernel_ridge_fit(y,x,scale,ridge,kernel,degree,coef0,inter==1,custom_kernel=rq)
            call fit%predict(z,pred,st,custom_kernel=rq)
        else
            fit=kernel_ridge_fit(y,x,scale,ridge,kernel,degree,coef0,inter==1)
            call fit%predict(z,pred,st)
        end if
        if (fit%status/=0) then
            print *,ic,trim(kernel),trim(fit%message)
            error stop 'fit failed'
        end if
        if (st/=0) error stop 'predict failed'
        call compare('dual coefficients',fit%alpha,a)
        call compare('fitted',fit%fittedvalues,f)
        call compare('resid',fit%resid,r)
        call compare('leverage',fit%leverage,h)
        call compare('LOO residual',fit%loo_resid,loo)
        call compare('LOO prediction',fit%loo_fitted,y-loo)
        call compare('prediction',pred,refpred)
        call compare('summary',[fit%intercept,fit%df_model,fit%train_mse,fit%loo_mse,fit%gcv],summ)
        if (kernel=='custom') then
            call fit%predict(x,pred,st,custom_kernel=rq)
        else
            call fit%predict(x,pred,st)
        end if
        if (st/=0) error stop 'training prediction failed'
        call compare('training predict method',pred,f)
        deallocate(y,x,z,a,f,r,h,loo,refpred)
    end do
    do ic=1,ngrids
        read(u,*) n,p,m,kernel,inter,degree,criterion,ns,nr
        read(u,*) coef0
        call read_data()
        allocate(scales(ns),penalties(nr),scores(ns,nr))
        read(u,*) scales
        read(u,*) penalties
        do i=1,ns
            read(u,*) scores(i,:)
        end do
        if (kernel=='custom') then
            sel=kernel_ridge_select(y,x,scales,penalties,kernel,degree,coef0,inter==1,rq,criterion)
        else
            sel=kernel_ridge_select(y,x,scales,penalties,kernel,degree,coef0,inter==1,criterion=criterion)
        end if
        if (sel%status/=0 .or. sel%fit%status/=0) error stop 'selection failed'
        if (any(sel%candidate_status/=0)) error stop 'valid candidate failed'
        do j=1,nr
            call compare('grid scores',sel%scores(:,j),scores(:,j))
        end do
        i=sel%best_scale_index
        j=sel%best_penalty_index
        if (i<1 .or. i>ns .or. j<1 .or. j>nr) error stop 'invalid winning indices'
        call compare('grid minimum',[sel%scores(i,j)],[minval(scores)])
        call compare('winning parameters',[sel%fit%scale,sel%fit%ridge],[scales(i),penalties(j)])
        bestscore=sel%fit%loo_mse
        if (criterion=='gcv') bestscore=sel%fit%gcv
        call compare('selected fit',[bestscore],[scores(i,j)])
        deallocate(y,x,z,scales,penalties,scores)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'PASS: ',ncases,' fixed fits, ',ngrids,' grid searches, ', &
        checks,' scalar comparisons; maximum scaled error ',maxerr
contains
    subroutine read_data()
        integer :: k
        allocate(y(n),x(n,p),z(m,p))
        do k=1,n
            read(u,*) y(k),x(k,:)
        end do
        do k=1,m
            read(u,*) z(k,:)
        end do
    end subroutine read_data

    subroutine compare(name,actual,expected)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'comparison shape'
        if (.not.all(ieee_is_finite(actual))) then
            print *,ic,trim(name)
            error stop 'nonfinite actual'
        end if
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err)
        checks=checks+size(actual)
        if (err>5.0e-8_dp) then
            print *,ic,trim(kernel),trim(name),err
            error stop 'reference mismatch'
        end if
    end subroutine compare

    function rq(a,b,scale) result(v)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: scale
        real(dp) :: v
        v=(1.0_dp+0.5_dp*sum((a-b)**2)/scale)**(-2)
    end function rq

    function asymmetric(a,b,scale) result(v)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: scale
        real(dp) :: v
        v=10.0_dp+sum(a-b)/scale
    end function asymmetric

    function indefinite(a,b,scale) result(v)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: scale
        real(dp) :: v
        v=1.0_dp+sum((a-b)**2)/scale
    end function indefinite

    function zero_kernel(a,b,scale) result(v)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: scale
        real(dp) :: v
        v=0.0_dp*scale+0.0_dp*sum(a+b)
    end function zero_kernel

    subroutine edge_cases()
        real(dp) :: xx(5,1),yy(5),nan,xx_bad(5,1),expected(5)
        integer :: status,ix(5),i
        type(kernel_ridge_results) :: reversed,normal
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        xx(:,1)=[-2.0_dp,-0.7_dp,0.1_dp,1.0_dp,2.0_dp]
        yy=[1.0_dp,0.5_dp,-1.0_dp,0.1_dp,3.0_dp]
        kernel='edge'
        normal=kernel_ridge_fit(yy,xx,scale=0.7_dp,ridge=0.15_dp,fit_intercept=.true.)
        if (normal%status/=0) error stop 'normal edge fit'
        ix=[5,3,2,1,4]
        reversed=kernel_ridge_fit(yy(ix),xx(ix,:),scale=0.7_dp,ridge=0.15_dp,fit_intercept=.true.)
        if (reversed%status/=0) error stop 'permuted fit'
        call compare('order invariance',reversed%loo_resid,normal%loo_resid(ix))
        call compare('intercept constraint',[sum(normal%alpha)],[0.0_dp])
        fit=kernel_ridge_fit(yy,xx,kernel='gaussian',scale=0.7_dp,ridge=0.15_dp,fit_intercept=.true.)
        if (fit%status/=0) error stop 'alias failed'
        call compare('RBF alias',fit%alpha,normal%alpha)
        fit=kernel_ridge_fit(yy,xx,custom_kernel=zero_kernel,ridge=2.0_dp,fit_intercept=.true.)
        if (fit%status/=0) error stop 'zero kernel plus intercept'
        expected=sum(yy)/5.0_dp
        call compare('intercept only',fit%fittedvalues,expected)
        expected=(sum(yy)-yy)/4.0_dp
        call compare('intercept only LOO',fit%loo_fitted,expected)
        call compare('intercept only df',[fit%df_model],[1.0_dp])
        call fit%predict(xx,pred,status)
        if (status==0) error stop 'custom prediction requires callback'
        call fit%predict(xx,pred,status,custom_kernel=zero_kernel)
        if (status/=0) error stop 'custom prediction'
        bad=kernel_ridge_fit(yy,xx,custom_kernel=asymmetric)
        if (bad%status==0) error stop 'asymmetry not rejected'
        bad=kernel_ridge_fit(yy,xx,custom_kernel=indefinite,ridge=0.0_dp)
        if (bad%status==0) error stop 'indefinite not rejected'
        bad=kernel_ridge_fit(yy,xx,kernel='custom')
        if (bad%status==0) error stop 'missing custom callback'
        bad=kernel_ridge_fit(yy,xx,kernel='bad')
        if (bad%status==0) error stop 'unknown kernel'
        bad=kernel_ridge_fit(yy,xx,ridge=-1.0_dp)
        if (bad%status==0) error stop 'negative ridge'
        bad=kernel_ridge_fit(yy,xx,scale=0.0_dp)
        if (bad%status==0) error stop 'zero scale'
        bad=kernel_ridge_fit(yy,xx,scale=nan)
        if (bad%status==0) error stop 'nan scale'
        bad=kernel_ridge_fit(yy(:4),xx)
        if (bad%status==0) error stop 'bad shape'
        xx_bad=xx
        xx_bad(1,1)=nan
        bad=kernel_ridge_fit(yy,xx_bad)
        if (bad%status==0) error stop 'nan input'
        call normal%predict(xx_bad,pred,status)
        if (status==0) error stop 'nan prediction input'
        call normal%predict(reshape(xx,[1,5]),pred,status)
        if (status==0) error stop 'wrong prediction shape'
        call normal%predict(xx(:0,:),pred,status)
        if (status/=0 .or. size(pred)/=0) error stop 'empty prediction'
        xx(2,:)=xx(1,:)
        bad=kernel_ridge_fit(yy,xx,ridge=0.0_dp)
        if (bad%status==0) error stop 'singular unregularized fit'
        sel=kernel_ridge_select(yy,xx,[0.7_dp],[0.0_dp,0.15_dp])
        if (sel%status/=0) error stop 'valid grid after failed candidate'
        if (sel%candidate_status(1,1)==0 .or. .not.ieee_is_nan(sel%scores(1,1))) error stop 'invalid candidate score'
        if (sel%best_penalty_index/=2) error stop 'invalid candidate selected'
        sel=kernel_ridge_select(yy,xx,[0.7_dp],[0.0_dp])
        if (sel%status==0) error stop 'all failed candidates'
        sel=kernel_ridge_select(yy,xx)
        if (sel%status/=0) error stop 'default tuning failed'
        if (size(sel%scales)/=7 .or. size(sel%penalties)/=9) error stop 'default tuning grid'
        if (abs(sel%fit%loo_mse-minval(sel%scores,mask=sel%candidate_status==0))>1.0e-12_dp) &
            error stop 'default tuning minimum'
        sel=kernel_ridge_select(yy,xx,criterion='invalid')
        if (sel%status==0) error stop 'bad criterion'
        ! Huge penalty limit: shrink to zero without intercept.
        fit=kernel_ridge_fit(yy,xx,ridge=1.0e100_dp)
        if (fit%status/=0) error stop 'large ridge'
        call compare('large penalty shrinkage',fit%fittedvalues,0.0_dp*yy)
        ! Constant outcomes with an unpenalized intercept remain constant under LOO.
        yy=4.0_dp
        fit=kernel_ridge_fit(yy,xx,fit_intercept=.true.,ridge=0.03_dp)
        if (fit%status/=0) error stop 'constant outcome'
        call compare('constant response',fit%loo_fitted,yy)
        ! Verify the documented defaults on distinct observations.
        do i=1,5
            xx(i,1)=real(i,dp)
        end do
        fit=kernel_ridge_fit(yy,xx)
        if (fit%status/=0) error stop 'default fixed fit'
        call compare('upstream defaults',[fit%scale,fit%ridge],[0.5_dp,1.0e-10_dp])
    end subroutine edge_cases
end program test_kernel_ridge
