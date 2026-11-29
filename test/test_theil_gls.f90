! SPDX-License-Identifier: MIT
program test_theil_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results, gls_fit, gls_results
    implicit none
    integer, parameter :: dp=real64
    character(len=512) :: filename
    character(len=16) :: mode, covtype
    character(len=4), parameter :: methods(5)=[character(len=4)::'aic','aicc','bic','cv','gcv']
    type(theil_gls_results) :: fit, other
    type(gls_results) :: base
    real(dp), allocatable :: y(:),x(:,:),r(:,:),q(:),p(:,:),s(:,:),b(:),se(:),t(:),pv(:), &
        cov(:,:),cs(:,:),cp(:,:),fitted(:),resid(:),wr(:),hat(:),smooth(:)
    real(dp) :: opts(4),ref(16),act(16),sel(4),err,maximum_error,lambda,nan
    integer :: unit,nd,ic,n,k,m,cm,pm,rm,nfits,nsel,j,legacy,ct,im,checks,nsels,i
    logical :: use_t
    filename='test/fixtures/theil_gls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) nd
    maximum_error=0.0_dp; checks=0; nsels=0
    do ic=1,nd
        read(unit,*) n,k,m,cm,pm,rm,nfits,nsel
        allocate(y(n),x(n,k),r(m,k),q(m),p(m,m),s(n,n),b(k),se(k),t(k),pv(k), &
            cov(k,k),cs(k,k),cp(k,k),fitted(n),resid(n),wr(n),hat(n),smooth(n))
        read(unit,*) y; read(unit,*) x; read(unit,*) r; read(unit,*) q; read(unit,*) p; read(unit,*) s
        do j=1,nfits
            read(unit,*) opts
            lambda=opts(1); legacy=nint(opts(2)); ct=nint(opts(3)); use_t=nint(opts(4))==1
            mode='smoother'; if (legacy==1) mode='statsmodels'
            covtype='sandwich'; if (ct==2) covtype='data-prior'
            read(unit,*) b; read(unit,*) se; read(unit,*) t; read(unit,*) pv; read(unit,*) cov
            read(unit,*) cs; read(unit,*) cp; read(unit,*) fitted; read(unit,*) resid; read(unit,*) wr
            read(unit,*) hat; read(unit,*) smooth; read(unit,*) ref
            fit=theil_gls_fit(y,x,r,q,p,s,lambda,covtype,use_t,mode)
            if (fit%status/=0) then
                print *, 'fit failure',ic,j,fit%status,trim(fit%message)
                error stop 1
            end if
            call compare('params',fit%params,b)
            call compare('bse',fit%bse,se)
            call compare('t',fit%tvalues,t)
            call compare('pvalues',fit%pvalues,pv)
            call compare('cov',reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]))
            call compare('sampling covariance',reshape(fit%sampling_cov,[k*k]),reshape(cs,[k*k]))
            call compare('prior covariance',reshape(fit%data_prior_cov,[k*k]),reshape(cp,[k*k]))
            call compare('fitted',fit%fittedvalues,fitted)
            call compare('resid',fit%resid,resid)
            call compare('wresid',fit%wresid,wr)
            call compare('hat',fit%hatmatrix_diag,hat)
            call compare('smoother',fit%smoother_diag,smooth)
            act=[fit%initial_scale,fit%scale,fit%ssr,fit%df_model,fit%df_resid,fit%hatmatrix_trace, &
                 fit%smoother_trace,fit%share_data,fit%llf,fit%aic,fit%bic,fit%aicc,fit%cv,fit%gcv, &
                 fit%compatibility_stat,fit%compatibility_pvalue]
            call compare('summary',act,ref)
            if (fit%rank/=k .or. fit%nobs/=n .or. fit%compatibility_df/=m .or. fit%n_restrictions/=m) error stop 'metadata'
            if (fit%restriction_rank/=min(m,k)) error stop 'restriction rank'
            if (lambda==0.0_dp) then
                base=gls_fit(y,x,s)
                if (base%status/=0) error stop 'baseline GLS failed'
                call compare('zero penalty',fit%params,base%params)
                call compare('zero penalty covariance',reshape(fit%cov_params,[k*k]),reshape(base%cov_params,[k*k]))
            end if
            ! Exercise all scalar/diagonal/identity forms separately from dense input.
            if (j==nfits) then
                select case(cm)
                case(0)
                    other=theil_gls_fit(y,x,r,q,pen_weight=lambda,cov_type=covtype,use_t=use_t,df_method=mode)
                case(1)
                    other=theil_gls_fit(y,x,r,q,pen_weight=lambda,cov_type=covtype,use_t=use_t,df_method=mode, &
                        prior_variances=[(p(i,i),i=1,m)],sigma_diag=[(s(i,i),i=1,n)])
                case(2)
                    other=theil_gls_fit(y,x,r,q,pen_weight=lambda,cov_type=covtype,use_t=use_t,df_method=mode, &
                        prior_variance=p(1,1),sigma_scalar=s(1,1))
                case(3)
                    other=theil_gls_fit(y,x,r,q,p,s,lambda,covtype,use_t,mode)
                end select
                if (other%status/=0) error stop 'covariance form'
                call compare('covariance forms',other%params,fit%params)
                call compare('covariance forms standard errors',other%bse,fit%bse)
                if (rm==0) then
                    other=theil_gls_fit(y,x,sigma_prior=p,sigma=s,pen_weight=lambda,cov_type=covtype, &
                        use_t=use_t,df_method=mode)
                    if (other%status/=0) error stop 'default R and q'
                    call compare('default restrictions',other%params,fit%params)
                end if
            end if
            checks=checks+1
        end do
        do j=1,nsel
            read(unit,*) sel
            mode='smoother'; if (nint(sel(1))==1) mode='statsmodels'
            im=nint(sel(2))
            fit=theil_gls_select_pen_weight(y,x,r,q,p,s,method=trim(methods(im)),df_method=mode)
            if (fit%status/=0) then
                print *, 'selection failure',ic,j,trim(fit%message)
                error stop 1
            end if
            ! Score comparison is more meaningful than lambda on flat/endpoint minima.
            err=abs(fit%selection_value-sel(4))/(1.0_dp+abs(sel(4)))
            if (err>2.0e-8_dp .or. .not.ieee_is_finite(err)) then
                print *, 'selection mismatch',ic,j,trim(mode),methods(im),fit%pen_weight,sel(3), &
                    fit%selection_value,sel(4),err
                error stop 1
            end if
            if (fit%selection_evaluations<82 .or. fit%pen_weight<0.0_dp) error stop 'selection metadata'
            if (sel(3)>1.0e-5_dp .and. sel(3)<1.0e5_dp) then
                if (abs(log(fit%pen_weight/sel(3)))>5.0e-3_dp) then
                    print *, 'interior penalty mismatch',ic,j,fit%pen_weight,sel(3)
                    error stop 1
                end if
            end if
            nsels=nsels+1
        end do
        deallocate(y,x,r,q,p,s,b,se,t,pv,cov,cs,cp,fitted,resid,wr,hat,smooth)
    end do
    close(unit)
    ! Special cases: intercept only; zero and redundant restrictions; extreme lambda;
    ! covariance rescaling; invalid input/status handling.
    allocate(y(6),x(6,2),r(2,2),q(2),s(6,6),p(2,2))
    y=[2.0_dp,1.0_dp,4.0_dp,3.0_dp,6.0_dp,8.0_dp]
    x(:,1)=1.0_dp; x(:,2)=[(real(i,dp),i=1,6)]
    r=0.0_dp; r(1,2)=1.0_dp; r(2,2)=2.0_dp; q=[2.0_dp,4.0_dp]
    s=0.0_dp; do i=1,6; s(i,i)=1.0_dp; end do
    p=0.0_dp; p(1,1)=1.0_dp; p(2,2)=1.0_dp
    fit=theil_gls_fit(y,x,r,q,p,s,pen_weight=1.0e200_dp)
    if (fit%status/=0 .or. fit%restriction_rank/=1) error stop 'redundant restrictions'
    call compare('large penalty',fit%params(2:2),[2.0_dp])
    fit=theil_gls_fit(y,x,r,q,p,s,pen_weight=0.8_dp)
    other=theil_gls_fit(y,x,r,q,p,3.0_dp*s,pen_weight=0.8_dp)
    if (fit%status/=0 .or. other%status/=0) error stop 'observation scale'
    call compare('scale invariant beta',fit%params,other%params)
    call compare('scale invariant se',fit%bse,other%bse)
    r=0.0_dp
    fit=theil_gls_fit(y,x,r,q,p,s)
    base=gls_fit(y,x)
    if (fit%status/=0 .or. fit%restriction_rank/=0) error stop 'zero restriction matrix'
    call compare('zero R beta',fit%params,base%params)
    call compare('zero R compatibility',[fit%compatibility_stat],[sum(q*q)])
    other=theil_gls_fit(y,x(:,1:1))
    if (other%status/=0 .or. other%n_restrictions/=0) error stop 'intercept only'
    call compare('intercept only',other%params,[sum(y)/6.0_dp])
    other=theil_gls_select_pen_weight(y,x(:,1:1),method='cv')
    if (other%status/=0 .or. other%pen_weight/=0.0_dp .or. .not.other%selection_at_boundary) error stop 'flat search'
    fit=theil_gls_fit(y,x,pen_weight=-1.0_dp)
    if (fit%status==0) error stop 'negative penalty'
    fit=theil_gls_fit(y,x,df_method='other')
    if (fit%status==0) error stop 'invalid df method'
    fit=theil_gls_fit(y,x,sigma=s,sigma_scalar=1.0_dp)
    if (fit%status==0) error stop 'conflicting observation covariance'
    fit=theil_gls_fit(y,x,r,q,p,prior_variance=1.0_dp)
    if (fit%status==0) error stop 'conflicting prior covariance'
    p(2,2)=0.0_dp
    fit=theil_gls_fit(y,x,r,q,p)
    if (fit%status==0) error stop 'singular prior covariance'
    p(2,2)=1.0_dp; p(2,1)=0.5_dp
    fit=theil_gls_fit(y,x,r,q,p)
    if (fit%status==0) error stop 'asymmetric prior covariance'
    s(2,1)=0.5_dp
    fit=theil_gls_fit(y,x,sigma=s)
    if (fit%status==0) error stop 'asymmetric observation covariance'
    x(:,2)=x(:,1)
    fit=theil_gls_fit(y,x)
    if (fit%status==0) error stop 'rank deficient design'
    nan=ieee_value(0.0_dp,ieee_quiet_nan); y(1)=nan
    fit=theil_gls_fit(y,x)
    if (fit%status==0) error stop 'nonfinite data'
    print '(a,i0,a,i0,a,es12.4)', 'PASS Theil GLS: ',checks,' reference fits; ',nsels, &
        ' penalty selections; maximum scaled fit error ',maximum_error
contains
    subroutine compare(label,a,b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'reference dimension'
        if (.not.all(ieee_is_finite(a))) then
            print *, 'nonfinite',label,ic,j
            error stop 1
        end if
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        maximum_error=max(maximum_error,e)
        if (e>2.0e-8_dp) then
            print *, 'reference mismatch',label,ic,j,e
            print *, a
            print *, b
            error stop 1
        end if
    end subroutine compare
end program test_theil_gls
