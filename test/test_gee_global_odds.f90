! SPDX-License-Identifier: MIT
program test_gee_global_odds
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : categorical_gee_results, ordinal_gee_global_odds_fit, &
        nominal_gee_global_odds_fit, ordinal_gee_fit, nominal_gee_fit
    implicit none
    integer, parameter :: dp=real64
    type(categorical_gee_results) :: fit, other, indep
    real(dp), allocatable :: x(:,:), beta(:), naive(:,:), robust(:,:), prob(:,:)
    integer, allocatable :: y(:), g(:), ix(:)
    real(dp) :: want(4), maxerr, v, errs(4)
    integer :: u, ncases, c, mode, ord, n,p,k, np, i, corrected, checks, projected, direct_fixed
    character(len=512) :: filename
    filename='test/fixtures/gee_global_odds_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=filename,status='old',action='read')
    read(u,*) ncases
    maxerr=0.0_dp; checks=0; projected=0; direct_fixed=0
    do c=1,ncases
        read(u,*) ord,mode,n,p,k,corrected
        np=merge(k-1+p,(k-1)*p,ord==1)
        allocate(x(n,p),y(n),g(n),beta(np),naive(np,np),robust(np,np),prob(n,k),ix(n))
        do i=1,n
            read(u,*) y(i),g(i),x(i,:)
        end do
        read(u,*) want
        read(u,*) beta
        do i=1,np
            read(u,*) naive(i,:)
        end do
        do i=1,np
            read(u,*) robust(i,:)
        end do
        do i=1,n
            read(u,*) prob(i,:)
        end do
        if (mode==2) then
            fit=runfit(y,x,g,want(1),.false.)
        else
            fit=runfit(y,x,g,compat=mode==1)
        end if
        if (fit%status/=0) then
            print *, 'Case',c,ord,mode,fit%message,fit%iterations,fit%odds_ratio,want(1)
            print *, "score", fit%score_inf_norm, "shrink", fit%max_shrinkage, want(4), "params",fit%params,beta
            error stop 'Global odds fit failed'
        end if
        if (.not. all(ieee_is_finite(fit%params)) .or. .not. all(ieee_is_finite(fit%cov_robust)) .or. &
            .not. all(ieee_is_finite(fit%cov_naive)) .or. .not. all(ieee_is_finite(fit%fitted_prob))) &
            error stop 'Nonfinite fitted model'
        if (fit%corrected_tables/=corrected) error stop 'Table correction mismatch'
        if (fit%association_estimated .neqv. (mode/=2)) error stop 'Association flag'
        if (want(4)>0) projected=projected+1
        errs=abs([fit%odds_ratio,fit%crude_odds_ratio,fit%expected_odds_ratio,fit%max_shrinkage]-want)/(1.0_dp+abs(want))
        v=maxval(errs)
        v=max(v,maxval(abs(fit%params-beta)/(1.0_dp+abs(beta))))
        v=max(v,maxval(abs(fit%cov_naive-naive)/(1.0_dp+abs(naive))))
        v=max(v,maxval(abs(fit%cov_robust-robust)/(1.0_dp+abs(robust))))
        v=max(v,maxval(abs(fit%fitted_prob-prob)))
        if (v>2.0e-7_dp) then
            print *, 'Case',c,'error',v,'odds',fit%odds_ratio,want(1),'shrinkage',fit%max_shrinkage,want(4)
            print *, fit%params,beta
            error stop 'Reference mismatch'
        end if
        maxerr=max(maxerr,v)
        checks=checks+4+np+2*np*np+n*k+2
        if (maxval(abs(fit%predict_prob(x)-prob))>2.0e-7_dp) error stop 'Prediction'
        checks=checks+n*k
        if (mode/=1) then
            ! Symmetric pooled tables should not depend on observation order or group labels.
            ix=[(n-i+1,i=1,n)]
            if (mode==2) then
                other=runfit(y(ix),x(ix,:),-g(ix)+100,odds=want(1),compat=.false.)
            else
                other=runfit(y(ix),x(ix,:),-g(ix)+100,compat=.false.)
            end if
            if (other%status/=0) error stop 'Reordered model failed'
            if (maxval(abs(other%params-fit%params))>1.0e-7_dp .or. &
                abs(other%odds_ratio-fit%odds_ratio)>1.0e-7_dp .or. &
                maxval(abs(other%cov_robust-fit%cov_robust))>1.0e-7_dp) error stop 'Order invariance'
            checks=checks+np+1+np*np
        end if
        if (mode==2 .and. abs(want(1)-1.0_dp)<1.0e-12_dp) then
            if (ord==1) then
                indep=ordinal_gee_fit(y,x,g)
            else
                indep=nominal_gee_fit(y,x,g)
            end if
            if (indep%status/=0) error stop 'Independence fit'
            if (maxval(abs(indep%params-fit%params))>1.0e-8_dp .or. &
                maxval(abs(indep%cov_robust-fit%cov_robust))>1.0e-8_dp) error stop 'Independence equivalence'
            direct_fixed=direct_fixed+1; checks=checks+np+np*np
        end if
        deallocate(x,y,g,beta,naive,robust,prob,ix)
    end do
    close(u)
    ! Singleton groups imply independence and no estimable association.
    n=48; p=1; ord=1
    allocate(y(n),g(n),x(n,p))
    do i=1,n
        y(i)=mod(i,3); g(i)=i; x(i,1)=sin(real(i,dp))
    end do
    fit=runfit(y,x,g)
    if (fit%status/=0.or.fit%association_estimated.or.fit%pair_count/=0_int64) error stop 'Singleton groups'
    if (abs(fit%odds_ratio-1.0_dp)>1.0e-12_dp) error stop 'Singleton association'
    ! Sparse crude tables: clusters are outcome-homogeneous, so discordant cells are zero.
    do i=1,n
        g(i)=(i-1)/4
        y(i)=mod(g(i),3)
    end do
    fit=runfit(y,x,g,odds=1.3_dp)
    if (fit%status/=0.or.fit%corrected_tables<1.or.fit%pair_count/=72_int64) error stop 'Sparse tables'
    other=runfit(y,x,g,odds=-1.0_dp)
    if (other%status/=1) error stop 'Invalid odds ratio accepted'
    ! Fixed negative association may make large cluster covariance indefinite.
    ord=1; g=1; g(n/2+1:)=2
    fit=runfit(y,x,g,odds=0.02_dp)
    if (fit%status/=0.or.fit%max_shrinkage<=0.0_dp) error stop 'Non-PD covariance safeguard'
    checks=checks+7
    ! Intercept-only binary model: twelve groups of four homogeneous outcomes.
    ! Crude 2x2 cells are (36,0,0,36); adding 0.5 gives OR = 5329 exactly.
    ord=0; x=1.0_dp
    do i=1,n
        g(i)=(i-1)/4
        y(i)=mod(g(i),2)
    end do
    fit=runfit(y,x,g)
    if (fit%status/=0.or.fit%corrected_tables/=1.or..not.fit%association_estimated) &
        error stop 'Estimated sparse association'
    if (abs(fit%crude_odds_ratio/5329.0_dp-1.0_dp)>1.0e-10_dp.or. &
        abs(fit%odds_ratio/5329.0_dp-1.0_dp)>1.0e-8_dp.or.abs(fit%params(1))>1.0e-10_dp) &
        error stop 'Analytical sparse association'
    other=runfit(y,x,g,odds=1.0e6_dp)
    if (other%status/=0.or.abs(other%params(1))>1.0e-9_dp) error stop 'Large fixed association'
    other=runfit(y,x,g,odds=1.0e-6_dp)
    if (other%status/=0.or.abs(other%params(1))>1.0e-9_dp) error stop 'Small fixed association'
    other=runfit(y,x,g,odds=1.0_dp+1.0e-10_dp)
    if (other%status/=0.or.abs(other%params(1))>1.0e-9_dp) error stop 'Near-independent fixed association'
    checks=checks+8
    print '(a,i0,a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' cases, ',checks,' checks, ', &
        projected,' projected references, ',direct_fixed,' independence equivalences; max error ',maxerr
contains
    function runfit(yy,xx,gg,odds,compat) result(r)
        integer, intent(in) :: yy(:)
        real(dp), intent(in) :: xx(:,:)
        integer, intent(in) :: gg(:)
        real(dp), intent(in), optional :: odds
        logical, intent(in), optional :: compat
        type(categorical_gee_results) :: r
        if (ord==1) then
            r=ordinal_gee_global_odds_fit(yy,xx,gg,max_iter=600,tol=1.0e-10_dp, &
                odds_ratio=odds,statsmodels_compat=compat)
        else
            r=nominal_gee_global_odds_fit(yy,xx,gg,max_iter=600,tol=1.0e-10_dp, &
                odds_ratio=odds,statsmodels_compat=compat)
        end if
    end function runfit
end program test_gee_global_odds
