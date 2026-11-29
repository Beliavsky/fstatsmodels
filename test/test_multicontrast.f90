! SPDX-License-Identifier: MIT
program test_multicontrast
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : multicontrast_pvalues, simultaneous_contrasts, multicontrast_results, &
        max_t_success, max_t_budget, max_t_invalid, contrast_allpairs
    use scifort_math, only : positive_infinity
    use scifort_normal, only : normal_sf
    implicit none
    integer, parameter :: dp=real64
    type(multicontrast_results) :: fit,fit2,fit3
    integer :: u,ncases,icase,n,alt,kind,rank,checks,exacts,converged
    real(dp) :: df,alpha,global,crit,errp,errc,erre,ptol,ctol,rtol,raw_error
    real(dp), allocatable :: r(:,:),t(:),raw(:),p(:),c(:,:),v(:,:),b(:),q(:)
    character(len=10), parameter :: alternatives(0:2)=[character(len=10)::'two-sided','greater','less']
    character(len=512) :: path
    path='test/fixtures/multicontrast_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0;exacts=0;converged=0;errp=0.0_dp;errc=0.0_dp;erre=0.0_dp;raw_error=0.0_dp
    do icase=1,ncases
        read(u,*) n,df,alt,alpha,kind,rank
        if(df<0.0_dp) df=positive_infinity(0.0_dp)
        allocate(r(n,n),t(n),raw(n),p(n))
        read(u,*) r
        read(u,*) t
        read(u,*) raw
        read(u,*) p
        read(u,*) global,crit
        fit=multicontrast_pvalues(t,r,df=df,alternative=alternatives(alt),alpha=alpha,maxpts=32768,seed=7919)
        if(fit%status==max_t_invalid.or.fit%rank/=rank) then
            print *,icase,trim(fit%message),fit%rank,rank
            error stop 'Invalid result or rank'
        end if
        if(fit%converged) converged=converged+1
        if(fit%exact.neqv.(kind<=1)) error stop 'Exact flag'
        rtol=2.0e-11_dp
        if(maxval(abs(fit%pvalues_raw-raw))>rtol) error stop 'Marginal probabilities'
        raw_error=max(raw_error,maxval(abs(fit%pvalues_raw-raw)))
        if(kind<=1) then
            ptol=2.0e-11_dp;ctol=4.0e-8_dp
            exacts=exacts+1
            erre=max(erre,maxval(abs(fit%pvalues-p)),abs(fit%pvalue_global-global))
        else
            ptol=0.003_dp;ctol=0.03_dp
            errp=max(errp,maxval(abs(fit%pvalues-p)),abs(fit%pvalue_global-global))
            errc=max(errc,abs(fit%critical-crit))
        end if
        if(maxval(abs(fit%pvalues-p))>ptol.or.abs(fit%pvalue_global-global)>ptol.or. &
            abs(fit%critical-crit)>ctol) then
            print *,icase,kind,n,alt,df,fit%critical,crit
            print *,fit%pvalues,p,fit%errors
            error stop 'Reference discrepancy'
        end if
        if(any(fit%pvalues+1.0e-15_dp<fit%pvalues_raw)) error stop 'Marginal bound'
        if(any(fit%pvalues>min(1.0_dp,n*fit%pvalues_raw)+1.0e-15_dp)) error stop 'Union bound'
        if(fit%pvalue_global/=minval(fit%pvalues)) error stop 'Global probability'
        if(any(fit%reject.neqv.(fit%pvalues<=alpha))) error stop 'Rejection flags'
        checks=checks+5*n+4
        deallocate(r,t,raw,p)
    end do
    close(u)
    ! Regression interface with redundant all-pairs restrictions, null vector,
    ! and scale changes. Check estimates, standard errors and both CI endpoints.
    b=[1.0_dp,2.0_dp,4.0_dp];c=contrast_allpairs(3)
    allocate(v(3,3));v=0.0_dp
    v(1,1)=0.4_dp;v(2,2)=0.4_dp;v(3,3)=0.4_dp
    q=[0.1_dp,-0.2_dp,0.3_dp]
    fit=simultaneous_contrasts(b,v,c,null=q,df=10.0_dp,seed=17,maxpts=16384)
    if(fit%status==max_t_invalid.or.fit%rank/=2) error stop 'Regression interface'
    if(maxval(abs(fit%estimate-matmul(c,b)))>1.0e-14_dp) error stop 'Contrast estimates'
    if(maxval(abs(fit%stderr-sqrt(0.8_dp)))>1.0e-14_dp) error stop 'Contrast variance'
    if(maxval(abs(fit%statistic-(fit%estimate-q)/fit%stderr))>1.0e-14_dp) error stop 'Contrast statistic'
    if(maxval(abs(fit%conf_low-fit%estimate+fit%critical*fit%stderr))>1.0e-14_dp) error stop 'Lower CI'
    if(maxval(abs(fit%conf_high-fit%estimate-fit%critical*fit%stderr))>1.0e-14_dp) error stop 'Upper CI'
    fit2=simultaneous_contrasts(b*1.0e120_dp,v*1.0e240_dp,c,null=q*1.0e120_dp,df=10.0_dp,seed=17,maxpts=16384)
    if(maxval(abs(fit2%pvalues-fit%pvalues))>1.0e-13_dp) error stop 'Rescaling'
    fit3=simultaneous_contrasts(b,v,c,null=q,df=10.0_dp,seed=17,maxpts=16384)
    if(any(fit3%pvalues/=fit%pvalues).or.fit3%critical/=fit%critical) error stop 'Seed reproducibility'
    fit2=simultaneous_contrasts(b,v,c,alternative='greater',maxpts=8192)
    if(fit2%status==max_t_invalid.or.any(ieee_is_finite(fit2%conf_high))) error stop 'Greater interval'
    fit2=simultaneous_contrasts(b,v,c,alternative='less',maxpts=8192)
    if(fit2%status==max_t_invalid.or.any(ieee_is_finite(fit2%conf_low))) error stop 'Less interval'
    ! Independent normal tails are exact even far beyond 1-CDF cancellation.
    allocate(r(2,2));r=0.0_dp;r(1,1)=1.0_dp;r(2,2)=1.0_dp
    fit=multicontrast_pvalues([35.0_dp,36.0_dp],r)
    if(fit%status/=max_t_success.or..not.fit%exact) error stop 'Independent exact'
    if(abs(fit%pvalues(1)/(4.0_dp*normal_sf(35.0_dp))-1.0_dp)>1.0e-12_dp) error stop 'Extreme tail'
    r(1,2)=0.5_dp;r(2,1)=0.5_dp
    fit=multicontrast_pvalues([1.0_dp,2.0_dp],r,maxpts=64,abseps=0.0_dp)
    if(fit%status/=max_t_budget.or.fit%converged.or.fit%evaluations/=64) error stop 'Budget diagnostics'
    r(1,2)=1.1_dp;r(2,1)=1.1_dp
    fit=multicontrast_pvalues([1.0_dp,2.0_dp],r)
    if(fit%status/=max_t_invalid) error stop 'Invalid correlation'
    deallocate(r)
    allocate(r(3,3));r=-0.9_dp;r(1,1)=1.0_dp;r(2,2)=1.0_dp;r(3,3)=1.0_dp
    fit=multicontrast_pvalues([1.0_dp,2.0_dp,3.0_dp],r)
    if(fit%status/=max_t_invalid) error stop 'Indefinite correlation'
    r=0.0_dp;r(1,1)=1.0_dp;r(2,2)=1.0_dp;r(3,3)=1.0_dp
    fit=multicontrast_pvalues([1.0_dp,2.0_dp,3.0_dp],r,dist='t')
    if(fit%status/=max_t_invalid) error stop 'Missing df'
    c(1,:)=0.0_dp
    fit=simultaneous_contrasts(b,v,c)
    if(fit%status/=max_t_invalid) error stop 'Zero contrast'
    print '(a,i0,a,i0,a,i0,a,i0)', 'PASS: ',ncases,' references; ',exacts,' exact; ',converged, &
        ' tolerance met; ',checks,' numeric/decision checks'
    print '(a,es14.6)', 'Maximum exact probability error: ',erre
    print '(a,es14.6)', 'Maximum numerical probability error: ',errp
    print '(a,es14.6)', 'Maximum numerical critical value error: ',errc
    print '(a,es14.6)', 'Maximum marginal probability error: ',raw_error
end program test_multicontrast
