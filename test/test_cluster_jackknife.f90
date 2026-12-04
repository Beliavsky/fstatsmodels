! SPDX-License-Identifier: MIT
program test_cluster_jackknife
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, hypothesis_results, ols, wls
    use statsmodels_sandwich_covariance, only : sandwich_covariance_result, &
        two_way_cluster_covariance_result, cov_cluster, cov_cluster_2groups
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: modes(2)=[character(len=12) :: 'cluster-crv3','cluster-jk']
    type(regression_results) :: fit, base, hc3
    type(sandwich_covariance_result) :: post, bad
    type(two_way_cluster_covariance_result) :: both
    type(hypothesis_results) :: tt, ft
    integer :: unit, nc, ic, n, k, ng, weighted, intercept, i, j, typ, corr, dfcorr, it, df, checks
    integer, allocatable :: groups(:)
    real(dp), allocatable :: x(:,:), y(:), w(:), beta(:), cv(:,:), se(:), tv(:), pv(:), ci(:,:), &
        gotci(:,:), r(:), rmat(:,:)
    real(dp) :: fv, fp, maxerr
    logical :: use_t

    checks=0
    maxerr=0.0_dp
    open(newunit=unit,file='test/fixtures/cluster_jackknife_reference.dat',status='old',action='read')
    read(unit,*) nc
    do ic=1,nc
        read(unit,*) n,k,ng,weighted,intercept
        allocate(x(n,k),y(n),w(n),groups(n),beta(k),cv(k,k),se(k),tv(k),pv(k),ci(k,2),r(k))
        do i=1,n
            read(unit,*) groups(i),y(i),w(i),x(i,:)
        end do
        read(unit,*) beta
        if (weighted==1) then
            base=wls(y,x,w)
        else
            base=ols(y,x)
        end if
        call require(base%status==0,'base fit')
        call compare(base%params,beta,'base params')
        do typ=1,2
            do corr=0,1
                do dfcorr=0,1
                    read(unit,*) it
                    use_t=it==1
                    do i=1,k
                        read(unit,*) cv(i,:)
                    end do
                    read(unit,*) se
                    read(unit,*) tv
                    read(unit,*) pv
                    do i=1,k
                        read(unit,*) ci(i,:)
                    end do
                    read(unit,*) fv,fp
                    if (weighted==1) then
                        fit=wls(y,x,w,cov_type=trim(modes(typ)),groups=groups,use_correction=corr==1, &
                                df_correction=dfcorr==1,use_t=use_t)
                    else
                        fit=ols(y,x,cov_type=trim(modes(typ)),groups=groups,use_correction=corr==1, &
                                df_correction=dfcorr==1,use_t=use_t)
                    end if
                    if (fit%status/=0) print *,ic,trim(fit%message)
                    call require(fit%status==0,'integrated fit')
                    df=merge(ng-1,n-k,dfcorr==1)
                    call require(fit%n_clusters==ng .and. fit%df_resid==n-k,'group count and residual df')
                    call require(merge(fit%df_resid_inference,fit%df_resid,fit%df_resid_inference>0)==df, &
                                 'inference df')
                    call compare(fit%params,beta,'params')
                    call compare(reshape(fit%cov_params,[k*k]),reshape(cv,[k*k]),'covariance')
                    call compare(fit%bse,se,'bse')
                    call compare(fit%tvalues,tv,'t values')
                    call compare(fit%pvalues,pv,'p values')
                    gotci=fit%conf_int()
                    call compare(reshape(gotci,[2*k]),reshape(ci,[2*k]),'confidence intervals')
                    r=0.0_dp
                    r(k)=1.0_dp
                    tt=fit%t_test(r)
                    call require(tt%status==0 .and. tt%df_denom==df,'t_test df')
                    call compare([tt%statistic,tt%pvalue],[tv(k),pv(k)],'t_test')
                    if (fv>=0.0_dp) then
                        allocate(rmat(k-intercept,k))
                        rmat=0.0_dp
                        do j=1,k-intercept
                            rmat(j,j+intercept)=1.0_dp
                        end do
                        ft=fit%f_test(rmat)
                        call require(ft%status==0 .and. ft%df_denom==df,'f_test df')
                        call compare([ft%statistic,ft%pvalue],[fv,fp],'f_test')
                        call compare([fit%fvalue,fit%f_pvalue],[fv,fp],'model F')
                        deallocate(rmat)
                    end if
                    post=cov_cluster(base,groups,corr==1,trim(modes(typ)))
                    call require(post%status==0 .and. post%n_clusters==ng,'post-fit covariance')
                    call compare(reshape(post%cov,[k*k]),reshape(cv,[k*k]),'post-fit covariance')
                    if (ng==n .and. typ==1 .and. corr==0 .and. dfcorr==0) then
                        if (weighted==1) then
                            hc3=wls(y,x,w,cov_type='HC3')
                        else
                            hc3=ols(y,x,cov_type='HC3')
                        end if
                        call compare(reshape(hc3%cov_params,[k*k]),reshape(cv,[k*k]),'singleton HC3')
                    end if
                end do
            end do
        end do
        deallocate(x,y,w,groups,beta,cv,se,tv,pv,ci,r)
    end do
    close(unit)

    ! Invalid inputs and structurally singular deleted-cluster designs.
    allocate(x(8,2),y(8),groups(8),w(8))
    x(:,1)=1.0_dp
    x(:,2)=[1.0_dp,1.0_dp,1.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]
    groups=[1,1,1,1,2,2,2,2]
    y=[(sin(real(i,dp)),i=1,8)]
    w=1.0_dp
    fit=ols(y,x,cov_type='cluster-crv3',groups=groups)
    call require(fit%status/=0,'rank loss on deleting cluster')
    fit=ols(y,x,cov_type='cluster-jk')
    call require(fit%status/=0,'missing groups')
    fit=ols(y,x,cov_type='cluster-jk',groups=groups(:7))
    call require(fit%status/=0,'wrong group size')
    fit=ols(y,x,cov_type='cluster-crv3',groups=spread(1,1,8))
    call require(fit%status/=0,'single group')
    base=ols(y,x)
    bad=cov_cluster(base,groups,crv_type='cluster-jk')
    call require(bad%status/=0,'post-fit rank loss')
    bad=cov_cluster(base,groups,crv_type='invalid')
    call require(bad%status/=0,'unknown type')
    both=cov_cluster_2groups(base,groups,groups,crv_type='cluster-crv3')
    call require(both%status/=0,'unsupported two-way CRV3')
    x(:,2)=x(:,1)
    fit=wls(y,x,w,cov_type='cluster-crv3',groups=groups)
    call require(fit%status/=0,'rank deficient full design')
    ! Intercept added by the fit, sparse groups and singleton HC3 identity on a large sample.
    deallocate(x,y,w,groups)
    n=100000
    allocate(x(n,1),y(n),groups(n))
    do i=1,n
        x(i,1)=cos(0.13_dp*real(i,dp))
        y(i)=1.0_dp+0.7_dp*x(i,1)+sin(0.89_dp*real(i,dp))
        groups(i)=i-50000
    end do
    fit=ols(y,x,add_intercept=.true.,cov_type='cluster-crv3',groups=groups,use_correction=.false.)
    call require(fit%status==0 .and. fit%n_clusters==n,'100000 singleton clusters')
    hc3=ols(y,x,add_intercept=.true.,cov_type='HC3')
    call compare(reshape(fit%cov_params,[4]),reshape(hc3%cov_params,[4]),'large HC3 identity')
    print '(a,i0,a,i0,a,es12.4)', 'Passed ',nc,' datasets; checks=',checks,'; max scaled error=',maxerr
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'FAIL ',ic,trim(label)
            error stop 1
        end if
        checks=checks+1
    end subroutine require

    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err, scale
        call require(all(ieee_is_finite(actual)),label//' finite')
        scale=max(1.0e-290_dp,maxval(abs(expected)),maxval(abs(actual)))
        err=maxval(abs(actual/scale-expected/scale))
        if (err>2.0e-7_dp) then
            print *, 'case, type, correction, dfcorr: ',ic,typ,corr,dfcorr
            print *, 'actual ',actual
            print *, 'expected ',expected
            print *, 'scaled error ',err
        end if
        call require(err<=2.0e-7_dp,label)
        maxerr=max(maxerr,err)
        checks=checks+size(expected)
    end subroutine compare
end program test_cluster_jackknife
