! SPDX-License-Identifier: MIT
program test_multivariate_ls
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: multivariate_ls_fit,multivariate_ls_results,hypothesis_results
    implicit none
    type(multivariate_ls_results) :: fit
    type(hypothesis_results) :: test
    real(dp), allocatable :: x(:,:),y(:,:),b(:,:),err(:,:),yh(:,:),cov(:,:),inv(:,:),bcov(:,:), &
        se(:,:),tv(:,:),pv(:,:),ci(:,:,:),got(:,:,:),r(:,:),md(:),hat(:),q(:),bigx(:,:),bigy(:,:)
    real(dp) :: ref(6),worst,smallx(8,2),smally(8,2),nan
    integer :: u,ncase,ic,n,p,k,ut,nr,i,checks
    checks=0;worst=0.0_dp
    open(newunit=u,file='test/fixtures/multivariate_ls_reference.dat',status='old')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,p,k,ut,nr
        allocate(x(n,p),y(n,k),b(p,k),err(n,k),yh(n,k),cov(k,k),inv(p,p),bcov(p*k,p*k), &
            se(p,k),tv(p,k),pv(p,k),ci(p,k,2),r(nr,p*k),md(n),hat(n),q(nr))
        call readmat(x);call readmat(y);call readmat(b);call readmat(err);call readmat(yh)
        call readmat(cov);call readmat(inv);call readmat(bcov);call readmat(se);call readmat(tv)
        call readmat(pv);call readmat(ci(:,:,1));call readmat(ci(:,:,2));call readmat(r)
        read(u,*) md;read(u,*) hat;read(u,*) q;read(u,*) ref
        fit=multivariate_ls_fit(y,x,use_t=ut==1)
        if (fit%status/=0.or..not.fit%resid_distance_valid) then
            print *,ic,fit%message,fit%resid_distance_valid
            error stop 'MLS fit failed'
        end if
        if (fit%df_resid/=n-p.or.fit%rank/=p.or.fit%df_model/=k*(p-1)) error stop 'degrees of freedom'
        checks=checks+3
        call compare(fit%params,b,'params');call compare(fit%resid,err,'residuals')
        call compare(fit%fittedvalues,yh,'fitted');call compare(fit%predict(),yh,'predict')
        call compare(fit%predict(x(:min(3,n),:)),yh(:min(3,n),:),'new exog')
        call compare(fit%cov_resid,cov,'residual covariance')
        call compare(fit%inv_xtx,inv,'inverse design crossproduct');call compare(fit%cov_params,bcov,'coef covariance')
        call compare(fit%bse,se,'se');call compare(fit%tvalues,tv,'tvalues');call compare(fit%pvalues,pv,'pvalues')
        got=fit%conf_int();call compare(got(:,:,1),ci(:,:,1),'lower');call compare(got(:,:,2),ci(:,:,2),'upper')
        call compare(reshape(fit%resid_distance,[n,1]),reshape(md,[n,1]),'distance')
        call compare(reshape(fit%hat_matrix_diag,[n,1]),reshape(hat,[n,1]),'hat diag')
        test=fit%t_test(r(1,:),q(1));call compare_test(test,ref(1:2),'t test')
        test=fit%f_test(r,q);call compare_test(test,ref(3:4),'F test')
        test=fit%wald_test(r,q);call compare_test(test,ref(5:6),'Wald test')
        deallocate(x,y,b,err,yh,cov,inv,bcov,se,tv,pv,ci,r,md,hat,q)
    end do
    close(u)
    do i=1,8
        smallx(i,:)=[1.0_dp,real(i,dp)]
        smally(i,:)=[sin(real(i,dp)),2.0_dp*sin(real(i,dp))]
    end do
    fit=multivariate_ls_fit(smally,smallx)
    if(fit%status/=0.or.fit%resid_distance_valid) error stop 'singular residual covariance'
    if(.not.all(ieee_is_nan(fit%resid_distance))) error stop 'undefined distance'
    checks=checks+2
    fit=multivariate_ls_fit(smally,spread(smallx(:,1),2,2))
    if(fit%status==0) error stop 'rank-deficient design accepted'
    checks=checks+1
    fit=multivariate_ls_fit(smally,smallx(:7,:))
    if(fit%status==0) error stop 'bad shape accepted'
    checks=checks+1
    nan=ieee_value(0.0_dp,ieee_quiet_nan);smallx(1,1)=nan
    fit=multivariate_ls_fit(smally,smallx)
    if(fit%status==0) error stop 'nonfinite design accepted'
    checks=checks+1
    allocate(bigx(100000,2),bigy(100000,2))
    do i=1,100000
        bigx(i,:)=[1.0_dp,real(i,dp)/100000.0_dp]
        bigy(i,:)=[2.0_dp+3.0_dp*bigx(i,2)+sin(real(i,dp)), &
            1.0_dp-2.0_dp*bigx(i,2)+cos(real(i,dp))]
    end do
    fit=multivariate_ls_fit(bigy,bigx)
    if(fit%status/=0.or..not.fit%resid_distance_valid) error stop 'large sample failed'
    if(maxval(abs(fit%params-reshape([2.0_dp,3.0_dp,1.0_dp,-2.0_dp],[2,2])))>0.001_dp) &
        error stop 'large sample coefficients'
    if(abs(sum(fit%hat_matrix_diag)-2.0_dp)>1.0e-9_dp) error stop 'large sample hat'
    checks=checks+3
    print *, 'Multivariate LS cases:',ncase,' checks:',checks,' max scaled error:',worst
contains
    subroutine readmat(a)
        real(dp),intent(out)::a(:,:)
        integer :: j
        do j=1,size(a,1)
            read(u,*) a(j,:)
        end do
    end subroutine
    subroutine compare(a,b,label)
        real(dp),intent(in)::a(:,:),b(:,:)
        character(len=*),intent(in)::label
        real(dp)::e,scale
        ! Scale by reference magnitude for extremely small and large matrices.
        scale=max(tiny(1.0_dp),maxval(abs(b)))
        if(label=='pvalues') scale=1.0_dp
        e=maxval(abs(a/scale-b/scale))
        if(.not.(e<2.0e-8_dp)) then
            print *,ic,label,e
            error stop 'MLS reference mismatch'
        end if
        worst=max(worst,e);checks=checks+size(a)
    end subroutine
    subroutine compare_test(t,v,label)
        type(hypothesis_results),intent(in)::t
        real(dp),intent(in)::v(2)
        character(len=*),intent(in)::label
        if(t%status/=0) then
            print *,ic,label,t%message
            error stop 'hypothesis failed'
        end if
        call compare(reshape([t%statistic,t%pvalue],[2,1]),reshape(v,[2,1]),label)
    end subroutine
end program
