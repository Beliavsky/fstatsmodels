! SPDX-License-Identifier: MIT
! Independent split-variable optimization references for multinomial elastic net.
program test_mnlogit_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: mnlogit_fit, mnlogit_fit_regularized, mnlogit_results, mnlogit_loglike_score
    implicit none
    integer, parameter :: dp=real64
    type(mnlogit_results) :: fit,other,plain
    integer :: ncases,n,k,j,d,add,refit,scalar,i,c,u,checks,active
    integer, allocatable :: y(:)
    real(dp), allocatable :: x(:,:),a(:),start(:,:),b(:),final(:),cov(:,:),pred(:,:), &
        score(:,:),got(:,:),design(:,:),g(:),err(:)
    real(dp) :: rho,ll,obj,lf,actual_ll,maxerr,nan
    logical :: valid
    character(len=512) :: path
    path='test/fixtures/mnlogit_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0
    maxerr=0.0_dp
    do c=1,ncases
        read(u,*) n,k,j,add,refit,scalar
        d=k*(j-1)
        allocate(y(n),x(n,k),a(d),start(k,j-1),b(d),final(d),cov(d,d),pred(n,j),g(d),err(d))
        read(u,*) rho,ll,obj,lf
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) final
        read(u,*) cov
        read(u,*) pred
        design=x
        if (add==1) design=x(:,2:)
        if (scalar==1) then
            fit=mnlogit_fit_regularized(y,design,alpha=a(1),l1_wt=rho,add_intercept=add==1, &
                start_params=start,refit=refit==1)
        else
            fit=mnlogit_fit_regularized(y,design,alpha_vector=a,l1_wt=rho,add_intercept=add==1, &
                start_params=start,refit=refit==1)
        end if
        call check(fit%status==0,trim(fit%message))
        call check(fit%converged,'converged')
        call check(fit%n_categories==j.and.fit%nregressors==k.and.fit%nobs==n,'dimensions')
        call check(fit%inserted_intercept.eqv.(add==1),'inserted intercept')
        call check(fit%regularization%kkt_inf_norm<=1.0e-9_dp,'solver KKT')
        call check(fit%regularization%refitted.eqv.(refit==1),'refit status')
        call compare(fit%regularization%penalized_params,b,5.0e-7_dp,'penalized params')
        call compare(reshape(fit%params,[d]),final,5.0e-7_dp,'final params')
        call compare([fit%regularization%penalized_llf,fit%regularization%objective,fit%llf], &
            [ll,obj,lf],1.0e-8_dp,'likelihood and objective')
        call compare(reshape(fit%fittedvalues,[n*j]),reshape(pred,[n*j]),5.0e-7_dp,'probabilities')
        call compare(sum(fit%fittedvalues,dim=2),spread(1.0_dp,1,n),1.0e-14_dp,'normalization')
        ! Independently recompute the full KKT residual from the public score.
        call mnlogit_loglike_score(y,x,reshape(fit%regularization%penalized_params,[k,j-1]),actual_ll,score,valid)
        call check(valid,'public score')
        g=-reshape(score,[d])/real(n,dp)+a*(1.0_dp-rho)*fit%regularization%penalized_params
        where (abs(fit%regularization%penalized_params)>0.0_dp)
            err=abs(g+a*rho*sign(1.0_dp,fit%regularization%penalized_params))
        elsewhere
            err=max(abs(g)-a*rho,0.0_dp)
        end where
        call check(maxval(err)<=1.1e-9_dp,'recomputed KKT')
        active=size(fit%regularization%selected)
        call check(fit%df_resid==n-active,'residual degrees of freedom')
        call compare([fit%aic,fit%bic],[-2.0_dp*lf+2.0_dp*active,-2.0_dp*lf+log(real(n,dp))*active], &
            1.0e-8_dp,'descriptive information criteria')
        if (rho>0.0_dp) then
            do i=1,d
                if (a(i)>0.0_dp) call check((abs(b(i))>0.0_dp).eqv. &
                    (abs(fit%regularization%penalized_params(i))>0.0_dp),'support')
            end do
        end if
        if (refit==1) then
            call check(allocated(fit%cov_params).and.allocated(fit%bse),'refit inference allocated')
            call compare(reshape(fit%cov_params,[d*d]),reshape(cov,[d*d]),5.0e-7_dp,'refit covariance')
            call compare(reshape(fit%bse,[d]),sqrt([(cov(i,i),i=1,d)]),5.0e-7_dp,'refit SE')
            do i=1,d
                if (cov(i,i)>0.0_dp) then
                    call compare([fit%zvalues(mod(i-1,k)+1,(i-1)/k+1)], &
                        [final(i)/sqrt(cov(i,i))],5.0e-7_dp,'refit z')
                    call compare([fit%pvalues(mod(i-1,k)+1,(i-1)/k+1)], &
                        [erfc(abs(final(i)/sqrt(2.0_dp*cov(i,i))))],5.0e-7_dp,'refit p')
                else
                    call check(ieee_is_nan(fit%pvalues(mod(i-1,k)+1,(i-1)/k+1)), 'inactive p undefined')
                end if
            end do
        else
            call check(.not.allocated(fit%cov_params).and..not.allocated(fit%bse),'no naive penalized covariance')
        end if
        got=fit%predict(design(1:1,:),valid)
        call check(valid,'single-row prediction')
        call compare(reshape(got,[j]),pred(1,:),5.0e-7_dp,'single-row probability')
        if (mod(c,4)==1) then
            other=mnlogit_fit_regularized(y(n:1:-1),x(n:1:-1,:),alpha_vector=a,l1_wt=rho)
            call check(other%status==0,'reverse rows')
            call compare(reshape(other%params,[d]),b,5.0e-7_dp,'reverse and zero start')
        end if
        if (all(a==0.0_dp)) then
            plain=mnlogit_fit(y,x)
            call check(plain%status==0,'ordinary fit')
            call compare(reshape(plain%params,[d]),final,5.0e-7_dp,'zero-penalty MLE equivalence')
            call compare(reshape(plain%cov_params,[d*d]),reshape(cov,[d*d]),5.0e-7_dp,'ordinary MLE covariance')
        end if
        if (c==41.or.c==42) then
            other=mnlogit_fit_regularized(y,x,alpha_vector=a,l1_wt=rho,refit=.true.)
            call check(other%status==4,'singular refit rejected')
            call check(other%regularization%converged.and..not.other%regularization%refitted,'penalized fit retained')
            call compare(reshape(other%params,[d]),b,5.0e-7_dp,'retained ridge params')
            got=other%predict(x,valid)
            call check(valid,'retained ridge prediction valid')
            call compare(reshape(got,[n*j]),reshape(pred,[n*j]),5.0e-7_dp,'retained ridge predictions')
        end if
        print '(a,i0,a,i0,a,es12.4)', 'Case ',c,', active ',active,', KKT ',fit%regularization%kkt_inf_norm
        deallocate(y,x,a,start,b,final,cov,pred,g,err)
    end do
    close(u)
    ! Validation, including missing labels and zero-iteration limits.
    y=[0,1,2,0,1,2]
    x=reshape([1.0_dp,-1.0_dp,2.0_dp,0.0_dp,3.0_dp,-2.0_dp],[6,1])
    fit=mnlogit_fit_regularized(y,x,alpha=-1.0_dp)
    call check(fit%status==1,'negative penalty')
    fit=mnlogit_fit_regularized(y,x,alpha=0.1_dp,alpha_vector=[0.1_dp,0.1_dp])
    call check(fit%status==1,'ambiguous penalty')
    fit=mnlogit_fit_regularized(y,x,alpha_vector=[0.1_dp])
    call check(fit%status==1,'penalty shape')
    fit=mnlogit_fit_regularized(y,x,start_params=reshape([0.0_dp],[1,1]))
    call check(fit%status==1,'start shape')
    fit=mnlogit_fit_regularized(y,x,l1_wt=1.01_dp)
    call check(fit%status==1,'invalid l1 weight')
    fit=mnlogit_fit_regularized(y,x,max_iter=0)
    call check(fit%status==1,'invalid iteration count')
    fit=mnlogit_fit_regularized(y,x,tol=0.0_dp)
    call check(fit%status==1,'invalid tolerance')
    fit=mnlogit_fit_regularized([0,2,0,2,0,2],x,alpha=1.0_dp)
    call check(fit%status==1,'missing category')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    x(1,1)=nan
    fit=mnlogit_fit_regularized(y,x,alpha=0.1_dp)
    call check(fit%status==1,'nonfinite design')
    ! Balanced intercept-only binary model: zero is the exact optimum, not a reason
    ! to exclude an unpenalized coefficient (or a ridge coefficient) from inference.
    x=spread(spread(1.0_dp,1,6),2,1)
    y=[0,1,0,1,0,1]
    fit=mnlogit_fit_regularized(y,x,alpha=0.0_dp,refit=.true.)
    call check(fit%status==0.and.fit%regularization%refitted,'balanced unpenalized fit')
    call check(size(fit%regularization%selected)==1,'zero unpenalized intercept retained')
    call compare([fit%params(1,1),fit%bse(1,1)],[0.0_dp,sqrt(4.0_dp/6.0_dp)], &
        1.0e-12_dp,'balanced intercept inference')
    fit=mnlogit_fit_regularized(y,x,alpha=0.2_dp,l1_wt=0.0_dp,refit=.true.)
    call check(fit%status==0.and.fit%regularization%refitted,'balanced ridge fit')
    call check(size(fit%regularization%selected)==1,'zero ridge intercept retained')
    call compare([fit%params(1,1),fit%bse(1,1)],[0.0_dp,sqrt(4.0_dp/6.0_dp)], &
        1.0e-12_dp,'balanced ridge inference')
    print '(a,i0,a,i0,a,es14.6)' , 'PASS ',ncases,' MNLogit elastic-net cases; checks=',checks,', max scaled error=',maxerr
contains
    subroutine check(ok,name)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: name
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',name
            error stop 1
        end if
    end subroutine check
    subroutine compare(a,b,tol,name)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: name
        real(dp) :: e
        integer :: i
        call check(size(a)==size(b),name//' shape')
        do i=1,size(a)
            call check(ieee_is_finite(a(i)),name//' finite')
            e=abs(a(i)-b(i))/(1.0_dp+abs(b(i)))
            maxerr=max(maxerr,e)
            if (e>tol) then
                print *, 'actual, reference, error: ',a(i),b(i),e
            end if
            call check(e<=tol,name)
        end do
    end subroutine compare
end program test_mnlogit_regularized
