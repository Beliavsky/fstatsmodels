program test_phreg_regularized
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : phreg_fit_regularized, phreg_regularized_results, phreg_fit, phreg_results
    implicit none
    type(phreg_regularized_results) :: fit, other
    type(phreg_results) :: mle
    integer :: u, nc, ic, n, p, efron, vector, refit, upstream, m, i, j, count_check, count_up
    integer, allocatable :: event(:), str(:), bg(:)
    real(dp), allocatable :: t(:), entry(:), off(:), x(:,:), a(:), start(:), b(:), out(:), cov(:,:), &
        bt(:), bh(:), pred(:,:)
    real(dp) :: rho, ll, obj, final_ll, max_error, err, atol, hazard
    character(len=512) :: path
    character(len=8) :: ties
    count_check=0
    count_up=0
    max_error=0.0_dp
    path='test/fixtures/phreg_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) n,p,efron,vector,refit,upstream,m
        allocate(t(n),event(n),entry(n),str(n),off(n),x(n,p),a(p),start(p),b(p),out(p),cov(p,p), &
            bt(m),bg(m),bh(m))
        do i=1,n
            read(u,*) t(i),event(i),entry(i),str(i),off(i),x(i,:)
        end do
        read(u,*) a
        read(u,*) rho
        read(u,*) start
        read(u,*) b
        read(u,*) out
        do i=1,p
            read(u,*) cov(i,:)
        end do
        do i=1,m
            read(u,*) bt(i),bg(i),bh(i)
        end do
        read(u,*) ll,obj,final_ll
        ties='breslow'
        if (efron==1) ties='efron'
        if (vector==1) then
            fit=phreg_fit_regularized(t,event,x,alpha_vector=a,l1_wt=rho,ties=ties,entry=entry,strata=str, &
                offset=off,start_params=start,refit=refit==1)
        else
            fit=phreg_fit_regularized(t,event,x,alpha=a(1),l1_wt=rho,ties=ties,entry=entry,strata=str, &
                offset=off,start_params=start,refit=refit==1)
        end if
        if (fit%status/=0) then
            print *, 'Case ',ic,fit%status,trim(fit%message),fit%kkt_inf_norm
            error stop 'Cox elastic-net fit failed'
        end if
        if (.not.fit%converged .or. fit%kkt_inf_norm>1.0e-9_dp) error stop 'KKT convergence'
        if (fit%refitted .neqv. (refit==1)) error stop 'Refit flag'
        count_up=count_up+upstream
        atol=4.0e-7_dp
        if (upstream==0) atol=2.0e-7_dp
        call check('penalized coefficients',fit%penalized_params,b,atol)
        call check('final coefficients',fit%params,out,atol)
        call check('penalized objective',[fit%penalized_llf,fit%objective,fit%llf],[ll,obj,final_ll],atol)
        call check('hazard ratios',fit%hazard_ratios,exp(out),atol)
        call check('baseline time',fit%baseline_times,bt,atol)
        call check('baseline hazard',fit%baseline_cumulative_hazard,bh,atol)
        call check('baseline survival',fit%baseline_survival,exp(-bh),atol)
        if (any(fit%baseline_strata/=bg)) error stop 'Baseline strata'
        if (size(fit%selected)/=count(abs(b)>0.0_dp)) error stop 'Active count'
        if (any(fit%selected/=pack([(j,j=1,p)],abs(b)>0.0_dp))) error stop 'Active indices'
        call check('predict HR',fit%predict_hr(x,off),exp(matmul(x,out)+off),atol)
        pred=fit%predict_survival(x,[minval(bt)-1.0_dp,maxval(bt)+1.0_dp],str,off)
        do i=1,n
            if (.not.any(bg==str(i))) cycle
            hazard=maxval(bh,mask=bg==str(i))
            call check('predict survival',pred(i,:),[1.0_dp,exp(-hazard*exp(dot_product(x(i,:),out)+off(i)))],atol)
        end do
        if (refit==1) then
            call check('refit covariance',reshape(fit%cov_params,[p*p]),reshape(cov,[p*p]),atol)
            call check('refit standard errors',fit%bse,sqrt([(cov(j,j),j=1,p)]),atol)
            do j=1,p
                if (abs(b(j))==0.0_dp) then
                    if (.not.ieee_is_nan(fit%pvalues(j))) error stop 'Excluded variable inference'
                end if
            end do
        else
            if (allocated(fit%cov_params) .or. allocated(fit%bse)) error stop 'Invalid penalized-fit inference'
        end if
        if (all(a==0.0_dp)) then
            mle=phreg_fit(t,event,x,ties=ties,entry=entry,strata=str,offset=off)
            if (mle%status/=0) error stop 'Ordinary Cox reference failed'
            call check('zero penalty agrees with MLE',fit%penalized_params,mle%params,2.0e-7_dp)
        end if
        ! Check a different start on the same convex target.
        other=phreg_fit_regularized(t,event,x,alpha_vector=a,l1_wt=rho,ties=ties,entry=entry,strata=str,offset=off)
        if (other%status/=0) error stop 'Zero start failed'
        call check('start invariance',other%penalized_params,fit%penalized_params,2.0e-7_dp)
        deallocate(t,event,entry,str,off,x,a,start,b,out,cov,bt,bg,bh)
    end do
    close(u)
    ! Analytic two-subject ridge solution solves 1/(2*(1+exp(b))) = alpha*b.
    ic=nc+1
    fit=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]), &
        alpha=0.25_dp,l1_wt=0.0_dp)
    if (fit%status/=0) error stop 'Two-subject ridge'
    err=fit%params(1)
    call check('analytic ridge stationarity',[0.25_dp*err],[0.5_dp/(1.0_dp+exp(err))],1.0e-9_dp)
    fit=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]),alpha=0.3_dp,refit=.true.)
    if (fit%status/=0 .or. .not.fit%refitted) error stop 'Empty selected model'
    call check('empty refit coefficient',fit%params,[0.0_dp],1.0e-12_dp)
    call check('empty refit baseline',fit%baseline_cumulative_hazard,[0.5_dp],1.0e-12_dp)
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[0,0],reshape([1.0_dp,0.0_dp],[2,1]),alpha=0.3_dp)
    if (other%status/=1) error stop 'No events validation'
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]),alpha=-0.3_dp)
    if (other%status/=1) error stop 'Negative alpha validation'
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]),l1_wt=1.1_dp)
    if (other%status/=1) error stop 'L1 validation'
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]),ties='invalid')
    if (other%status/=1) error stop 'Tie validation'
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]), &
        alpha=0.1_dp,alpha_vector=[0.2_dp])
    if (other%status/=1) error stop 'Penalty conflict validation'
    other=phreg_fit_regularized([1.0_dp,2.0_dp],[1,0],reshape([1.0_dp,0.0_dp],[2,1]), &
        alpha=0.25_dp,l1_wt=0.0_dp,max_iter=1)
    if (other%status/=2) error stop 'Nonconvergence status'
    ! Rank-deficient design is estimable with ridge but its unpenalized refit is not.
    fit=phreg_fit_regularized([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,0], &
        reshape([2.0_dp,0.0_dp,1.0_dp,-1.0_dp,2.0_dp,0.0_dp,1.0_dp,-1.0_dp],[4,2]), &
        alpha=0.2_dp,l1_wt=0.0_dp)
    if (fit%status/=0) error stop 'Rank-deficient ridge fit'
    call check('duplicate ridge columns',[fit%params(1)],[fit%params(2)],1.0e-8_dp)
    other=phreg_fit_regularized([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,0], &
        reshape([2.0_dp,0.0_dp,1.0_dp,-1.0_dp,2.0_dp,0.0_dp,1.0_dp,-1.0_dp],[4,2]), &
        alpha=0.2_dp,l1_wt=0.0_dp,refit=.true.)
    if (other%status/=4 .or. .not.other%converged .or. other%refitted) error stop 'Singular refit status'
    if (.not.allocated(other%penalized_params)) error stop 'Preserve fit after failed refit'
    call check('preserved penalized fit',other%penalized_params,fit%penalized_params,1.0e-10_dp)
    print '(a,i0,a,i0,a,i0,a,es12.5)', 'PASS: ',nc,' reference datasets (',count_up, &
        ' direct statsmodels), ',count_check,' scalar comparisons; maximum scaled error ',max_error
contains
    subroutine check(name,actual,reference,tolerance)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: reference(:)
        real(dp), intent(in) :: tolerance
        real(dp) :: e
        if (size(actual)/=size(reference)) error stop 'Comparison shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite actual'
        e=maxval(abs(actual-reference)/(1.0_dp+abs(reference)))
        if (e>tolerance) then
            print *, 'Case ',ic,trim(name),e,tolerance
            print *, actual
            print *, reference
            error stop 'Reference mismatch'
        end if
        count_check=count_check+size(actual)
        max_error=max(max_error,e)
    end subroutine check
end program test_phreg_regularized
