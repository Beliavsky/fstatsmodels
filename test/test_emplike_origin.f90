! SPDX-License-Identifier: MIT
program test_emplike_origin
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only: empirical_likelihood_origin_result, empirical_likelihood_ci_result, &
        el_origin_fit, el_origin_test, el_origin_ci
    implicit none
    type(empirical_likelihood_origin_result) :: fit, trial, res
    type(empirical_likelihood_ci_result) :: ci
    integer :: u, ios, mode, n, p, sto, compat, k, i, df, cases, checks, failures, counts(0:2)
    integer, allocatable :: idx(:)
    real(dp) :: alpha, blr, lr, stat, pv, lo, hi, cut, error_max, dummy(1)
    real(dp), allocatable :: y(:), x(:,:), b(:), w(:), bb(:), ww(:), null(:), uw(:), r(:), row(:)
    character(len=512) :: path
    logical :: stochastic, legacy
    cases=0; checks=0; failures=0; counts=0; error_max=0.0_dp
    path='test/fixtures/emplike_origin_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    do
        read(u,*,iostat=ios) mode,n,p,sto,compat,k,alpha
        if (ios<0) exit
        if (ios/=0) error stop 'Malformed reference header'
        allocate(idx(k),null(k),y(n),x(n,p),b(p+1),w(n),bb(p+1),ww(n),uw(n),r(n),row(p+1))
        if (k>0) then
            read(u,*) idx
            read(u,*) null
        else
            read(u,*) dummy
            read(u,*) dummy
        end if
        do i=1,n
            read(u,*) row
            y(i)=row(1); x(i,:)=row(2:)
        end do
        read(u,*) b
        read(u,*) w
        read(u,*) blr
        cases=cases+1; counts(mode)=counts(mode)+1
        stochastic=sto/=0; legacy=compat/=0
        select case(mode)
        case(0)
            fit=el_origin_fit(y,x,stochastic_exog=stochastic)
            call require(fit%status==0,'fit '//fit%message)
            if (fit%status==0) then
                call close_values(fit%params,b,2.0e-6_dp,'fit coefficients')
                call close_values(fit%weights,w,2.0e-7_dp,'fit probabilities')
                call close_values([fit%absolute_lr,fit%statistic],[blr,blr],2.0e-7_dp,'fit LR')
                call close_values([fit%loglike],[-real(n,dp)*log(real(n,dp))-blr/2],2.0e-7_dp,'fit loglike')
                call close_values(fit%fittedvalues,matmul(x,fit%params(2:)),1.0e-13_dp,'fitted values')
                call close_values([fit%pvalue],[erfc(sqrt(blr/2))],2.0e-7_dp,'intercept test p')
                call moments(fit%params,fit%weights,stochastic)
                ! Reordering observations and positive response/predictor rescaling.
                if (mod(cases,5)==1) then
                    trial=el_origin_fit(y(n:1:-1)*2.5_dp,x(n:1:-1,:)*0.125_dp,stochastic_exog=stochastic)
                    call require(trial%status==0,'rescaled fit')
                    if (trial%status==0) then
                        call close_values(trial%params/20.0_dp,fit%params,2.0e-6_dp,'scale invariance')
                        call close_values(trial%weights(n:1:-1),fit%weights,2.0e-7_dp,'row invariance')
                        call close_values([trial%absolute_lr],[fit%absolute_lr],2.0e-7_dp,'LR invariance')
                    end if
                end if
            end if
        case(1)
            read(u,*) bb
            read(u,*) ww
            read(u,*) lr,stat,pv,df
            res=el_origin_test(y,x,null,idx,stochastic_exog=stochastic,statsmodels_compat=legacy)
            call require(res%status==0,'test '//res%message)
            if (res%status==0) then
                call close_values(res%params,bb,2.0e-6_dp,'restricted coefficients')
                call close_values(res%weights,ww,2.0e-7_dp,'restricted weights')
                call close_values(res%baseline_params,b,2.0e-6_dp,'baseline coefficients')
                call close_values([res%absolute_lr,res%baseline_lr,res%statistic,res%pvalue], &
                    [lr,blr,stat,pv],2.0e-7_dp,'test LR and pvalue')
                call require(res%df==df,'test degrees of freedom')
                call close_values(res%params(idx),null,1.0e-14_dp,'exact restrictions')
                call moments(res%params,res%weights,stochastic)
                if (k==p) then
                    trial=el_origin_test(y,x,null,stochastic_exog=stochastic,statsmodels_compat=legacy)
                    call require(trial%status==0,'all slopes implicit')
                    if (trial%status==0) call close_values([trial%statistic],[res%statistic],1.0e-10_dp,'implicit LR')
                end if
            end if
        case(2)
            read(u,*) lo,hi,cut
            read(u,*) ww
            read(u,*) uw
            ci=el_origin_ci(y,x,idx(1),alpha=alpha,stochastic_exog=stochastic)
            call require(ci%status==0,'CI '//ci%message)
            if (ci%status==0) then
                call close_values([ci%estimate,ci%lower,ci%upper],[b(idx(1)),lo,hi],2.0e-6_dp,'CI limits')
                call close_values([ci%critical_value,ci%lower_lr,ci%upper_lr],[cut,cut,cut],1.0e-7_dp,'CI cutoffs')
                call close_values(ci%lower_weights,ww,2.0e-7_dp,'CI lower weights')
                call close_values(ci%upper_weights,uw,2.0e-7_dp,'CI upper weights')
                ! Test explicit resolved brackets on the same dataset.
                if (mod(counts(2),4)==1) then
                    ci=el_origin_ci(y,x,idx(1),beta_low=lo-0.15_dp*(hi-lo), &
                        beta_high=hi+0.15_dp*(hi-lo),alpha=alpha,stochastic_exog=stochastic)
                    call require(ci%status==0,'explicit brackets')
                    if (ci%status==0) call close_values([ci%lower,ci%upper],[lo,hi],2.0e-6_dp,'explicit CI')
                end if
            end if
        case default
            error stop 'Invalid case mode'
        end select
        deallocate(idx,null,y,x,b,w,bb,ww,uw,r,row)
    end do
    close(u)
    call require(all(counts>0),'nonempty fixture categories')
    call edge_tests()
    print '(A,I0,A,3(I0,1X),A,I0,A,ES12.4,A,I0)', 'Origin cases ',cases, &
        ' (fit/test/CI) ',counts,' checks ',checks,' max scaled error ',error_max,' failures ',failures
    if (failures/=0) error stop 'Origin regression reference failure'
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            failures=failures+1
            if (failures<40) print '(A,I0,2A)','FAIL case ',cases,' ',label
        end if
    end subroutine require
    subroutine close_values(actual,expected,tol,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(actual)/=size(expected)) then
            call require(.false.,label//' shape'); return
        end if
        if (.not.all(ieee_is_finite(actual))) then
            call require(.false.,label//' nonfinite'); return
        end if
        e=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        error_max=max(error_max,e); checks=checks+size(actual)-1
        call require(e<=tol,label)
        if (e>tol .and. failures<40) print '(A,ES13.5,A,ES13.5)',' error ',e,' tol ',tol
    end subroutine close_values
    subroutine moments(params,weights,sto)
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: weights(:)
        logical, intent(in) :: sto
        real(dp) :: z(n),m,scale
        integer :: j
        call require(minval(weights)>0.0_dp,'positive weights')
        call close_values([sum(weights)],[1.0_dp],1.0e-12_dp,'normalized weights')
        z=y-matmul(x,params(2:)); scale=max(1.0_dp,maxval(abs(z)))
        call close_values([dot_product(z,weights)/scale],[0.0_dp],2.0e-8_dp,'intercept moment')
        do j=1,p
            m=maxval(abs(x(:,j)))
            call close_values([sum(weights*z*x(:,j))/(m*scale)],[0.0_dp],2.0e-8_dp,'slope moment')
            if (.not.sto) then
                call close_values([dot_product(weights,x(:,j))/m],[sum(x(:,j))/real(n,dp)/m], &
                    2.0e-8_dp,'fixed regressor mean')
                call close_values([dot_product(weights,(x(:,j)/m)**2)], &
                    [sum((x(:,j)/m)**2)/real(n,dp)],2.0e-8_dp,'fixed regressor second moment')
            end if
        end do
    end subroutine moments
    subroutine edge_tests()
        real(dp) :: a(12,2),z(12),nan
        integer :: j
        a(:,1)=[(real(j-6,dp),j=1,12)]; a(:,2)=a(:,1)**2
        z=2.0_dp*a(:,1)-0.5_dp*a(:,2)
        fit=el_origin_fit(z,a)
        call require(fit%status==0,'exact fit')
        if (fit%status==0) then
            call close_values(fit%params,[0.0_dp,2.0_dp,-0.5_dp],1.0e-12_dp,'exact parameters')
            call close_values(fit%weights,spread(1.0_dp/12,1,12),1.0e-12_dp,'exact weights')
        end if
        fit=el_origin_fit(z,spread(a(:,1),2,2))
        call require(fit%status/=0,'rank deficient')
        fit=el_origin_fit(z,a(:,:1)**0)
        call require(fit%status/=0,'intercept supplied')
        fit=el_origin_test(z,a,[2.0_dp],[1])
        call require(fit%status/=0,'intercept restriction rejected')
        fit=el_origin_test(z,a,[2.0_dp,2.0_dp],[2,2])
        call require(fit%status/=0,'duplicate restrictions')
        ci=el_origin_ci(z,a,1)
        call require(ci%status/=0,'invalid CI index')
        nan=ieee_value(1.0_dp,ieee_quiet_nan); z(1)=nan
        fit=el_origin_fit(z,a)
        call require(fit%status/=0,'nonfinite input')
        ! If y is always positive and x always negative while a positive slope
        ! is fixed, the intercept estimating equation cannot be satisfied.
        fit=el_origin_test(abs(a(:,1))+1.0_dp,a(:,:1),[1000.0_dp])
        call require(fit%status/=0,'unresolved/infeasible null')
    end subroutine edge_tests
end program test_emplike_origin
