program test_armax_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : armax_gls_fit, armax_gls_results
    implicit none
    integer, parameter :: dp=real64
    type(armax_gls_results) :: fit
    character(len=6000) :: line
    character(len=20), parameter :: methods(5)=[character(len=20) :: &
        'yule_walker','burg','innovations','hannan_rissanen','innovations_mle']
    real(dp), allocatable :: y(:),x(:,:),beta(:),ar(:),ma(:),fitted(:),residuals(:),v(:)
    real(dp) :: variance,delta,max_delta,limit
    integer :: unit,ncase,n,k,p,q,steps,method,inter,case_id,i,it,kk,ncomp
    character(len=500) :: input
    logical :: add_intercept

    input='test/fixtures/armax_gls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,input)
    open(newunit=unit,file=trim(input),status='old',action='read')
    read(unit,*) ncase
    max_delta=0.0_dp;ncomp=0
    do case_id=1,ncase
        read(unit,*) n,k,p,q,steps,method,inter
        add_intercept=(inter==1)
        it=0
        kk=k
        if (add_intercept) kk=k+1
        allocate(y(n),x(n,k),beta(kk),ar(p),ma(q),fitted(n),residuals(n),v(kk*kk))
        call read_vector(y)
        do i=1,n
            if (k>0) call read_vector(x(i,:))
        end do
        fit=armax_gls_fit(y,x,p,q,arma_estimator=trim(methods(method)),n_iter=steps,add_intercept=add_intercept)
        if (fit%status/=0) then
            print *, 'FAIL reference',case_id,'method',trim(methods(method)),'reason',trim(fit%message)
            stop 1
        end if
        if (fit%iterations/=steps) error stop 'Wrong feasible GLS iteration count'
        ! The first reference parameters are the preliminary OLS fit.
        call read_vector(beta)
        call compare(fit%params_history(:,0),beta,'Initial OLS coefficients')
        do it=1,steps
            call read_vector(beta)
            call compare(fit%params_history(:,it),beta,'ARMAX GLS coefficients')
            call read_vector(ar)
            call compare(fit%ar_history(:,it),ar,'AR coefficients')
            call read_vector(ma)
            call compare(fit%ma_history(:,it),ma,'MA coefficients')
            read(unit,'(A)') line
            read(line,*) variance
            call compare([fit%sigma2_history(it)],[variance],'Innovation variance')
        end do
        call read_vector(fitted)
        ! In particular, prediction must work for one row when an intercept
        ! was inserted; ordinary add_constant can misclassify a one-row X.
        call compare(fit%predict(x(1:1,:)),fitted(1:1),'One-row mean prediction')
        call compare(fit%fittedvalues,fitted,'Fitted values')
        call read_vector(residuals)
        call compare(fit%resid,residuals,'Residuals')
        call read_vector(v)
        call compare(reshape(fit%regression%cov_params,[kk*kk]),v,'GLS parameter covariance')
        deallocate(y,x,beta,ar,ma,fitted,residuals,v)
    end do
    close(unit)
    print '(A,I0,A,I0,A,ES12.4)', 'PASS ARMAX GLS reference cases ',ncase, &
        ', numerical comparisons ',ncomp,', maximum scaled discrepancy ',max_delta
    block
        real(dp) :: ybad(2),xbad(2,1)
        real(dp) :: ygood(20),xgood(20,1)
        integer :: h
        do h=1,20
            xgood(h,1)=real(h,dp)/20.0_dp
            ygood(h)=0.8_dp+0.3_dp*xgood(h,1)+0.07_dp*sin(real(h,dp))
        end do
        fit=armax_gls_fit(ygood,xgood,0,0,n_iter=0)
        if (fit%status/=0.or.fit%iterations/=0) error stop 'Zero-step initial OLS must work'
        if (fit%regression%status/=0) error stop 'Zero-step OLS covariance unavailable'
        fit=armax_gls_fit(ygood,xgood,1,0,arma_estimator='innovations',m=0)
        if (fit%status==0) error stop 'Invalid innovations recursion level must fail'
        fit=armax_gls_fit(ygood,xgood,1,0,arma_estimator='unsupported')
        if (fit%status==0) error stop 'Unknown estimator must fail'
        fit=armax_gls_fit(ygood,xgood,1,0,n_iter=-1)
        if (fit%status==0) error stop 'Negative iteration count must fail'
        fit=armax_gls_fit(ygood,xgood,1,0,tol=-1.0_dp)
        if (fit%status==0) error stop 'Negative tolerance must fail' 
        ybad=[1.0_dp,2.0_dp];xbad=1.0_dp
        fit=armax_gls_fit(ybad,xbad,1,0)
        if (fit%status==0) error stop 'Tiny sample must fail'
        fit=armax_gls_fit(ybad,xbad,-1,0)
        if (fit%status==0) error stop 'Negative AR order must fail'
    end block
contains
    subroutine read_vector(a)
        real(dp), intent(out) :: a(:)
        read(unit,'(A)') line
        if (size(a)>0) read(line,*) a
    end subroutine read_vector
    subroutine compare(a,b,what)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: what
        integer :: l
        if (size(a)/=size(b)) then
            print *, 'Invalid reference size for',what
            stop 1
        end if
        limit=5.0e-6_dp
        if (method==5) limit=1.0e-3_dp
        do l=1,size(a)
            delta=abs(a(l)-b(l))/(1.0_dp+abs(b(l)))
            if (delta>limit) then
                print *, 'FAIL case',case_id,'method',method,'iter',it,'check',what, &
                    'item',l,'observed',a(l),'expected',b(l),'discrepancy',delta
                stop 1
            end if
            max_delta=max(max_delta,delta)
            ncomp=ncomp+1
        end do
    end subroutine compare
end program test_armax_gls
