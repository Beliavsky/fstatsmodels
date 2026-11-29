! SPDX-License-Identifier: MIT
program test_varma_filter
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : varma_recursion_results, varma_filter, var_filter, varma_legacy_filter, &
        var_legacy_filter, varma_simulate, varma_forecast, varma_irf, varma_forecast_cov, &
        matrix_lag_product, matrix_lag_left_divide, varma_success, varma_invalid, varma_overflow
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,npoly,i,checks
    real(dp) :: maxerr
    character(len=512) :: path
    path='test/fixtures/varma_filter_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases,npoly
    maxerr=0.0_dp; checks=0
    do i=1,ncases
        call check_case(u)
    end do
    do i=1,npoly
        call check_poly(u)
    end do
    close(u)
    call edges()
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'PASS ',ncases,' VARMA and ',npoly,' polynomial cases; ',checks, &
        ' comparisons; maximum scaled error ',maxerr
contains
    subroutine compare(x,y,label)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(x)/=size(y)) error stop 'Shape mismatch'
        if (size(x)==0) return
        err=maxval(abs(x-y)/max(1.0_dp,abs(y)))
        if (.not.(err<=2.0e-12_dp)) then
            print *,label,' case ',i,err
            error stop 'VARMA reference comparison failed'
        end if
        maxerr=max(maxerr,err); checks=checks+size(x)
    end subroutine compare

    subroutine check_case(unit)
        integer, intent(in) :: unit
        integer :: k,p,q,n,h,l,t,rc
        real(dp), allocatable :: a(:,:,:),m(:,:,:),b(:,:,:),c0(:,:,:),c(:),hy(:,:),he(:,:),y(:,:),s(:,:)
        real(dp), allocatable :: f(:,:),e(:,:),ly(:,:),le(:,:),fc(:,:),ir(:,:,:),cv(:,:,:),lf(:,:),lr(:,:)
        real(dp), allocatable :: psi(:,:,:),cov(:,:,:),ap(:,:,:),mp(:,:,:),prod(:,:,:)
        type(varma_recursion_results) :: res,sim,fore,first,second,legacy,vr
        character(len=1) :: dummy
        read(unit,*) k,p,q,n,h
        allocate(a(k,k,p),m(k,k,q),b(p,k,k),c0(q,k,k),c(k),hy(p,k),he(q,k),y(n,k),s(k,k))
        allocate(f(n,k),e(n,k),ly(p,k),le(q,k),fc(h,k),ir(k,k,h+1),cv(k,k,h),lf(n,k),lr(n,k))
        if (p>0) then
            read(unit,*) a
        else
            read(unit,'(a)') dummy
        end if
        if (q>0) then
            read(unit,*) m
        else
            read(unit,'(a)') dummy
        end if
        read(unit,*) c
        if (p>0) then
            read(unit,*) hy
        else
            read(unit,'(a)') dummy
        end if
        if (q>0) then
            read(unit,*) he
        else
            read(unit,'(a)') dummy
        end if
        read(unit,*) y; read(unit,*) s; read(unit,*) f; read(unit,*) e
        if (p>0) then
            read(unit,*) ly
        else
            read(unit,'(a)') dummy
        end if
        if (q>0) then
            read(unit,*) le
        else
            read(unit,'(a)') dummy
        end if
        read(unit,*) fc; read(unit,*) ir; read(unit,*) cv; read(unit,*) lf; read(unit,*) lr
        res=varma_filter(y,a,m,c,hy,he)
        if (res%status/=varma_success) error stop 'Filtering failed'
        call compare(reshape(res%fittedvalues,[n*k]),reshape(f,[n*k]),'fitted')
        call compare(reshape(res%innovations,[n*k]),reshape(e,[n*k]),'innovations')
        call compare(reshape(res%last_y,[p*k]),reshape(ly,[p*k]),'last_y')
        call compare(reshape(res%last_e,[q*k]),reshape(le,[q*k]),'last_e')
        sim=varma_simulate(e,a,m,c,hy,he)
        if (sim%status/=varma_success) error stop 'Simulation failed'
        call compare(reshape(sim%values,[n*k]),reshape(y,[n*k]),'simulation')
        call compare(reshape(sim%fittedvalues,[n*k]),reshape(f,[n*k]),'simulation means')
        fore=varma_forecast(h,a,m,c,res%last_y,res%last_e)
        if (fore%status/=varma_success) error stop 'Forecast failed'
        call compare(reshape(fore%values,[h*k]),reshape(fc,[h*k]),'forecast')
        psi=varma_irf(a,m,h,rc)
        if (rc/=varma_success) error stop 'IRF failed'
        call compare(reshape(psi,[k*k*(h+1)]),reshape(ir,[k*k*(h+1)]),'IRF')
        cov=varma_forecast_cov(a,m,s,h,rc)
        if (rc/=varma_success) error stop 'Forecast covariance failed'
        call compare(reshape(cov,[k*k*h]),reshape(cv,[k*k*h]),'forecast covariance')
        ! Split input into two calls, including empty prefix for n=1.
        t=n/2
        first=varma_filter(y(:t,:),a,m,c,hy,he)
        if (first%status/=0) error stop 'First split failed'
        second=varma_filter(y(t+1:,:),a,m,c,first%last_y,first%last_e)
        if (second%status/=0) error stop 'Second split failed'
        call compare(reshape(second%innovations,[(n-t)*k]),reshape(e(t+1:,:),[(n-t)*k]),'split innovations')
        call compare(reshape(second%last_e,[q*k]),reshape(le,[q*k]),'split last_e')
        call compare(reshape(second%last_y,[p*k]),reshape(ly,[p*k]),'split last_y')
        do l=1,p
            b(p+1-l,:,:)=transpose(a(:,:,l))
        end do
        do l=1,q
            c0(q+1-l,:,:)=transpose(m(:,:,l))
        end do
        legacy=varma_legacy_filter(y,b,c0,c)
        if (legacy%status/=0.or.legacy%hold_back/=min(n,max(p,q))) error stop 'Legacy failed'
        call compare(reshape(legacy%fittedvalues,[n*k]),reshape(lf,[n*k]),'legacy fit')
        call compare(reshape(legacy%innovations,[n*k]),reshape(lr,[n*k]),'legacy innovations')
        if (q==0) then
            vr=var_legacy_filter(y,b,c)
            if (vr%status/=0) error stop 'VAR legacy failed'
            call compare(reshape(vr%fittedvalues,[n*k]),reshape(lf,[n*k]),'VAR legacy fit')
            vr=var_filter(y,a,c,hy)
            if (vr%status/=0) error stop 'VAR filter failed'
            call compare(reshape(vr%fittedvalues,[n*k]),reshape(f,[n*k]),'VAR fit')
        end if
        ! The transfer series solves A(L) Psi(L) = M(L), multiplication order matters.
        allocate(ap(k,k,p+1),mp(k,k,q+1))
        ap(:,:,1)=ir(:,:,1); mp(:,:,1)=ir(:,:,1)
        ap(:,:,2:)=-a; mp(:,:,2:)=m
        prod=matrix_lag_left_divide(ap,mp,h+1,rc)
        if (rc/=0) error stop 'Transfer quotient failed'
        call compare(reshape(prod,[k*k*(h+1)]),reshape(ir,[k*k*(h+1)]),'transfer quotient')
    end subroutine check_case

    subroutine check_poly(unit)
        integer, intent(in) :: unit
        integer :: k,d,pa,pb,terms,rc
        real(dp), allocatable :: a(:,:,:),b(:,:,:),pr(:,:,:),dv(:,:,:),got(:,:,:),re(:,:,:),rhs(:,:,:)
        read(unit,*) k,d,pa,pb,terms
        allocate(a(k,k,pa),b(k,d,pb),pr(k,d,pa+pb-1),dv(k,d,terms))
        read(unit,*) a; read(unit,*) b; read(unit,*) pr; read(unit,*) dv
        got=matrix_lag_product(a,b,rc)
        if (rc/=0) error stop 'Polynomial product failed'
        call compare(reshape(got,[size(pr)]),reshape(pr,[size(pr)]),'polynomial product')
        got=matrix_lag_left_divide(a,b,terms,rc)
        if (rc/=0) error stop 'Polynomial division failed'
        call compare(reshape(got,[size(dv)]),reshape(dv,[size(dv)]),'polynomial division')
        re=matrix_lag_product(a,got,rc)
        if (rc/=0) error stop 'Polynomial recombination failed'
        allocate(rhs(k,d,terms),source=0.0_dp)
        rhs(:,:,:min(terms,pb))=b(:,:,:min(terms,pb))
        call compare(reshape(re(:,:,:terms),[size(rhs)]),reshape(rhs,[size(rhs)]),'polynomial recombination')
    end subroutine check_poly

    subroutine edges()
        real(dp) :: a(2,2,1),m(2,2,1),y(3,2),c(2),s(2,2),bad(2,2,1)
        real(dp), allocatable :: z(:,:,:)
        integer :: rc
        type(varma_recursion_results) :: fit,sim
        a=0.0_dp; m=0.0_dp; y=2.0_dp; c=[1.0_dp,2.0_dp]
        fit=varma_filter(y,a,m,c)
        if (fit%status/=0) error stop 'Default history failed'
        call compare(fit%fittedvalues(:,1),[1.0_dp,1.0_dp,1.0_dp],'constant fit')
        sim=varma_simulate(fit%innovations,a,m,c)
        call compare(reshape(sim%values,[6]),reshape(y,[6]),'default history roundtrip')
        fit=varma_forecast(0,a,m,c,fit%last_y,fit%last_e)
        if (fit%status/=0.or.size(fit%values,1)/=0) error stop 'Empty forecast failed'
        z=varma_irf(a,m,0,rc)
        if (rc/=0.or.size(z,3)/=1) error stop 'Zero horizon IRF failed'
        s=0.0_dp; s(1,1)=1.0_dp
        z=varma_forecast_cov(a,m,s,0,rc)
        if (rc/=0.or.size(z,3)/=0) error stop 'Empty covariance failed'
        z=varma_forecast_cov(a,m,s,2,rc)
        if (rc/=0) error stop 'Singular PSD covariance failed'
        s(1,2)=0.2_dp
        z=varma_forecast_cov(a,m,s,2,rc)
        if (rc/=varma_invalid) error stop 'Asymmetry not rejected'
        s=0.0_dp; s(1,1)=-1.0_dp
        z=varma_forecast_cov(a,m,s,2,rc)
        if (rc/=varma_invalid) error stop 'Indefinite covariance not rejected'
        fit=varma_filter(y,a,m,initial_y=y)
        if (fit%status/=varma_invalid) error stop 'Bad history not rejected'
        fit=varma_filter(y,a,m,hold_back=-1)
        if (fit%status/=varma_invalid) error stop 'Bad hold_back not rejected'
        fit=varma_filter(y,a,m,const=c(:1))
        if (fit%status/=varma_invalid) error stop 'Bad constant not rejected'
        bad=a; bad(1,1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
        fit=varma_filter(y,bad,m)
        if (fit%status/=varma_invalid) error stop 'NaN not rejected'
        bad=a; bad(1,1,1)=huge(1.0_dp)
        fit=varma_filter(y,bad,m)
        if (fit%status/=varma_overflow) error stop 'Overflow not reported'
        z=matrix_lag_left_divide(a,m,3,rc)
        if (rc/=varma_invalid) error stop 'Nonidentity leading block not rejected'
        a(1,1,1)=1.0_dp; a(2,2,1)=1.0_dp
        z=matrix_lag_left_divide(a,m,0,rc)
        if (rc/=0.or.size(z,3)/=0) error stop 'Empty quotient failed'
    end subroutine edges
end program test_varma_filter
