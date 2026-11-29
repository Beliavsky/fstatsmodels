program test_panel_ar1
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels, only : panel_ar1_fit, panel_ar1_results
    implicit none
    integer, parameter :: dp = real64
    character(len=20), parameter :: methods(2) = [character(len=20) :: 'prais-winsten','cochrane-orcutt']
    character(len=8), parameter :: objectives(2) = ['ml      ','ssr     ']
    character(len=20), parameter :: covs(4) = [character(len=20) :: 'nonrobust','HC0','HC1','cluster']
    character(len=512) :: path
    integer :: unit,ncases,caseid,checks,boundaries
    real(dp) :: maxerr,tol
    if (command_argument_count() > 0) then
        call get_command_argument(1,path)
    else
        path = 'test/fixtures/panel_ar1_reference.dat'
    end if
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    checks = 0
    maxerr = 0.0_dp
    boundaries = 0
    do caseid = 1,ncases
        call run_case()
    end do
    close(unit)
    call edge_cases()
    write(*,'(a,i0,a,i0,a,i0,a,es13.5)') 'PASS: ',ncases,' reference fits; ',checks, &
        ' scalar checks; ',boundaries,' boundary estimates; maximum scaled error ',maxerr
contains
    subroutine run_case()
        integer :: n,k,method,obj,fe,known,cov,corr,m,df,dfi,p,ne,ng
        integer, allocatable :: g(:),t(:),cols(:),rows(:)
        real(dp), allocatable :: y(:),x(:,:),beta(:),v(:,:),bread(:,:),se(:),tv(:),pv(:),ci(:,:), &
            pred(:),err(:),tr(:),effect(:)
        real(dp) :: rhoin,bounds(2),rho,ss,ll,crit
        type(panel_ar1_results) :: res
        read(unit,*) n,k,method,obj,fe,known,cov,corr,m,df,dfi,p,ne,ng
        read(unit,*) rhoin,bounds,rho,ss,ll,crit
        allocate(y(n),x(n,k),g(n),t(n),cols(p),rows(m),beta(p),v(p,p),bread(p,p),se(p),tv(p),pv(p), &
                 ci(p,2),pred(n),err(n),tr(m),effect(ne))
        read(unit,*) y
        read(unit,*) x
        read(unit,*) g
        read(unit,*) t
        if (p > 0) read(unit,*) cols
        read(unit,*) rows
        if (p > 0) then
            read(unit,*) beta
            read(unit,*) v
            read(unit,*) bread
            read(unit,*) se
            read(unit,*) tv
            read(unit,*) pv
            read(unit,*) ci
        end if
        read(unit,*) pred
        read(unit,*) err
        read(unit,*) tr
        if (ne > 0) read(unit,*) effect
        if (known == 1) then
            tol = 1.0e-9_dp
            res = panel_ar1_fit(y,x,g,t,method=trim(methods(method)),objective=trim(objectives(obj)), &
                fixed_effects=fe==1,rho=rhoin,cov_type=trim(covs(cov)),cluster_correction=corr==1,rho_bounds=bounds)
        else
            tol = 1.0e-6_dp
            res = panel_ar1_fit(y,x,g,t,method=trim(methods(method)),objective=trim(objectives(obj)), &
                fixed_effects=fe==1,cov_type=trim(covs(cov)),cluster_correction=corr==1,rho_bounds=bounds)
        end if
        if (res%status /= 0) then
            print *, 'Failed case ',caseid,trim(res%message)
            error stop 1
        end if
        call require(res%nobs_fit == m .and. res%df_resid == df .and. res%df_inference == dfi,'degrees of freedom')
        call require(res%nclusters == ng,'contributing groups')
        call require(size(res%params)==p .and. size(res%entity_effects)==ne,'dimensions')
        call require(all(res%column_index==cols) .and. all(res%row_index==rows),'indices')
        call require(res%rho_estimated .eqv. (known==0),'estimated rho flag')
        if (known==0 .and. minval(abs(rho-bounds)) < 1.0e-7_dp) then
            call require(res%boundary,'boundary flag')
            boundaries=boundaries+1
        end if
        call check([res%rho,res%ssr,res%scale,res%loglike,res%criterion],[rho,ss,ss/real(df,dp),ll,crit],'profile')
        call check(res%params,beta,'params')
        call check(reshape(res%cov_params,[p*p]),reshape(v,[p*p]),'covariance')
        call check(reshape(res%normalized_cov_params,[p*p]),reshape(bread,[p*p]),'bread')
        call check(res%bse,se,'se')
        call check(res%tvalues,tv,'t')
        call check(res%pvalues,pv,'p')
        call check(reshape(res%conf_int(),[2*p]),reshape(ci,[2*p]),'ci')
        call check(res%fittedvalues,pred,'prediction')
        call check(res%resid,err,'residual')
        call check(res%transformed_resid,tr,'whitened residual')
        call check(res%entity_effects,effect,'effects')
    end subroutine run_case

    subroutine require(ok,msg)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: msg
        if (ok) return
        print *, 'Case ',caseid,': ',msg
        error stop 2
    end subroutine require

    subroutine check(got,want,msg)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: want(:)
        character(len=*), intent(in) :: msg
        real(dp) :: d
        integer :: i
        call require(size(got)==size(want),msg//' size')
        do i = 1,size(want)
            checks=checks+1
            if (ieee_is_nan(want(i))) then
                call require(ieee_is_nan(got(i)),msg//' NaN')
                cycle
            end if
            d=abs(got(i)-want(i))/max(1.0_dp,abs(want(i)))
            if (.not.(d <= tol)) then
                print *, 'Case ',caseid,' ',msg,' element ',i,' got ',got(i),' expected ',want(i),' discrepancy ',d
                error stop 3
            end if
            maxerr=max(maxerr,d)
        end do
    end subroutine check

    subroutine edge_cases()
        integer :: g(12),t(12),i,ix(12)
        real(dp) :: y(12),x(12,2),xx(12,0)
        type(panel_ar1_results) :: a,b
        g = [1,1,1,1,2,2,2,2,-8,-8,-8,-8]
        t = [1,2,3,4,1,2,3,4,1,2,3,4]
        x(:,1) = 1.0_dp
        x(:,2) = [(sin(real(i,dp)),i=1,12)]
        y = 1.0_dp+0.5_dp*x(:,2)+[(cos(2.1_dp*real(i,dp)),i=1,12)]
        tol = 1.0e-8_dp
        a = panel_ar1_fit(y,x,g,t,rho=-0.45_dp,fixed_effects=.true.,cov_type='cluster')
        ix = [(13-i,i=1,12)]
        b = panel_ar1_fit(y(ix),x(ix,:),g(ix),t(ix),rho=-0.45_dp,fixed_effects=.true.,cov_type='cluster')
        call require(a%status==0 .and. b%status==0,'permutation fit')
        call check(a%params,b%params,'permutation params')
        call check(a%fittedvalues(ix),b%fittedvalues,'permutation prediction')
        a = panel_ar1_fit(y,x,g,t,rho=0.3_dp,method='conditional')
        b = panel_ar1_fit(y,x,g,rho=0.3_dp,method='conditional')
        call require(a%status==0 .and. b%status==0,'implicit time fit')
        call check(a%params,b%params,'implicit time')
        a = panel_ar1_fit(y,xx,g,t,rho=0.2_dp,add_intercept=.true.)
        call require(a%status==0 .and. size(a%params)==1,'intercept-only')
        a = panel_ar1_fit(y,xx,g,t,rho=0.2_dp,fixed_effects=.true.)
        call require(a%status==0 .and. size(a%params)==0,'FE-only empty design')
        a = panel_ar1_fit(y,x,g,t,rho=1.0_dp)
        call require(a%status/=0,'unit root rejected')
        a = panel_ar1_fit(y,x,g,t,rho_bounds=[0.5_dp,-0.5_dp])
        call require(a%status/=0,'invalid bounds rejected')
        a = panel_ar1_fit(y,x,g,t,method='bad')
        call require(a%status/=0,'invalid method rejected')
        a = panel_ar1_fit(y,x,g,t(1:11))
        call require(a%status/=0,'short time rejected')
        t(2)=t(1)
        a = panel_ar1_fit(y,x,g,t)
        call require(a%status/=0,'duplicate time rejected')
        t(2)=2
        a = panel_ar1_fit(y,x,[(i,i=1,12)],t)
        call require(a%status/=0,'unidentified rho rejected')
        x(:,2)=x(:,1)
        a = panel_ar1_fit(y,x,g,t,rho=0.2_dp)
        call require(a%status/=0,'rank deficiency rejected')
        ! Time gaps exceeding default integer range must not overflow.
        t = [-huge(1),-2,0,huge(1),-huge(1),-2,0,huge(1),-huge(1),-2,0,huge(1)]
        x(:,2) = [(sin(real(i,dp)),i=1,12)]
        a = panel_ar1_fit(y,x,g,t,rho=-0.8_dp)
        call require(a%status==0,'large gap fit')
        t = [0,100000,200000,300000,0,100000,200000,300000,0,100000,200000,300000]
        a = panel_ar1_fit(y,x,g,t)
        call require(a%status/=0,'flat likelihood rejected')
    end subroutine edge_cases
end program test_panel_ar1
