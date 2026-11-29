program test_panel_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : panel_fit, panel_regression_fit, panel_regression_results, repanel_cov
    implicit none
    integer, parameter :: dp = real64
    character(len=12), parameter :: models(4) = [character(len=12) :: 'pooled','between','fixed','random']
    character(len=12), parameter :: effects(3) = [character(len=12) :: 'entity','time','twoway']
    character(len=20), parameter :: covs(0:5) = [character(len=20) :: 'nonrobust','HC0','HC1', &
        'cluster_entity','cluster_time','cluster_twoway']
    type(panel_regression_results) :: f,other
    integer :: unit,ncase,c,n,k,im,ie,ic,correct,weighted,known,i,j,p,m,rfe,nc,df,dfi,trunc,checks,st,nzero
    integer, allocatable :: g(:),t(:),active(:),perm(:)
    real(dp), allocatable :: y(:),x(:,:),beta(:),v(:,:),bread(:,:),r(:),fitted(:),rt(:),ef(:),theta(:),pv(:),ci(:,:),outci(:,:)
    real(dp), allocatable :: omega(:,:),x2(:,:),y2(:)
    real(dp) :: ve,vu,ssr,scale,ve_ref,vu_ref,maxerr,nan
    character(len=1024) :: path

    path = 'test/fixtures/panel_regression_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    maxerr = 0.0_dp
    checks = 0
    nzero = 0
    do c = 1,ncase
        read(unit,*) n,k,im,ie,ic,correct,weighted,known
        read(unit,*) ve,vu
        allocate(y(n),x(n,k),g(n),t(n))
        do i = 1,n
            read(unit,*) g(i),t(i)
            read(unit,*) y(i),x(i,:)
        end do
        read(unit,*) m,p,rfe,nc,df,dfi,trunc
        allocate(active(p),beta(p),v(p,p),bread(p,p),r(m),fitted(m),rt(m),pv(p),ci(p,2))
        read(unit,*) active
        read(unit,*) ssr,scale,ve_ref,vu_ref
        read(unit,*) beta
        do i = 1,p
            read(unit,*) v(i,:)
        end do
        do i = 1,p
            read(unit,*) bread(i,:)
        end do
        read(unit,*) r
        read(unit,*) fitted
        read(unit,*) rt
        read(unit,*) pv
        do i = 1,p
            read(unit,*) ci(i,:)
        end do
        if (im == 3) then
            allocate(ef(n))
            read(unit,*) ef
        end if
        if (im == 4) then
            j = size(pack(g,[(count(g(:i)==g(i))==1,i=1,n)]))
            if (ie == 2) j = size(pack(t,[(count(t(:i)==t(i))==1,i=1,n)]))
            allocate(theta(j))
            read(unit,*) theta
        end if
        if (known == 1) then
            f = panel_fit(y,x,g,t,models(im),effects(ie),covs(ic),between_weighted=weighted==1, &
                cluster_correction=correct==1,variance_effect=ve,variance_error=vu)
        else
            f = panel_fit(y,x,g,t,models(im),effects(ie),covs(ic),between_weighted=weighted==1, &
                cluster_correction=correct==1)
        end if
        if (f%status /= 0) print *, 'case',c,trim(models(im)),trim(effects(ie)),trim(covs(ic)),trim(f%message)
        call check(f%status == 0,'fit status')
        call check(f%nobs == n .and. f%nobs_fit == m .and. f%rank == p,'fit dimensions')
        call check(f%rank_effects == rfe .and. f%ncomponents == nc,'effect rank and components')
        call check(f%df_resid == df .and. f%df_inference == dfi,'degrees of freedom')
        call check(all(f%column_index == active),'active column mapping')
        call near(f%params,beta,'params')
        call near(reshape(f%cov_params,[p*p]),reshape(v,[p*p]),'covariance')
        call near(reshape(f%normalized_cov_params,[p*p]),reshape(bread,[p*p]),'bread')
        call near(f%resid,r,'residuals')
        call near(f%fittedvalues,fitted,'fitted values')
        call near(f%transformed_resid,rt,'transformed residuals')
        call near([f%ssr,f%scale],[ssr,scale],'SSR/scale')
        outci = f%conf_int()
        do j = 1,p
            if (pv(j) >= 0.0_dp) then
                call near([f%pvalues(j)],[pv(j)],'pvalue')
                call near(outci(j,:),ci(j,:),'confidence interval')
            else if (v(j,j) < -1.0e-12_dp) then
                call check(ieee_is_nan(f%bse(j)),'negative variance: undefined SE')
            end if
        end do
        if (im == 3) then
            call near(f%absorbed_effect,ef,'absorbed effect')
            call check(size(f%absorbed_columns) == k-p,'absorbed column count')
            deallocate(ef)
        end if
        if (im == 4) then
            call near([f%variance_effect,f%variance_error],[ve_ref,vu_ref],'variance components')
            call check(f%variance_truncated .eqv. (trunc==1),'zero variance truncation flag')
            if (trunc == 1) nzero = nzero+1
            call near(f%theta,theta,'quasi-demeaning coefficients')
            deallocate(theta)
        end if
        deallocate(y,x,g,t,active,beta,v,bread,r,fitted,rt,pv,ci,outci)
    end do
    close(unit)

    ! Arbitrary labels, repeated cells, input permutation, absorbed columns and rank failures.
    n = 36
    allocate(y(n),x(n,2),g(n),t(n),perm(n))
    do i = 1,n
        g(i) = (i-1)/6*100-29
        t(i) = mod(i-1,6)*10+71
        x(i,1) = sin(real(i,dp))
        x(i,2) = cos(real(3*i,dp))
        y(i) = 2*x(i,1)-x(i,2)+0.3_dp*g(i)+0.5_dp*t(i)+sin(real(i*i,dp))
        perm(i) = n-i+1
    end do
    f = panel_fit(y,x,g,t,model='fixed',effects='twoway',cov_type='cluster_twoway',add_intercept=.true.)
    call check(f%status == 0 .and. f%inserted_intercept,'intercept absorbed')
    call check(all(f%column_index == [2,3]) .and. all(f%absorbed_columns == [1]),'intercept index')
    other = panel_fit(y(perm),x(perm,:),g(perm),t(perm),model='fixed',effects='twoway',cov_type='cluster_twoway')
    call check(other%status == 0,'permuted fit')
    call near(other%params,f%params,'permutation coefficients')
    call near(reshape(other%cov_params,[4]),reshape(f%cov_params,[4]),'permutation covariance')
    call near(other%resid,f%resid(perm),'permutation residuals')
    other = panel_fit(y,x,g,t,model='fixed',effects='twoway',maxiter=1)
    call check(other%status == 3,'projection budget exhausted')
    x2 = x
    x2(:,2) = x2(:,1)+real(g,dp)+real(t,dp)
    other = panel_fit(y,x2,g,t,model='fixed',effects='twoway')
    call check(other%status == 2,'jointly absorbed combination rejected')
    x2(:,1) = real(g,dp)
    x2(:,2) = real(t,dp)
    other = panel_fit(y,x2,g,t,model='fixed',effects='twoway')
    call check(other%status == 2,'all columns absorbed')
    other = panel_fit(y,x,g,model='fixed',effects='time')
    call check(other%status /= 0,'missing time labels')
    other = panel_fit(y,x,g,t,model='random',variance_effect=1.0_dp)
    call check(other%status /= 0,'incomplete variance arguments')
    other = panel_fit(y,x,g,t,model='random',variance_effect=1.0_dp,variance_error=-1.0_dp)
    call check(other%status /= 0,'negative variance')
    other = panel_fit(y,x,g,t,model='between',effects='twoway')
    call check(other%status /= 0,'unsupported two-way between')
    other = panel_fit(y,x,g,t,model='between',cov_type='cluster_time')
    call check(other%status /= 0,'between clustering invalid')
    other = panel_fit(y,x,spread(1,1,n),t,cov_type='cluster_entity')
    call check(other%status == 4,'one cluster rejected')
    other = panel_fit(y,x,g,t,model='random',variance_effect=0.0_dp,variance_error=1.0_dp)
    f = panel_fit(y,x,g,t)
    call check(other%status == 0 .and. f%status == 0,'zero random effect variance')
    call near(other%params,f%params,'zero random effect gives pooled coefficients')
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    y2 = y
    y2(2) = nan
    other = panel_fit(y2,x,g)
    call check(other%status /= 0,'nonfinite response')
    omega = repanel_cov(reshape([g,t],[n,2]),[2.0_dp,3.0_dp,4.0_dp],st)
    call check(st == 0 .and. size(omega,1) == n,'repanel covariance status')
    do j = 1,n
        do i = 1,n
            call near([omega(i,j)],[merge(2.0_dp,0.0_dp,g(i)==g(j)) + &
                merge(3.0_dp,0.0_dp,t(i)==t(j)) + merge(4.0_dp,0.0_dp,i==j)],'repanel covariance entry')
        end do
    end do
    omega = repanel_cov(reshape([g,t],[n,2]),[2.0_dp,3.0_dp,-4.0_dp],st)
    call check(st /= 0 .and. size(omega) == 0,'invalid repanel covariance')
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',ncase,' reference fits, ',checks, &
        ' scalar checks, ',nzero,' truncated variance fits; max scaled error ',maxerr
contains
    subroutine check(ok,msg)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: msg
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',msg
            error stop 1
        end if
    end subroutine check
    subroutine near(a,b,msg)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: msg
        real(dp) :: err
        call check(size(a)==size(b),'matching reference sizes: '//msg)
        err = maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (.not.(err <= 5.0e-8_dp)) then
            print *, 'error ',err,' case ',c,' ',msg
            print *, 'actual ',a
            print *, 'expected ',b
            error stop 2
        end if
        maxerr = max(maxerr,err)
        checks = checks+size(a)
    end subroutine near
end program test_panel_regression
