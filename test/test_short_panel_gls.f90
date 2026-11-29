program test_short_panel_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : short_panel_gls_fit, short_panel_gls2_fit, short_panel_gls_results
    implicit none
    integer, parameter :: dp = real64
    character(len=16), parameter :: covs(0:3) = [character(len=16) :: 'nonrobust','HC0','HC1','cluster']
    character(len=512) :: path
    integer :: unit,ncases,caseid,checks,converged_cases
    real(dp) :: maxerr
    path = 'test/fixtures/short_panel_gls_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    checks = 0
    converged_cases = 0
    maxerr = 0.0_dp
    do caseid = 1,ncases
        call run_case()
    end do
    close(unit)
    call edge_cases()
    write(*,'(a,i0,a,i0,a,i0,a,es13.5)') 'PASS: ',ncases,' reference fits; ',checks, &
        ' scalar checks; ',converged_cases,' tolerance-driven convergences; max scaled error ',maxerr
contains
    subroutine run_case()
        integer :: n,p,ng,nt,known,explicit,mi,cov,corr,converged,ni,balanced,complete
        integer, allocatable :: g(:),t(:),times(:),pairs(:,:),rows(:)
        real(dp), allocatable :: y(:),x(:,:),initial(:,:),params(:),sigma(:,:),bread(:,:),v(:,:), &
            se(:),tv(:),pv(:),ci(:,:),pred(:),r(:),wr(:),hist(:,:),llhist(:)
        real(dp) :: tol,shrink,ridge,ss,scale,ll,dpar,dsig
        type(short_panel_gls_results) :: f
        read(unit,*) n,p,ng,nt,known,explicit,mi,cov,corr,converged,ni,balanced,complete
        read(unit,*) tol,shrink,ridge,ss,scale,ll,dpar,dsig
        allocate(y(n),x(n,p),g(n),t(n),initial(nt,nt),times(nt),pairs(nt,nt),rows(n),params(p), &
                 sigma(nt,nt),bread(p,p),v(p,p),se(p),tv(p),pv(p),ci(p,2),pred(n),r(n),wr(n), &
                 hist(p,ni),llhist(ni))
        read(unit,*) y
        read(unit,*) x
        read(unit,*) g
        read(unit,*) t
        read(unit,*) initial
        read(unit,*) times
        read(unit,*) pairs
        read(unit,*) rows
        read(unit,*) params
        read(unit,*) sigma
        read(unit,*) bread
        read(unit,*) v
        read(unit,*) se
        read(unit,*) tv
        read(unit,*) pv
        read(unit,*) ci
        read(unit,*) pred
        read(unit,*) r
        read(unit,*) wr
        read(unit,*) hist
        read(unit,*) llhist
        if (explicit == 1) then
            if (known == 1) then
                f = short_panel_gls_fit(y,x,g,t,initial,mi,tol,shrink,ridge, &
                                        cov_type=covs(cov),cluster_correction=corr==1)
            else
                f = short_panel_gls_fit(y,x,g,t,maxiter=mi,tolerance=tol,shrinkage=shrink,ridge=ridge, &
                                        cov_type=covs(cov),cluster_correction=corr==1)
            end if
        else
            if (known == 1) then
                f = short_panel_gls_fit(y,x,g,sigma_i=initial,maxiter=mi,tolerance=tol,shrinkage=shrink,ridge=ridge, &
                                        cov_type=covs(cov),cluster_correction=corr==1)
            else
                f = short_panel_gls2_fit(y,x,g,maxiter=mi,tolerance=tol,shrinkage=shrink,ridge=ridge, &
                                         cov_type=covs(cov),cluster_correction=corr==1)
            end if
        end if
        if (f%status /= 0) then
            write(*,*) 'Failed reference fit ',caseid,': ',trim(f%message)
            error stop 'reference fit failed'
        end if
        if (f%nobs /= n .or. f%nentity /= ng .or. f%ntime /= nt .or. f%rank /= p .or. f%df_resid /= n-p) &
            error stop 'dimensions'
        if (f%df_inference /= merge(ng-1,n-p,cov==3)) error stop 'inference df'
        if (f%niter /= ni .or. (f%converged .neqv. (converged==1))) then
            write(*,*) 'Iteration mismatch',caseid,f%niter,ni,f%converged,converged
            error stop 'iterations'
        end if
        if (f%balanced .neqv. (balanced==1)) error stop 'balance flag'
        if (f%complete_pair_coverage .neqv. (complete==1)) error stop 'pair coverage flag'
        if (f%covariance_estimated .neqv. (ni>1)) error stop 'estimated flag'
        if (any(f%time_labels /= times) .or. any(f%pair_counts /= pairs) .or. any(f%row_index /= rows)) &
            error stop 'labels, pair counts or sort order'
        if (tol > 0.0_dp .and. f%converged) converged_cases = converged_cases+1
        call check('params',f%params,params)
        call check('sigma',reshape(f%sigma_i,[nt*nt]),reshape(sigma,[nt*nt]))
        call check('bread',reshape(f%normalized_cov_params,[p*p]),reshape(bread,[p*p]))
        call check('covariance',reshape(f%cov_params,[p*p]),reshape(v,[p*p]))
        call check('standard errors',f%bse,se)
        call check('t values',f%tvalues,tv)
        call check('p values',f%pvalues,pv)
        call check('confidence intervals',reshape(f%conf_int(),[p*2]),reshape(ci,[p*2]))
        call check('fitted values',f%fittedvalues,pred)
        call check('residuals',f%resid,r)
        call check('whitened residuals',f%whitened_resid,wr)
        call check('history',reshape(f%params_history,[p*ni]),reshape(hist,[p*ni]))
        call check('loglike history',f%loglike_history,llhist)
        call check('diagnostics',[f%ssr,f%scale,f%loglike],[ss,scale,ll])
        if (ni > 1) call check('convergence metrics',[f%parameter_change,f%covariance_change],[dpar,dsig])
    end subroutine run_case

    subroutine check(name,actual,expected)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp) :: discrepancy
        if (size(actual) /= size(expected)) error stop 'comparison size mismatch'
        if (.not.all(ieee_is_finite(actual))) then
            write(*,*) caseid,name
            error stop 'nonfinite comparison'
        end if
        discrepancy = maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        maxerr = max(maxerr,discrepancy)
        checks = checks+size(actual)
        if (discrepancy > 5.0e-9_dp) then
            write(*,*) 'case ',caseid,', ',name,', error ',discrepancy
            error stop 'numerical discrepancy'
        end if
    end subroutine check

    subroutine edge_cases()
        integer, parameter :: n=12
        integer :: g(n),t(n),i,perm(n)
        real(dp) :: y(n),x(n,2),sig(4,4),x0(n,0)
        type(short_panel_gls_results) :: f,h
        do i=1,n
            g(i) = (i-1)/4-10
            t(i) = mod(i-1,4)*3-8
            x(i,:) = [1.0_dp,sin(real(i,dp)*0.7_dp)]
            y(i) = 1.0_dp+x(i,2)+cos(real(i,dp)*1.3_dp)
            perm(i) = n+1-i
        end do
        f = short_panel_gls_fit(y,x,g,t)
        if (f%status == 0) error stop 'rank deficient residual covariance accepted'
        f = short_panel_gls2_fit(y,x,g,t,shrinkage=0.2_dp,maxiter=4,tolerance=0.0_dp,cov_type='cluster')
        if (f%status /= 0) error stop 'regularized fit failed'
        h = short_panel_gls_fit(y(perm),x(perm,2:2),g(perm),t(perm),shrinkage=0.2_dp,maxiter=4, &
                                tolerance=0.0_dp,cov_type='cluster',add_intercept=.true.)
        if (h%status /= 0) error stop 'permuted fit failed'
        call check('permutation',h%params,f%params)
        call check('permuted cov',reshape(h%cov_params,[4]),reshape(f%cov_params,[4]))
        call check('permuted residuals',h%resid,f%resid(perm))
        f = short_panel_gls_fit(y(:n-1),x(:n-1,:),g(:n-1),t(:n-1),shrinkage=0.2_dp,maxiter=6,tolerance=0.0_dp)
        h = short_panel_gls_fit(1.0e4_dp*y(:n-1),x(:n-1,:),g(:n-1),t(:n-1), &
                                shrinkage=0.2_dp,maxiter=6,tolerance=0.0_dp)
        if (f%status /= 0 .or. h%status /= 0) error stop 'unbalanced rescaling fit failed'
        call check('response scaling',h%params/1.0e4_dp,f%params)
        call check('covariance scaling',reshape(h%sigma_i/1.0e8_dp,[16]),reshape(f%sigma_i,[16]))
        if (f%balanced) error stop 'unbalanced not detected'
        h = short_panel_gls_fit(y,x0,g,t,maxiter=1,add_intercept=.true.)
        if (h%status /= 0 .or. size(h%params) /= 1) error stop 'intercept only'
        call check('intercept only',h%params,[sum(y)/real(n,dp)])
        h = short_panel_gls_fit(0.0_dp*y,x,g,t,maxiter=1)
        if (h%status /= 0 .or. h%ssr /= 0.0_dp) error stop 'zero-response fixed fit'
        if (ieee_is_finite(h%loglike) .or. h%loglike < 0.0_dp) error stop 'exact fit profile likelihood'
        sig = 0.0_dp
        do i=1,4
            sig(i,i) = 1.0_dp
        end do
        h = short_panel_gls_fit(y,x,g,t,sigma_i=sig,maxiter=1)
        if (h%status /= 0 .or. .not.h%converged .or. h%covariance_estimated) error stop 'fixed covariance'
        sig(1,1) = -1.0_dp
        h = short_panel_gls_fit(y,x,g,t,sigma_i=sig,maxiter=1)
        if (h%status == 0) error stop 'indefinite covariance accepted'
        sig(1,1) = 1.0_dp
        sig(2,1) = 0.2_dp
        h = short_panel_gls_fit(y,x,g,t,sigma_i=sig,maxiter=1)
        if (h%status == 0) error stop 'asymmetric covariance accepted'
        t(2) = t(1)
        h = short_panel_gls_fit(y,x,g,t,maxiter=1)
        if (h%status == 0) error stop 'duplicate times accepted'
        t(2) = -5
        x(:,2) = 1.0_dp
        h = short_panel_gls_fit(y,x,g,t,maxiter=1)
        if (h%status == 0) error stop 'singular design accepted'
        h = short_panel_gls_fit(y,x,g,t,maxiter=0)
        if (h%status == 0) error stop 'invalid maxiter accepted'
        h = short_panel_gls_fit(y,x,g,t,shrinkage=1.1_dp)
        if (h%status == 0) error stop 'invalid shrinkage accepted'
        h = short_panel_gls_fit(y,x,g,t,cov_type='invalid')
        if (h%status == 0) error stop 'invalid covariance type accepted'
        print *, 'PASS: regularization, permutation, response scaling, intercept-only and invalid-input tests'
    end subroutine edge_cases
end program test_short_panel_gls
