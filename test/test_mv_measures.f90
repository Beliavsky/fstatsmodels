program test_mv_measures
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use statsmodels, only : gaussian_kde_fit, gaussian_kde_results, kde_information_results, binned_information_results, &
        mutualinfo_kde, mutualinfo_kde_fit, mutualinfo_kde_2sample, mutualinfo_kde_2sample_fit, &
        mutualinfo_binned, mutualinfo_binned_fit
    implicit none
    type(gaussian_kde_results) :: kde, kde2
    type(kde_information_results) :: mi, mi2
    type(binned_information_results) :: hist
    real(dp), allocatable :: x(:,:), y(:,:), q(:,:), grid(:), ref(:), loo_ref(:), eval_ref(:), fac(:), scores(:)
    real(dp), allocatable :: ex(:), ey(:), local(:,:), tmp(:), xv(:), yv(:)
    integer, allocatable :: bx(:), by(:), counts(:,:), skip(:)
    real(dp) :: mult, factor, summary(2), maxerr, inf, v, a(6), b(6), tol
    integer :: unit, cases, i, j, n, m, d, code, ng, boundary, loo, nx, ny, ncheck, bounds(3), previous
    character(512) :: path
    character(16) :: method
    path = 'test/fixtures/mv_measures_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    ncheck = 0
    maxerr = 0.0_dp
    tol = 3.0e-10_dp
    read(unit,*) cases
    do i = 1,cases
        read(unit,*) n,d,m,code,mult,ng,boundary
        allocate(x(n,d),q(m,d),grid(ng),ref(n),loo_ref(n),eval_ref(m))
        read(unit,*) grid
        read(unit,*) x
        read(unit,*) q
        read(unit,*) factor
        read(unit,*) ref
        read(unit,*) loo_ref
        read(unit,*) eval_ref
        method = method_name(code)
        if (code == 3) then
            allocate(fac(ng),scores(ng))
            read(unit,*) fac
            read(unit,*) scores
            kde = gaussian_kde_fit(x,method,mult,grid)
            call ensure_kde(kde)
            call check(kde%cv_factors,fac,'CV factors')
            call check(kde%cv_scores,scores,'CV scores')
            deallocate(fac,scores)
        else
            kde = gaussian_kde_fit(x,method,mult)
            call ensure_kde(kde)
        end if
        if (kde%cv_at_boundary .neqv. (boundary == 1)) error stop 'KDE boundary'
        call check([kde%factor],[factor],'factor')
        call check(kde%training_logpdf(),ref,'training log density')
        call check(kde%training_logpdf(.true.),loo_ref,'deleted log density')
        call check(kde%logpdf(q),eval_ref,'evaluation log density')
        call check(kde%pdf(q),exp(eval_ref),'evaluation density')
        skip = [(j,j=1,n)]
        call check(kde%logpdf(x,skip),loo_ref,'explicit deleted component')
        if (d == 1 .and. code /= 3) then
            kde2 = gaussian_kde_fit(x(:,1),method,mult)
            call ensure_kde(kde2)
            call check(kde2%training_logpdf(),ref,'vector fit')
        end if
        deallocate(x,q,grid,ref,loo_ref,eval_ref)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',cases,' KDE reference cases; max scaled error ',maxerr
    read(unit,*) cases
    do i = 1,cases
        read(unit,*) n,code,mult,ng,loo
        allocate(xv(n),yv(n),grid(ng),ref(n),fac(3))
        read(unit,*) grid
        read(unit,*) xv
        read(unit,*) yv
        read(unit,*) summary
        read(unit,*) fac
        read(unit,*) bounds
        read(unit,*) ref
        method = method_name(code)
        if (code == 3) then
            mi = mutualinfo_kde_fit(yv,xv,loo==1,method,mult,grid)
            v = mutualinfo_kde(yv,xv,normed=.false.,leave_one_out=loo==1,bw_method=method,bw_multiplier=mult,cv_grid=grid)
        else
            mi = mutualinfo_kde_fit(yv,xv,loo==1,method,mult)
            v = mutualinfo_kde(yv,xv,normed=.false.,leave_one_out=loo==1,bw_method=method,bw_multiplier=mult)
        end if
        call ensure_info(mi)
        if (any(mi%cv_at_boundary .neqv. (bounds==1))) error stop 'MI boundary'
        call check([mi%estimate,mi%normalized,v],[summary,summary(1)],'paired MI summary')
        call check(mi%bandwidths,fac,'paired MI factors')
        call check(mi%local,ref,'paired MI local')
        deallocate(xv,yv,grid,ref,fac)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',cases,' paired MI cases; cumulative max scaled error ',maxerr
    read(unit,*) cases
    do i = 1,cases
        read(unit,*) n,m,d,code,mult,ng,loo
        allocate(x(n,d),y(m,d),grid(ng),ref(n),fac(2))
        read(unit,*) grid
        read(unit,*) x
        read(unit,*) y
        read(unit,*) summary
        read(unit,*) fac
        read(unit,*) bounds(1:2)
        read(unit,*) ref
        method = method_name(code)
        if (code == 3) then
            mi = mutualinfo_kde_2sample_fit(y,x,loo==1,method,mult,grid)
            v = mutualinfo_kde_2sample(y,x,normed=.false.,leave_one_out=loo==1,bw_method=method,bw_multiplier=mult,cv_grid=grid)
        else
            mi = mutualinfo_kde_2sample_fit(y,x,loo==1,method,mult)
            v = mutualinfo_kde_2sample(y,x,normed=.false.,leave_one_out=loo==1,bw_method=method,bw_multiplier=mult)
        end if
        call ensure_info(mi)
        if (any(mi%cv_at_boundary(1:2) .neqv. (bounds(1:2)==1))) error stop 'KL boundary'
        call check([mi%estimate,mi%normalized,v],[summary,summary(1)],'two sample KL summary')
        call check(mi%bandwidths(1:2),fac,'KL factors')
        call check(mi%local,ref,'KL local')
        if (d == 1 .and. code /= 3) then
            mi2 = mutualinfo_kde_2sample_fit(y(:,1),x(:,1),loo==1,method,mult)
            call ensure_info(mi2)
            call check([mi2%estimate,mutualinfo_kde_2sample(y(:,1),x(:,1),.false.,loo==1,method,mult)], &
                [summary(1),summary(1)],'KL vector')
        end if
        deallocate(x,y,grid,ref,fac)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',cases,' two-sample KL cases; cumulative max scaled error ',maxerr
    read(unit,*) cases
    do i = 1,cases
        read(unit,*) n,code,nx,ny
        allocate(xv(n),yv(n),bx(n),by(n),counts(ny,nx),local(ny,nx))
        read(unit,*) xv
        read(unit,*) yv
        if (code == 5) then
            allocate(ex(nx+1),ey(ny+1))
            read(unit,*) ex
            read(unit,*) ey
        end if
        read(unit,*) bx
        read(unit,*) by
        read(unit,*) counts
        read(unit,*) summary
        read(unit,*) local
        select case(code)
        case(1)
            hist = mutualinfo_binned_fit(yv,xv)
            v = mutualinfo_binned(yv,xv,normed=.false.)
        case(2)
            hist = mutualinfo_binned_fit(yv,xv,bins_x=nx,bins_y=ny)
            v = mutualinfo_binned(yv,xv,normed=.false.,bins_x=nx,bins_y=ny)
        case(3)
            hist = mutualinfo_binned_fit(yv,xv,method='ef',bins_x=nx,bins_y=ny)
            v = mutualinfo_binned(yv,xv,normed=.false.,method='ef',bins_x=nx,bins_y=ny)
        case(4)
            hist = mutualinfo_binned_fit(yv,xv,method='fd')
            v = mutualinfo_binned(yv,xv,normed=.false.,method='fd')
        case(5)
            hist = mutualinfo_binned_fit(yv,xv,edges_x=ex,edges_y=ey)
            v = mutualinfo_binned(yv,xv,normed=.false.,edges_x=ex,edges_y=ey)
            deallocate(ex,ey)
        end select
        if (hist%status /= 0) then
            print *,i,hist%message
            error stop 'binned fit'
        end if
        if (hist%nx /= nx .or. hist%ny /= ny) then
            print *,i,code,nx,ny,hist%nx,hist%ny
            error stop 'number of bins'
        end if
        if (any(hist%xbins /= bx) .or. any(hist%ybins /= by) .or. any(hist%counts /= counts)) then
            print *,i,code,nx,ny
            print *,hist%xbins,bx
            print *,hist%ybins,by
            error stop 'bin assignment'
        end if
        call check([hist%estimate,hist%normalized,v,sum(hist%joint),sum(hist%local)], &
            [summary,summary(1),1.0_dp,summary(1)],'binned MI summary')
        call check(reshape(hist%joint,[nx*ny]),real(reshape(counts,[nx*ny]),dp)/n,'binned probabilities')
        call check(reshape(hist%local,[nx*ny]),reshape(local,[nx*ny]),'binned local contributions')
        ncheck = ncheck+2*n+nx*ny
        deallocate(xv,yv,bx,by,counts,local)
    end do
    close(unit)
    print '(a,i0,a,es12.4)', 'PASS ',cases,' binned MI cases; cumulative max scaled error ',maxerr
    previous = ncheck
    ! Affine invariance, extreme log tails, rank checks, and exact histogram edges.
    a = [-3.0_dp,-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,4.0_dp]
    b = [4.0_dp,1.0_dp,0.0_dp,0.5_dp,1.0_dp,5.0_dp]
    mi = mutualinfo_kde_fit(b,a)
    call ensure_info(mi)
    mi2 = mutualinfo_kde_fit(b*1.0e-150_dp,a*1.0e150_dp)
    call ensure_info(mi2)
    call check(mi2%local,mi%local,'scale invariance')
    mi2 = mutualinfo_kde_fit(b(6:1:-1)+100.0_dp,7.0_dp*a(6:1:-1)-13.0_dp)
    call ensure_info(mi2)
    call check(mi2%local,mi%local(6:1:-1),'permutation and affine invariance')
    call check([mutualinfo_kde(b,a)],[mi%normalized],'default normed MI')
    mi = mutualinfo_kde_2sample_fit(a,a)
    call ensure_info(mi)
    call check([mi%estimate,mi%normalized],[0.0_dp,0.0_dp],'identical sample KL')
    mi = mutualinfo_kde_2sample_fit(a,a,.true.)
    call ensure_info(mi)
    if (mi%estimate >= 0.0_dp .or. mi%normalized /= 0.0_dp) error stop 'negative raw KL'
    kde = gaussian_kde_fit(a)
    call ensure_kde(kde)
    tmp = kde%logpdf(reshape([100.0_dp],[1,1]))
    if (.not. ieee_is_finite(tmp(1)) .or. tmp(1) > -1000.0_dp) error stop 'extreme log tail'
    tmp = kde%pdf(reshape([100.0_dp],[1,1]))
    if (tmp(1) /= 0.0_dp) error stop 'ordinary tail underflow'
    kde2 = gaussian_kde_fit(a*1.0e-150_dp)
    call ensure_kde(kde2)
    call check(kde2%training_logpdf()+log(1.0e-150_dp),kde%training_logpdf(),'log density scaling')
    kde2 = gaussian_kde_fit(a,bw_method='cv_ml',cv_grid=[1.0_dp])
    call ensure_kde(kde2)
    call check([kde2%factor],[kde%factor],'single candidate')
    if (.not. kde2%cv_at_boundary) error stop 'single candidate boundary'
    kde2 = gaussian_kde_fit(a,bw_method='cv_ml',cv_grid=[1.0_dp,0.5_dp])
    if (kde2%status == 0) error stop 'unsorted grid'
    kde2 = gaussian_kde_fit(a,bw_multiplier=0.0_dp)
    if (kde2%status == 0) error stop 'zero bandwidth'
    kde2 = gaussian_kde_fit(a,bw_method='invalid')
    if (kde2%status == 0) error stop 'bad method'
    kde2 = gaussian_kde_fit(a,bw_method='scott',cv_grid=[1.0_dp])
    if (kde2%status == 0) error stop 'unused grid'
    kde2 = gaussian_kde_fit([1.0_dp,1.0_dp,1.0_dp])
    if (kde2%status == 0) error stop 'constant KDE'
    mi = mutualinfo_kde_fit(a,2.0_dp*a)
    if (mi%status == 0) error stop 'collinear paired KDE'
    if (.not. ieee_is_nan(mutualinfo_kde(a,b(:5)))) error stop 'mismatched lengths'
    tmp = kde%logpdf(reshape([1.0_dp],[1,1]),leave_out=[7])
    if (.not. ieee_is_nan(tmp(1))) error stop 'invalid omission'
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    kde2 = gaussian_kde_fit([1.0_dp,inf])
    if (kde2%status == 0) error stop 'infinite data'
    hist = mutualinfo_binned_fit(a,a,edges_x=[-inf,0.0_dp,4.0_dp],edges_y=[-3.0_dp,0.0_dp,inf])
    if (hist%status /= 0) error stop 'open edges'
    if (any(hist%xbins /= [1,1,1,2,2,2])) error stop 'rightmost closed edge'
    call check([hist%estimate],[log(2.0_dp)],'perfect binary association')
    hist = mutualinfo_binned_fit(a,a,edges_x=[-2.0_dp,4.0_dp])
    if (hist%status == 0) error stop 'missing observation outside edges'
    hist = mutualinfo_binned_fit(a,a,bins=0)
    if (hist%status == 0) error stop 'zero bins'
    hist = mutualinfo_binned_fit(a,a,bins=100000)
    if (hist%status == 0) error stop 'cell cap'
    hist = mutualinfo_binned_fit([2.0_dp],[1.0_dp])
    if (hist%status /= 0 .or. hist%estimate /= 0.0_dp) error stop 'single observation'
    hist = mutualinfo_binned_fit(a,a,bins=2)
    if (hist%status /= 0) error stop 'common bins'
    call check([mutualinfo_binned(a,a,2)],[hist%normalized],'common bins wrapper')
    print '(a,i0,a,i0,a,es12.4)', 'PASS ',ncheck,' scalar and integer comparisons, including ',ncheck-previous, &
        ' extra comparisons; max scaled error ',maxerr
contains
    function method_name(code) result(method)
        integer, intent(in) :: code
        character(16) :: method
        select case(code)
        case(1)
            method = 'scott'
        case(2)
            method = 'silverman'
        case(3)
            method = 'cv_ml'
        case default
            error stop 'unknown reference method'
        end select
    end function method_name

    subroutine ensure_kde(fit)
        type(gaussian_kde_results), intent(in) :: fit
        if (fit%status /= 0) then
            print *,i,fit%message
            error stop 'KDE fit'
        end if
    end subroutine ensure_kde

    subroutine ensure_info(fit)
        type(kde_information_results), intent(in) :: fit
        if (fit%status /= 0) then
            print *,i,fit%message
            error stop 'information fit'
        end if
    end subroutine ensure_info

    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(*), intent(in) :: label
        real(dp) :: err
        if (size(actual) /= size(expected)) error stop 'comparison shape'
        err = maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        if (.not. all(ieee_is_finite(actual)) .or. err > tol) then
            print *,i,label,err
            print *,'Actual:',actual
            print *,'Expected:',expected
            error stop 'reference comparison'
        end if
        maxerr = max(maxerr,err)
        ncheck = ncheck+size(actual)
    end subroutine check
end program test_mv_measures
