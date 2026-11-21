program test_seasonal
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_seasonal, only : seasonal_decompose, stl_fit, stl_decompose, &
        seasonal_decomposition_results, seasonal_decomposition_results_2d
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: nan, err, emax_cl, emax_mat, emax_stl, emax_default
    real(dp), allocatable :: x(:), tr(:), sn(:), resid(:), weights(:), f(:)
    real(dp), allocatable :: xm(:,:), tm(:,:), sm(:,:), rm(:,:)
    integer :: u, nc, ic, n, p, m, ts, ext, mult, lf, &
        ns, nt, nl, sd, td, ld, sj, tj, lj, rob, ni, no, i
    integer :: passed, failures
    character(len=*), parameter :: folder='test/fixtures/'
    type(seasonal_decomposition_results) :: r
    type(seasonal_decomposition_results_2d) :: r2
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    emax_cl=0.0_dp
    emax_mat=0.0_dp
    emax_stl=0.0_dp
    emax_default=0.0_dp
    passed=0
    failures=0

    open(newunit=u,file=folder//'seasonal_classical.txt',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) n,p,mult,ts,ext,lf
        allocate(x(n),tr(n),sn(n),resid(n),f(lf))
        read(u,*) x
        if (lf>0) read(u,*) f
        read(u,*) tr
        read(u,*) sn
        read(u,*) resid
        if (lf>0) then
            r=seasonal_decompose(x,period=p,model=model_name(mult),filt=f, &
                two_sided=ts/=0,extrapolate_trend=ext)
        else
            r=seasonal_decompose(x,period=p,model=model_name(mult), &
                two_sided=ts/=0,extrapolate_trend=ext)
        end if
        if (r%status/=0) then
            print *, 'classical failed:',ic,trim(r%message)
            failures=failures+1
        else
            err=max(scaled_error(r%trend,tr),scaled_error(r%seasonal,sn), &
                scaled_error(r%resid,resid))
            emax_cl=max(emax_cl,err)
            if (err>2.0e-9_dp .or. r%period/=p) then
                print *, 'classical mismatch',ic,'error',err,'p',p,'extrap',ext
                failures=failures+1
            else
                passed=passed+1
            end if
        end if
        deallocate(x,tr,sn,resid,f)
    end do
    close(u)

    open(newunit=u,file=folder//'seasonal_matrix.txt',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) n,p,m,ts,ext,mult
        allocate(xm(n,m),tm(n,m),sm(n,m),rm(n,m))
        do i=1,n
            read(u,*) xm(i,:)
        end do
        do i=1,n
            read(u,*) tm(i,:)
        end do
        do i=1,n
            read(u,*) sm(i,:)
        end do
        do i=1,n
            read(u,*) rm(i,:)
        end do
        r2=seasonal_decompose(xm,period=p,model=model_name(mult), &
            two_sided=ts/=0,extrapolate_trend=ext)
        if (r2%status/=0) then
            print *, 'classical matrix status failed',ic,trim(r2%message)
            failures=failures+1
        else
            err=max(scaled_error2(r2%trend,tm),scaled_error2(r2%seasonal,sm), &
                    scaled_error2(r2%resid,rm))
            emax_mat=max(emax_mat,err)
            if (err>2.0e-9_dp .or. r2%period/=p) then
                print *, 'classical matrix mismatch',ic,err
                failures=failures+1
            else
                passed=passed+1
            end if
        end if
        deallocate(xm,tm,sm,rm)
    end do
    close(u)

    open(newunit=u,file=folder//'seasonal_stl.txt',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) n,p,ns,nt,nl,sd,td,ld,sj,tj,lj,rob,ni,no
        allocate(x(n),tr(n),sn(n),resid(n),weights(n))
        read(u,*) x
        read(u,*) tr
        read(u,*) sn
        read(u,*) resid
        read(u,*) weights
        r=stl_decompose(x,period=p,seasonal=ns,trend=nt,low_pass=nl, &
            seasonal_deg=sd,trend_deg=td,low_pass_deg=ld, &
            seasonal_jump=sj,trend_jump=tj,low_pass_jump=lj, &
            robust=rob/=0,inner_iter=ni,outer_iter=no)
        if (r%status/=0) then
            print *, 'STL failed:',ic,trim(r%message)
            failures=failures+1
        else
            err=max(scaled_error(r%trend,tr),scaled_error(r%seasonal,sn), &
                    scaled_error(r%resid,resid))
            ! Robust weights of machine-precision residuals are not stable:
            ! the MAD and all residuals are within floating-point roundoff.
            if (maxval(abs(resid))>1.0e-10_dp) then
                err=max(err,scaled_error(r%robust_weights,weights))
            end if
            emax_stl=max(emax_stl,err)
            if (err>2.0e-8_dp .or. r%period/=p) then
                print *, 'STL mismatch',ic,'error',err,'period',p,'robust',rob
                failures=failures+1
            else
                passed=passed+1
            end if
        end if
        deallocate(x,tr,sn,resid,weights)
    end do
    close(u)

    open(newunit=u,file=folder//'seasonal_default.txt',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) n,p,rob
        allocate(x(n),tr(n),sn(n),resid(n),weights(n))
        read(u,*) x
        read(u,*) tr
        read(u,*) sn
        read(u,*) resid
        read(u,*) weights
        r=stl_fit(x,period=p,robust=rob/=0)
        if (r%status/=0) then
            print *, 'STL default failed:',ic,trim(r%message)
            failures=failures+1
        else
            err=max(scaled_error(r%trend,tr),scaled_error(r%seasonal,sn), &
                    scaled_error(r%resid,resid))
            if (maxval(abs(resid))>1.0e-10_dp) then
                err=max(err,scaled_error(r%robust_weights,weights))
            end if
            emax_default=max(emax_default,err)
            if (err>2.0e-8_dp .or. r%period/=p) then
                print *, 'STL default mismatch',ic,'error',err
                failures=failures+1
            else
                passed=passed+1
            end if
        end if
        deallocate(x,tr,sn,resid,weights)
    end do
    close(u)

    ! Invalid inputs, absent values, multiplicative restrictions and sizes.
    r=seasonal_decompose([1.0_dp,2.0_dp,3.0_dp],period=2)
    if (r%status==0) failures=failures+1
    r=seasonal_decompose([1.0_dp,2.0_dp,3.0_dp,4.0_dp],period=2,model='multiplicative')
    if (r%status/=0) failures=failures+1
    r=seasonal_decompose([1.0_dp,-2.0_dp,3.0_dp,4.0_dp],period=2,model='multiplicative')
    if (r%status==0) failures=failures+1
    r=seasonal_decompose([1.0_dp,2.0_dp,nan,4.0_dp],period=2)
    if (r%status==0) failures=failures+1
    r=seasonal_decompose([1.0_dp,2.0_dp,3.0_dp,4.0_dp],period=2,extrapolate_trend=-2)
    if (r%status==0) failures=failures+1
    r=stl_fit([1.0_dp,2.0_dp,3.0_dp],period=1)
    if (r%status==0) failures=failures+1
    r=stl_fit([1.0_dp,2.0_dp,nan,4.0_dp],period=2)
    if (r%status==0) failures=failures+1
    r=stl_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp],period=2,seasonal=4)
    if (r%status==0) failures=failures+1
    r=stl_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp],period=2,trend=3,low_pass=3,trend_jump=0)
    if (r%status==0) failures=failures+1
    print '(a,i0)', 'Seasonal reference cases passed: ',passed
    print '(a,es14.6)', 'Classical max scaled error: ',emax_cl
    print '(a,es14.6)', 'Classical multivariate max scaled error: ',emax_mat
    print '(a,es14.6)', 'STL max scaled error: ',emax_stl
    print '(a,es14.6)', 'STL default max scaled error: ',emax_default
    if (failures>0) then
        print *, 'FAILED with ',failures,' cases'
        error stop 'seasonal tests failed'
    end if
    print *, 'PASSED seasonal decomposition and STL'
contains
    function model_name(m) result(name)
        integer, intent(in) :: m
        character(len=14) :: name
        name='additive'
        if (m/=0) name='multiplicative'
    end function model_name
    function scaled_error(a,b) result(err)
        real(dp), intent(in) :: a(:),b(:)
        real(dp) :: err
        integer :: j
        err=0.0_dp
        if (size(a)/=size(b)) then
            err=huge(err)
            return
        end if
        do j=1,size(a)
            if (ieee_is_nan(b(j))) then
                if (.not. ieee_is_nan(a(j))) err=huge(err)
            else if (.not. ieee_is_nan(a(j))) then
                err=max(err,abs(a(j)-b(j))/(1.0_dp+abs(b(j))))
            else
                err=huge(err)
            end if
        end do
    end function scaled_error
    function scaled_error2(a,b) result(err)
        real(dp), intent(in) :: a(:,:),b(:,:)
        real(dp) :: err
        integer :: j
        err=huge(err)
        if (any(shape(a)/=shape(b))) return
        err=0.0_dp
        do j=1,size(a,2)
            err=max(err,scaled_error(a(:,j),b(:,j)))
        end do
    end function scaled_error2
end program test_seasonal
