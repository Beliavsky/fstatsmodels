program test_mstl
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use statsmodels_mstl, only: mstl_fit, mstl_decompose, mstl_results
    implicit none
    integer, parameter :: dp=real64
    integer :: worstcase
    real(dp) :: maxlamerror
    integer :: unit, count, ic, n, m, winflag, iterate, mode, custom, tr, lp, &
        sd, td, ld, rob, sj, tj, lj, ni, no, used, effective, errors, passed, i
    integer, allocatable :: periods(:), windows(:), ref_periods(:), ref_windows(:)
    real(dp), allocatable :: x(:), observed(:), trend(:), resid(:), weights(:), seasons(:,:)
    real(dp) :: lam, ref_lam, err, maxerr, tolerance
    type(mstl_results) :: actual
    character(len=*),parameter :: folder='test/fixtures/mstl_reference.txt'
    errors=0
    passed=0
    maxerr=0.0_dp
    maxlamerror=0.0_dp
    worstcase=0
    open(newunit=unit,file=folder,status='old',action='read')
    read(unit,*) count
    do ic=1,count
        read(unit,*) n,m,winflag,iterate,mode,custom,tr,lp,sd,td,ld,rob,sj,tj,lj,ni,no
        read(unit,*) lam
        allocate(periods(m),windows(m))
        read(unit,*) periods
        if (winflag==1) read(unit,*) windows
        read(unit,*) used,effective,ref_lam
        allocate(ref_periods(used),ref_windows(used))
        read(unit,*) ref_periods
        read(unit,*) ref_windows
        allocate(x(n),observed(n),trend(n),resid(n),weights(n),seasons(n,used))
        read(unit,*) x
        read(unit,*) observed
        read(unit,*) trend
        read(unit,*) resid
        read(unit,*) weights
        do i=1,used
            read(unit,*) seasons(:,i)
        end do
        if (winflag==1) then
            actual=run_case(x,periods,iterate,mode,custom,lam,tr,lp,sd,td,ld,rob,sj,tj,lj,ni,no,windows)
        else
            actual=run_case(x,periods,iterate,mode,custom,lam,tr,lp,sd,td,ld,rob,sj,tj,lj,ni,no)
        end if
        if (actual%status/=0) then
            print *, 'MSTL error',ic,trim(actual%message)
            errors=errors+1
        else
            err=max(scaled_error(actual%observed,observed), &
                    scaled_error(actual%trend,trend),scaled_error(actual%resid,resid), &
                    matrix_error(actual%seasonal,seasons))
            if (maxval(abs(resid))>1.0e-10_dp) then
                err=max(err,scaled_error(actual%robust_weights,weights))
            end if
            if (err>maxerr) worstcase=ic
            maxerr=max(maxerr,err)
            if (mode==2) maxlamerror=max(maxlamerror,abs(actual%boxcox_lambda-ref_lam))
            tolerance=2.0e-8_dp
            if (mode==2) tolerance=2.0e-5_dp
            if (err>tolerance .or. any(actual%periods/=ref_periods) .or. &
                any(actual%windows/=ref_windows) .or. actual%iterations/=effective .or. &
                (mode/=0 .neqv. actual%boxcox_applied) .or. &
                (mode/=0 .and. abs(actual%boxcox_lambda-ref_lam)>2.0e-5_dp)) then
                print *, 'MSTL mismatch',ic,'err=',err, 'lambda=',actual%boxcox_lambda, &
                    'ref=',ref_lam, 'periods=',actual%periods, &
                    'trend err=',scaled_error(actual%trend,trend), &
                    'seasonal err=',matrix_error(actual%seasonal,seasons), &
                    'weights err=',scaled_error(actual%robust_weights,weights), &
                    'max ref resid=',maxval(abs(resid))
                errors=errors+1
            else
                passed=passed+1
            end if
        end if
        deallocate(periods,windows,ref_periods,ref_windows,x,observed,trend,resid,weights,seasons)
    end do
    close(unit)
    call validation_cases(errors)
    print *, 'MSTL reference cases passed',passed,'of',count
    print *, 'MSTL maximum scaled difference',maxerr,'case',worstcase,'max lambda diff',maxlamerror
    if (errors/=0) then
        print *, 'MSTL errors:',errors
        error stop 'MSTL tests failed'
    end if
    print *, 'MSTL reference and input validation tests PASSED'
contains
    function run_case(x,periods,iterate,mode,custom,lam,tr,lp,sd,td,ld,rob,sj,tj,lj,ni,no,windows) result(r)
        real(dp), intent(in) :: x(:)     !! observations
        integer, intent(in) :: periods(:) !! given periods
        integer, intent(in) :: iterate   !! requested MSTL passes
        integer, intent(in) :: mode      !! 0: raw, 1: fixed Box-Cox, 2: MLE
        integer, intent(in) :: custom    !! 1 if custom STL kwargs
        real(dp), intent(in) :: lam      !! fixed Box-Cox lambda
        integer, intent(in) :: tr       !! STL trend window (custom)
        integer, intent(in) :: lp       !! STL low pass window (custom)
        integer, intent(in) :: sd       !! STL seasonal degree (custom)
        integer, intent(in) :: td       !! STL trend degree (custom)
        integer, intent(in) :: ld       !! STL low pass degree (custom)
        integer, intent(in) :: rob      !! enable robustness
        integer, intent(in) :: sj       !! STL seasonal jump
        integer, intent(in) :: tj       !! STL trend jump
        integer, intent(in) :: lj       !! STL low pass jump
        integer, intent(in) :: ni       !! STL inner iterations
        integer, intent(in) :: no       !! STL outer iterations
        integer, intent(in), optional :: windows(:) !! supplied smoothing windows
        type(mstl_results) :: r
        if (custom==0) then
            select case (mode)
            case (0)
                r=mstl_fit(x,periods,windows=windows,iterate=iterate,robust=rob/=0)
            case (1)
                r=mstl_fit(x,periods,windows=windows,iterate=iterate,lmbda=lam,robust=rob/=0)
            case (2)
                r=mstl_fit(x,periods,windows=windows,iterate=iterate,auto_lmbda=.true.,robust=rob/=0)
            end select
        else
            select case (mode)
            case (0)
                r=mstl_decompose(x,periods,windows=windows,iterate=iterate,robust=rob/=0, &
                    trend=tr,low_pass=lp,seasonal_deg=sd,trend_deg=td,low_pass_deg=ld, &
                    seasonal_jump=sj,trend_jump=tj,low_pass_jump=lj,inner_iter=ni,outer_iter=no)
            case (1)
                r=mstl_decompose(x,periods,windows=windows,iterate=iterate,lmbda=lam,robust=rob/=0, &
                    trend=tr,low_pass=lp,seasonal_deg=sd,trend_deg=td,low_pass_deg=ld, &
                    seasonal_jump=sj,trend_jump=tj,low_pass_jump=lj,inner_iter=ni,outer_iter=no)
            case (2)
                r=mstl_decompose(x,periods,windows=windows,iterate=iterate,auto_lmbda=.true.,robust=rob/=0, &
                    trend=tr,low_pass=lp,seasonal_deg=sd,trend_deg=td,low_pass_deg=ld, &
                    seasonal_jump=sj,trend_jump=tj,low_pass_jump=lj,inner_iter=ni,outer_iter=no)
            end select
        end if
    end function run_case

    function scaled_error(a,b) result(e)
        real(dp), intent(in) :: a(:) !! actual
        real(dp), intent(in) :: b(:) !! reference
        real(dp) :: e
        if (size(a)/=size(b)) then
            e=huge(e)
        else
            e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        end if
    end function scaled_error

    function matrix_error(a,b) result(e)
        real(dp), intent(in) :: a(:,:) !! actual seasons
        real(dp), intent(in) :: b(:,:) !! reference seasons
        real(dp) :: e
        if (any(shape(a)/=shape(b))) then
            e=huge(e)
        else
            e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        end if
    end function matrix_error

    subroutine validation_cases(failed)
        integer, intent(inout) :: failed !! number of failed checks
        real(dp) :: testx(72), nan
        integer :: j
        type(mstl_results) :: r
        testx=[(8.0_dp + sin(2.0_dp*acos(-1.0_dp)*real(j,dp)/7.0_dp),j=1,72)]
        r=mstl_fit(testx,periods=[7,12],windows=[7])
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx,periods=[7,12],windows=[6,7])
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx,periods=[1,7])
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx,periods=[7],iterate=0)
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx,periods=[36])
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx,periods=[7],auto_lmbda=.true.,lmbda=0.4_dp)
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx*0.0_dp+8.0_dp,periods=[7],auto_lmbda=.true.)
        if (r%status==0) failed=failed+1
        r=mstl_fit(testx-10.0_dp,periods=[7],lmbda=0.5_dp)
        if (r%status==0) failed=failed+1
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        testx(11)=nan
        r=mstl_fit(testx,periods=[7])
        if (r%status==0) failed=failed+1
        testx(11)=8.0_dp
        r=mstl_fit(testx,periods=[7],iterate=3,lmbda=0.0_dp)
        if (r%status/=0) then
            failed=failed+1
        else
            if (r%iterations/=1) failed=failed+1
            if (maxval(abs(r%observed-log(testx)))>1.0e-12_dp) failed=failed+1
        end if
        r=mstl_fit(testx,periods=[12,7],windows=[9,7])
        if (r%status/=0) then
            failed=failed+1
        else
            if (any(r%periods/=[7,12])) failed=failed+1
            if (any(r%windows/=[7,9])) failed=failed+1
        end if
    end subroutine validation_cases
end program test_mstl
