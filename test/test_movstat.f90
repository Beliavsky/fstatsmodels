program test_movstat
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : movmean, movmoment, movvar, movorder
    implicit none
    integer, parameter :: dp = real64
    character(8), parameter :: modes(3) = [character(8)::'lagged','centered','leading']
    character(512) :: path, arg
    integer :: unit, ncase, ic, n, w, mode, k, df, rank, i, j, checks, positions
    real(dp), allocatable :: x(:), ref(:,:), actual(:,:), xm(:,:), ym(:,:), z(:)
    real(dp) :: worst(4), err, denom, tol, floor_tol, high, start, finish
    real(dp), parameter :: small = nearest(0.0_dp,1.0_dp)
    ! Child invocations used by the verifier to check fail-fast validation.
    call get_command_argument(1,path)
    if (trim(path) == '--invalid') then
        call get_command_argument(2,arg)
        select case (trim(arg))
        case ('window')
            z = movmean([1.0_dp],0)
        case ('lag')
            z = movvar([1.0_dp],lag='wrong')
        case ('ddof')
            z = movvar([1.0_dp],ddof=3)
        case ('rank')
            z = movorder([1.0_dp],3)
        case ('name')
            z = movorder([1.0_dp],'bad')
        case ('power')
            z = movmoment([1.0_dp],-1)
        case ('nonfinite')
            z = movmean([ieee_value(0.0_dp,ieee_quiet_nan)])
        case ('overflow')
            z = movmoment([1.0e200_dp],2)
        case default
            error stop 'unknown invalid test'
        end select
        print *, z
        stop
    end if
    if (len_trim(path)==0) path='test/fixtures/movstat_reference.dat'
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    checks=0
    positions=0
    worst=0.0_dp
    do ic=1,ncase
        read(unit,*) n,w,mode,k,df,rank
        allocate(x(n),ref(n,4),actual(n,4))
        do i=1,n
            read(unit,*) x(i),ref(i,:)
        end do
        actual(:,1)=movmean(x,w,modes(mode))
        actual(:,2)=movmoment(x,k,w,modes(mode))
        actual(:,3)=movvar(x,w,modes(mode),df)
        actual(:,4)=movorder(x,rank,w,modes(mode))
        positions=positions+n
        do j=1,4
            do i=1,n
                if (.not.ieee_is_finite(actual(i,j))) then
                    print *, 'Nonfinite result case',ic,i,j,ref(i,j)
                    error stop 1
                end if
                if (j==4) then
                    if (actual(i,j)/=ref(i,j)) then
                        print *, 'Order mismatch case',ic,i,actual(i,j),ref(i,j)
                        error stop 2
                    end if
                else
                    denom=max(abs(ref(i,j)),tiny(1.0_dp))
                    err=abs(actual(i,j)-ref(i,j))/denom
                    ! Powers can differ by a few ulps depending on the order
                    ! of multiplication. For a cancelling moment, scale by
                    ! the absolute moment rather than the tiny residual.
                    if (j==2 .and. k>1) then
                        high=maxval(abs(x**k))
                        if (high>0.0_dp) then
                            denom=max(denom,high)
                            err=abs(actual(i,j)-ref(i,j))/denom
                        end if
                    end if
                    tol=3.0e-12_dp
                    floor_tol=16.0_dp*small
                    if (abs(actual(i,j)-ref(i,j))>tol*denom+floor_tol) then
                        print *, 'Reference mismatch case, i, stat:',ic,i,j
                        print *, 'n,w,mode,k,df,rank:',n,w,mode,k,df,rank
                        print *, 'actual, reference, scaled error:',actual(i,j),ref(i,j),err
                        error stop 3
                    end if
                    worst(j)=max(worst(j),err)
                end if
                checks=checks+1
            end do
        end do
        deallocate(x,ref,actual)
    end do
    close(unit)
    print '(a,i0,a,i0,a,i0)', 'PASS ',ncase,' reference cases, ',positions,' positions, ',checks
    print '(a,3es15.6)', 'Maximum scaled errors (mean, moment, variance): ',worst(1:3)

    ! Matrix overloads and defaults, even centered order, lower median.
    allocate(xm(7,3),ym(7,3))
    xm(:,1)=[1.0_dp,3.0_dp,2.0_dp,5.0_dp,9.0_dp,-1.0_dp,0.0_dp]
    xm(:,2)=3.0_dp*xm(:,1)+2.0_dp
    xm(:,3)=-xm(:,1)
    do i=1,3
        ym=movmean(xm,4,modes(i))
        do j=1,3
            if (any(ym(:,j)/=movmean(xm(:,j),4,modes(i)))) error stop 'matrix mean'
        end do
        ym=movmoment(xm,3,4,modes(i))
        do j=1,3
            if (any(ym(:,j)/=movmoment(xm(:,j),3,4,modes(i)))) error stop 'matrix moment'
        end do
        ym=movvar(xm,4,modes(i),ddof=1)
        do j=1,3
            if (any(ym(:,j)/=movvar(xm(:,j),4,modes(i),ddof=1))) error stop 'matrix variance'
        end do
        ym=movorder(xm,2,4,modes(i))
        do j=1,3
            if (any(ym(:,j)/=movorder(xm(:,j),2,4,modes(i)))) error stop 'matrix rank'
        end do
        if (any(movorder(xm,'min',4,modes(i))/=movorder(xm,0,4,modes(i)))) error stop 'minimum'
        if (any(movorder(xm,'max',4,modes(i))/=movorder(xm,3,4,modes(i)))) error stop 'maximum'
        if (any(movorder(xm,'median',4,modes(i))/=movorder(xm,1,4,modes(i)))) error stop 'even median'
    end do
    if (any(movorder(xm)/=movorder(xm,1))) error stop 'default median'
    if (any(movmean(xm)/=movmoment(xm,1))) error stop 'default mean'
    if (any(movmoment(xm,0)/=1.0_dp)) error stop 'zeroth moment'
    if (size(movmean([real(dp)::]))/=0) error stop 'empty mean'
    if (size(movvar([real(dp)::]))/=0) error stop 'empty variance'
    if (size(movorder([real(dp)::]))/=0) error stop 'empty order'
    if (size(movmoment(reshape([real(dp)::],[0,3]),2))/=0) error stop 'empty columns'
    if (size(movorder(reshape([real(dp)::],[3,0]),'max'))/=0) error stop 'zero columns'

    ! Extreme finite means and cancellation, plus variance that would overflow
    ! if M2 were formed before dividing by the number of observations.
    z=movmean([1.0e308_dp,1.0e308_dp,-1.0e308_dp,-1.0e308_dp],4,'lagged')
    if (z(1)/=1.0e308_dp .or. abs(z(4))>1.0e290_dp) error stop 'extreme sum'
    z=movmean([1.0e300_dp,1.0_dp,-1.0e300_dp],3,'lagged')
    if (abs(z(3)-1.0_dp/3.0_dp)>1.0e-15_dp) error stop 'compensated cancellation'
    z=movvar([0.0_dp,1.0e155_dp,0.0_dp],1000000,'centered')
    if (maxval(abs(z/9.99999e303_dp-1.0_dp))>2.0e-14_dp) error stop 'scaled variance'
    ! Verify no leakage from an outlier once it leaves the window.
    z=movvar([1.0e150_dp,2.0_dp,2.0_dp,2.0_dp,2.0_dp],3)
    if (any(z(4:)/=0.0_dp)) error stop 'outlier expired'

    ! Large windows and series: verify the incremental path, not a quadratic
    ! per-window sort/recalculation. The last full window is arithmetic.
    n=200000
    w=10001
    allocate(x(n))
    x=[(real(i,dp),i=1,n)]
    call cpu_time(start)
    z=movmean(x,w)
    if (maxval(abs(z(w:)-(x(w:)-real(w-1,dp)/2.0_dp)))>1.0e-9_dp) error stop 'large mean'
    z=movvar(x,w)
    if (maxval(abs(z(w:)/((real(w,dp)**2-1.0_dp)/12.0_dp)-1.0_dp))>2.0e-12_dp) error stop 'large var'
    z=movorder(x,'med',w)
    if (any(z(w:)/=x(w:)-(w-1)/2)) error stop 'large median'
    call cpu_time(finish)
    print '(a,i0,a,i0,a,f8.3,a)', 'PASS large series n=',n,', window=',w,', CPU ',finish-start,' s'
    print *, 'PASS matrix overloads, defaults, cancellation, extreme scales, huge windows and empty inputs'
end program test_movstat
