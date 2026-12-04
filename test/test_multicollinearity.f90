! SPDX-License-Identifier: MIT
program test_multicollinearity
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_multicollinearity, only : vif, vif_ridge, collinear_index, multicol_success, multicol_invalid
    implicit none
    integer, parameter :: dp = real64
    integer :: u, nc, ns, np, ic, n, k, mode, i, j, info, nr, nk, checks
    real(dp) :: tol, worst, worst_well, nan, xsmall(4,2), xmoment(2,2)
    real(dp), allocatable :: x(:,:), expected(:,:), ridge(:,:), ordinary(:), pen(:)
    integer, allocatable :: rem(:), keep(:), refrem(:), refkeep(:)
    logical :: moment

    checks = 0
    worst = 0.0_dp
    worst_well = 0.0_dp
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=u,file='test/fixtures/multicollinearity_reference.txt',status='old',action='read')
    read(u,*) nc,ns,np
    allocate(pen(np))
    read(u,*) pen
    do ic = 1,nc
        read(u,*) n,k,mode,tol
        moment = mode == 1
        allocate(x(n,k),expected(np,k))
        do i = 1,n
            read(u,*) x(i,:)
        end do
        do i = 1,np
            read(u,*) expected(i,:)
        end do
        ordinary = vif(x,is_moment=moment,has_constant='skip',status=info)
        call require(info == multicol_success,'VIF status')
        ridge = vif_ridge(x,pen,is_moment=moment,has_constant='skip',status=info)
        call require(info == multicol_success,'ridge status')
        do j = 1,k
            call compare(ordinary(j),expected(1,j),tol)
            do i = 1,np
                call compare(ridge(i,j),expected(i,j),tol)
            end do
            if (ieee_is_finite(ordinary(j))) call require(ordinary(j)==ridge(1,j),'zero ridge equals VIF')
        end do
        deallocate(x,expected)
    end do
    do ic = 1,ns
        read(u,*) n,k,tol,nr,nk
        allocate(x(n,k),refrem(nr),refkeep(nk))
        do i = 1,n
            read(u,*) x(i,:)
        end do
        if (nr>0) read(u,*) refrem
        if (nk>0) read(u,*) refkeep
        call collinear_index(x,rem,keep,tol=tol,status=info)
        call require(info == multicol_success,'column selection status')
        call require(size(rem)==nr .and. size(keep)==nk,'column selection counts')
        call require(all(rem==refrem),'removed column indices')
        call require(all(keep==refkeep),'retained column indices')
        deallocate(x,refrem,refkeep)
    end do
    close(u)

    xsmall(:,1) = [1.0_dp,-1.0_dp,1.0_dp,-1.0_dp]
    xsmall(:,2) = [1.0_dp,1.0_dp,-1.0_dp,-1.0_dp]
    ordinary = vif(xsmall,status=info)
    call require(info==multicol_success .and. all(ordinary==1.0_dp),'orthogonal data')
    ridge = vif_ridge(xsmall,[1.0e150_dp],status=info)
    call require(info==multicol_success,'huge ridge status')
    call require(maxval(abs(ridge*1.0e300_dp-1.0_dp))<1.0e-14_dp,'huge ridge positive tail')
    xsmall(:,2) = xsmall(:,1)
    ridge = vif_ridge(xsmall,[0.0_dp,1.0e-200_dp],status=info)
    call require(info==multicol_success,'tiny ridge status')
    call require(all(.not. ieee_is_finite(ridge(1,:))) .and. .not. any(ieee_is_nan(ridge(1,:))), &
        'singular ordinary VIF')
    call require(maxval(abs(ridge(2,:)-0.25_dp))<1.0e-14_dp,'tiny positive ridge on numerical null space')
    xsmall(:,2) = 1.0_dp
    ordinary = vif(xsmall,status=info)
    call require(info==multicol_invalid .and. all(ieee_is_nan(ordinary)),'constant raise')
    ordinary = vif(xsmall,has_constant='skip',status=info)
    call require(info==multicol_success .and. ordinary(1)==1.0_dp .and. ieee_is_nan(ordinary(2)),'skip constant')
    ordinary = vif(xsmall,has_constant='unknown',status=info)
    call require(info==multicol_invalid,'unknown constant option')
    ridge = vif_ridge(xsmall,[-1.0_dp],has_constant='skip',status=info)
    call require(info==multicol_invalid .and. all(ieee_is_nan(ridge)),'negative penalty')
    ridge = vif_ridge(xsmall,[nan],has_constant='skip',status=info)
    call require(info==multicol_invalid,'nonfinite penalty')
    ordinary = vif(xsmall,is_moment=.true.,status=info)
    call require(info==multicol_invalid,'nonsquare moment')
    xmoment = reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp],[2,2])
    ordinary = vif(xmoment,is_moment=.true.,status=info)
    call require(info==multicol_invalid,'indefinite moment')
    xmoment = reshape([1.0_dp,0.2_dp,0.8_dp,1.0_dp],[2,2])
    ordinary = vif(xmoment,is_moment=.true.,status=info)
    call require(info==multicol_invalid,'asymmetric moment')
    xmoment = reshape([0.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2])
    ordinary = vif(xmoment,is_moment=.true.,has_constant='skip',status=info)
    call require(info==multicol_invalid,'invalid zero diagonal')
    xmoment = reshape([-1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2])
    ordinary = vif(xmoment,is_moment=.true.,status=info)
    call require(info==multicol_invalid,'negative variance')
    xsmall(1,1) = nan
    ordinary = vif(xsmall,status=info)
    call require(info==multicol_invalid,'nonfinite data')
    call collinear_index(xsmall,rem,keep,status=info)
    call require(info==multicol_invalid .and. size(rem)==0 .and. size(keep)==0,'nonfinite column selection')
    call collinear_index(xmoment,rem,keep,tol=-1.0_dp,status=info)
    call require(info==multicol_invalid,'negative selection tolerance')
    call collinear_index(xmoment,rem,keep,tol=nan,status=info)
    call require(info==multicol_invalid,'NaN selection tolerance')

    ! Large orthogonal design, including an independent constant and duplicate.
    n = 100000
    allocate(x(n,4))
    do i = 1,n
        x(i,1) = real(2*mod(i,2)-1,dp)*1.0e200_dp
        x(i,2) = real(2*mod(i/2,2)-1,dp)*1.0e-200_dp
    end do
    x(:,3) = x(:,1)
    x(:,4) = 1.0_dp
    ordinary = vif(x,has_constant='skip',status=info)
    call require(info==multicol_success,'large VIF status')
    call require(abs(ordinary(2)-1.0_dp)<1.0e-14_dp,'independent large-sample VIF')
    call require(.not. ieee_is_finite(ordinary(1)) .and. .not. ieee_is_nan(ordinary(1)), 'large duplicate VIF')
    call require(.not. ieee_is_finite(ordinary(3)) .and. .not. ieee_is_nan(ordinary(3)), 'large duplicate VIF 2')
    call require(ieee_is_nan(ordinary(4)),'large constant VIF')
    call collinear_index(x,rem,keep,status=info)
    call require(info==multicol_success .and. size(rem)==1 .and. size(keep)==3,'large sample selection sizes')
    call require(all(rem==[3]) .and. all(keep==[1,2,4]),'large sample selection')
    deallocate(x)
    print '(a,i0,a,i0,a,i0)', 'PASS: ',nc,' VIF datasets, ',ns,' column-selection datasets, checks=',checks
    print '(a,es14.6,a,es14.6)', 'Maximum scaled error: ',worst,', well conditioned: ',worst_well
contains
    subroutine require(ok,msg)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: msg
        checks = checks+1
        if (.not. ok) then
            print *, 'FAIL: ',msg,' case=',ic
            error stop 1
        end if
    end subroutine require
    subroutine compare(got,want,threshold)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        real(dp), intent(in) :: threshold
        real(dp) :: err
        if (ieee_is_nan(want)) then
            call require(ieee_is_nan(got),'expected NaN')
        else if (.not. ieee_is_finite(want)) then
            call require(.not. ieee_is_nan(got) .and. .not. ieee_is_finite(got) .and. got>0.0_dp,'expected positive infinity')
        else
            call require(ieee_is_finite(got),'expected finite')
            err = abs(got-want)/max(1.0_dp,abs(want))
            worst = max(worst,err)
            if (threshold<1.0e-8_dp) worst_well = max(worst_well,err)
            if (err>threshold) print *, 'got/want/error/tolerance',got,want,err,threshold
            call require(err<=threshold,'numerical discrepancy')
        end if
    end subroutine compare
end program test_multicollinearity
