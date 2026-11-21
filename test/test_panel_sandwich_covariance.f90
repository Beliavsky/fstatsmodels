! SPDX-License-Identifier: MIT
program test_panel_sandwich_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : ols, wls, regression_results, sandwich_covariance_result, &
        cov_nw_panel, cov_nw_groupsum, cov_white_simple, cov_cluster
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: corrections(3)=[character(len=12) :: 'none','hac','cluster']
    integer :: unit, ios, ncases, n, k, ng, lag, ikernel, i, j, m, icase, ic, ig
    integer :: checks, cases_passed, max_span, jgroup
    integer, allocatable :: bounds(:,:), time(:), group(:), bad_bounds(:,:), bad_time(:)
    real(dp), allocatable :: x(:,:), y(:), expected(:,:,:)
    real(dp) :: max_error, err, scale
    character(len=12) :: kernel
    type(regression_results) :: fit, shuffled_fit, weighted
    type(sandwich_covariance_result) :: p, dk, failure, white, cluster

    open(newunit=unit,file='test/fixtures/panel_sandwich_reference.dat', &
        status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing panel sandwich reference fixture'
    read(unit,*,iostat=ios) ncases
    if (ios/=0 .or. ncases<=0) error stop 'Invalid case count'
    checks=0
    cases_passed=0
    max_error=0.0_dp
    do icase=1,ncases
        read(unit,*,iostat=ios) n,k,ng,lag,ikernel
        if (ios/=0 .or. n<3 .or. k<1 .or. ng<1) error stop 'Bad panel case header'
        allocate(x(n,k),y(n),time(n),group(n),bounds(2,ng),expected(k,k,6))
        do ig=1,ng
            read(unit,*,iostat=ios) bounds(1,ig),bounds(2,ig)
            if (ios/=0) error stop 'Bad panel group bounds'
            group(bounds(1,ig):bounds(2,ig))=ig
        end do
        do i=1,n
            read(unit,*,iostat=ios) y(i),x(i,:),time(i)
            if (ios/=0) error stop 'Bad panel observation'
        end do
        do m=1,6
            do i=1,k
                read(unit,*,iostat=ios) (expected(i,j,m),j=1,k)
                if (ios/=0) error stop 'Bad panel covariance reference'
            end do
        end do
        kernel='bartlett'
        if (ikernel==1) kernel='uniform'
        fit=ols(y,x)
        if (fit%status/=0) then
            print *, 'OLS fit failed at case ',icase,trim(fit%message)
            error stop 1
        end if
        do ic=1,3
            p=cov_nw_panel(fit,lag,bounds,kernel=trim(kernel),correction=trim(corrections(ic)))
            dk=cov_nw_groupsum(fit,lag,time,kernel=trim(kernel),correction=trim(corrections(ic)))
            call verify(p,expected(:,:,2*ic-1),2*ic-1)
            call verify(dk,expected(:,:,2*ic),2*ic)
            if (p%nlags/=lag .or. p%n_clusters/=ng) error stop 'Wrong panel metadata'
            if (dk%nlags/=lag .or. dk%n_periods/=maxval(time)-minval(time)+1) &
                error stop 'Wrong Driscoll-Kraay metadata'
            checks=checks+4
        end do
        if (icase==1) then
            ! Test default corrections, default kernels, 1-based bounds, and error handling.
            p=cov_nw_panel(fit,lag,bounds)
            call verify(p,expected(:,:,3),3)
            dk=cov_nw_groupsum(fit,lag,time)
            call verify(dk,expected(:,:,2),2)
            failure=cov_nw_panel(regression_results(),lag,bounds)
            call expect_failure(failure,'bad regression result')
            failure=cov_nw_panel(fit,-1,bounds)
            call expect_failure(failure,'negative panel nlags')
            failure=cov_nw_groupsum(fit,-1,time)
            call expect_failure(failure,'negative group-sum nlags')
            failure=cov_nw_panel(fit,0,bounds(1:1,:))
            call expect_failure(failure,'wrong bounds shape')
            failure=cov_nw_panel(fit,0,bounds(:,1:0))
            call expect_failure(failure,'zero groups')
            failure=cov_nw_panel(fit,0,bounds(:,1:ng-1))
            call expect_failure(failure,'incomplete bounds')
            bad_bounds=bounds
            bad_bounds(1,1)=2
            failure=cov_nw_panel(fit,0,bad_bounds)
            call expect_failure(failure,'bounds do not start at one')
            bad_bounds=bounds
            bad_bounds(1,2)=bad_bounds(1,2)+1
            failure=cov_nw_panel(fit,0,bad_bounds)
            call expect_failure(failure,'gap between groups')
            bad_bounds=bounds
            bad_bounds(1,2)=bad_bounds(1,2)-1
            failure=cov_nw_panel(fit,0,bad_bounds)
            call expect_failure(failure,'overlapping groups')
            max_span=maxval(bounds(2,:)-bounds(1,:)+1)
            failure=cov_nw_panel(fit,max_span,bounds)
            call expect_failure(failure,'no group with requested lags')
            failure=cov_nw_panel(fit,0,reshape([1,n],[2,1]),correction='cluster')
            call expect_failure(failure,'one group with cluster correction')
            failure=cov_nw_panel(fit,0,bounds,kernel='wrong')
            call expect_failure(failure,'unknown panel kernel')
            failure=cov_nw_panel(fit,0,bounds,correction='wrong')
            call expect_failure(failure,'unknown panel correction')
            failure=cov_nw_groupsum(fit,0,time(1:n-1))
            call expect_failure(failure,'mismatched time length')
            bad_time=time
            where(bad_time==1) bad_time=100
            failure=cov_nw_groupsum(fit,0,bad_time)
            call expect_failure(failure,'nonconsecutive time periods')
            failure=cov_nw_groupsum(fit,0,time,kernel='wrong')
            call expect_failure(failure,'unknown group-sum kernel')
            failure=cov_nw_groupsum(fit,0,time,correction='wrong')
            call expect_failure(failure,'unknown group-sum correction')
            failure=cov_nw_groupsum(fit,0,spread(10,1,n),correction='cluster')
            call expect_failure(failure,'single time period cluster correction')
            weighted=wls(y,x,weights=[(1.0_dp+real(j,dp)/real(n,dp),j=1,n)])
            if (weighted%status/=0) error stop 'Weighted OLS fixture failed'
            failure=cov_nw_panel(weighted,lag,bounds)
            call expect_failure(failure,'WLS panel covariance')
            failure=cov_nw_groupsum(weighted,lag,time)
            call expect_failure(failure,'WLS group-sum covariance')
        end if
        if (icase<=12) then
            failure=cov_nw_groupsum(fit,lag,time+2000,kernel=trim(kernel),correction='none')
            call verify(failure,expected(:,:,2),2)
            failure=cov_nw_groupsum(fit,lag,time-3000,kernel=trim(kernel),correction='none')
            call verify(failure,expected(:,:,2),2)
            shuffled_fit=ols(y(n:1:-1),x(n:1:-1,:))
            if (shuffled_fit%status/=0) error stop 'Shuffled OLS failed'
            failure=cov_nw_groupsum(shuffled_fit,lag,time(n:1:-1),kernel=trim(kernel),correction='none')
            call verify(failure,expected(:,:,2),2)
        end if
        if (lag==0) then
            white=cov_white_simple(fit,use_correction=.false.)
            if (white%status/=0) error stop 'White covariance failed'
            p=cov_nw_panel(fit,0,bounds,kernel=trim(kernel),correction='none')
            call compare(p%cov,white%cov,1)
            cluster=cov_cluster(fit,time,use_correction=.false.)
            if (cluster%status/=0) error stop 'Time-cluster covariance failed'
            dk=cov_nw_groupsum(fit,0,time,kernel=trim(kernel),correction='none')
            call compare(dk%cov,cluster%cov,2)
        end if
        if (ikernel==1 .and. lag==maxval(bounds(2,:)-bounds(1,:))) then
            cluster=cov_cluster(fit,group,use_correction=.false.)
            if (cluster%status/=0) error stop 'Within-panel cluster covariance failed'
            p=cov_nw_panel(fit,lag,bounds,kernel='uniform',correction='none')
            call compare(p%cov,cluster%cov,1)
        end if
        cases_passed=cases_passed+1
        deallocate(x,y,time,group,bounds,expected)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es12.4)', &
        'Panel sandwich covariance passed ',cases_passed,' reference cases, ',checks, &
        ' checks; maximum scaled discrepancy ',max_error
contains
    subroutine verify(out,reference,method)
        type(sandwich_covariance_result), intent(in) :: out !! Covariance result
        real(dp), intent(in) :: reference(:,:) !! Expected covariance
        integer, intent(in) :: method !! Label of comparison
        if (out%status/=0 .or. .not.allocated(out%cov)) then
            print *, 'Failed method ',method,' case ',icase,trim(out%message)
            error stop 1
        end if
        if (.not.all(ieee_is_finite(out%cov))) error stop 'Nonfinite covariance'
        if (maxval(abs(out%cov-transpose(out%cov)))>1.0e-11_dp) &
            error stop 'Asymmetric covariance'
        checks=checks+size(out%cov)
        call compare(out%cov,reference,method)
    end subroutine verify

    subroutine compare(actual,reference,method)
        real(dp), intent(in) :: actual(:,:) !! Computed covariance matrix
        real(dp), intent(in) :: reference(:,:) !! Expected covariance matrix
        integer, intent(in) :: method !! Label of comparison
        if (any(shape(actual)/=shape(reference))) error stop 'Invalid covariance dimensions'
        scale=max(1.0_dp,maxval(abs(reference)))
        err=maxval(abs(actual-reference))/scale
        max_error=max(max_error,err)
        checks=checks+size(actual)
        if (err>5.0e-10_dp) then
            print *, 'FAIL case ',icase,' method ',method,' discrepancy ',err
            print *, 'actual:',actual
            print *, 'expected:',reference
            error stop 1
        end if
    end subroutine compare

    subroutine expect_failure(out,reason)
        type(sandwich_covariance_result), intent(in) :: out !! Expected failed result
        character(len=*), intent(in) :: reason !! Validation being checked
        if (out%status==0) then
            print *, 'Unexpected success: ',reason
            error stop 1
        end if
        checks=checks+1
    end subroutine expect_failure
end program test_panel_sandwich_covariance
