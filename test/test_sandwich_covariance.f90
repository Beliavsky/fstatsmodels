! SPDX-License-Identifier: MIT
program test_sandwich_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, wls, regression_results, &
        cov_white_simple, cov_hac, cov_cluster, cov_cluster_2groups, &
        sandwich_covariance_result, two_way_cluster_covariance_result
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, ncases, n, k, lag, ikernel, icorrect, i, j, m, icase
    integer :: checks, ngood
    integer, allocatable :: group1(:),group2(:)
    real(dp), allocatable :: x(:,:), y(:), expected(:,:,:)
    real(dp) :: max_error, err, reference_scale
    character(len=16) :: kernel
    character(len=64), parameter :: names(6)=[character(len=64) :: &
        'cov_white_simple', 'cov_hac', 'cov_hac_auto', &
        'cov_cluster_1', 'cov_cluster_2', 'cov_cluster_2groups']
    type(regression_results) :: fit, weighted
    type(sandwich_covariance_result) :: one, two, white, hac, hac_auto, failure
    type(two_way_cluster_covariance_result) :: both, double_cluster

    open(newunit=unit,file='test/fixtures/sandwich_covariance_reference.dat', &
        status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing sandwich covariance reference fixture'
    read(unit,*,iostat=ios) ncases
    if (ios/=0 .or. ncases<=0) error stop 'Invalid reference case count'
    max_error=0.0_dp
    checks=0
    ngood=0
    do icase=1,ncases
        read(unit,*,iostat=ios) n,k,lag,ikernel,icorrect
        if (ios/=0 .or. n<3 .or. k<1) error stop 'Bad reference case header'
        allocate(x(n,k),y(n),group1(n),group2(n),expected(k,k,6))
        do i=1,n
            read(unit,*,iostat=ios) y(i),x(i,:),group1(i),group2(i)
            if (ios/=0) error stop 'Bad reference observation'
        end do
        do m=1,6
            do i=1,k
                read(unit,*,iostat=ios) (expected(i,j,m),j=1,k)
                if (ios/=0) error stop 'Bad reference covariance'
            end do
        end do
        kernel='bartlett'
        if (ikernel==1) kernel='uniform'
        fit=ols(y,x)
        if (fit%status/=0) then
            print *, 'OLS fit failed', icase, trim(fit%message)
            error stop 1
        end if
        white=cov_white_simple(fit,use_correction=icorrect==1)
        hac=cov_hac(fit,nlags=lag,kernel=trim(kernel),use_correction=icorrect==1)
        hac_auto=cov_hac(fit,use_correction=icorrect==1)
        one=cov_cluster(fit,group1,use_correction=icorrect==1)
        two=cov_cluster(fit,group2,use_correction=icorrect==1)
        both=cov_cluster_2groups(fit,group1,group2,use_correction=icorrect==1)
        if (white%status/=0 .or. hac%status/=0 .or. hac_auto%status/=0 .or. &
            one%status/=0 .or. two%status/=0 .or. both%status/=0) then
            print *, 'Unexpected covariance failure at case',icase
            print *, trim(white%message),trim(hac%message),trim(hac_auto%message)
            print *, trim(one%message),trim(two%message),trim(both%message)
            error stop 1
        end if
        call compare(white%cov,expected(:,:,1),1)
        call compare(hac%cov,expected(:,:,2),2)
        call compare(hac_auto%cov,expected(:,:,3),3)
        call compare(one%cov,expected(:,:,4),4)
        call compare(two%cov,expected(:,:,5),5)
        call compare(both%cov,expected(:,:,6),6)
        call compare(both%cov,both%cov_group1+both%cov_group2-both%cov_intersection,6)
        if (both%n_group1/=one%n_clusters .or. both%n_group2/=two%n_clusters) &
            error stop 'Cluster count differs from individual estimates'
        checks=checks+2
        if (icase==1) then
            ! Basic validation: failed fit, bad sizes, constant groups, kernels, and WLS.
            failure=cov_cluster(regression_results(),group1)
            if (failure%status==0) error stop 'Invalid regression was accepted'
            failure=cov_cluster(fit,group1(:n-1))
            if (failure%status==0) error stop 'Invalid group length was accepted'
            failure=cov_cluster(fit,spread(1,1,n))
            if (failure%status==0) error stop 'Single cluster was accepted'
            failure=cov_hac(fit,nlags=-1)
            if (failure%status==0) error stop 'Negative HAC lags were accepted'
            failure=cov_hac(fit,kernel='not-a-kernel')
            if (failure%status==0) error stop 'Unknown kernel was accepted'
            double_cluster=cov_cluster_2groups(fit,group1,group2(:n-1))
            if (double_cluster%status==0) error stop 'Mismatched pair lengths accepted'
            weighted=wls(y,x,weights=[(1.0_dp+real(j,dp)/real(n,dp),j=1,n)])
            if (weighted%status/=0) error stop 'Failed validation WLS fit'
            failure=cov_cluster(weighted,group1)
            if (failure%status==0) error stop 'Weighted regression was accepted'
            checks=checks+7
        end if
        if (icase==2) then
            ! Group labels may be sparse, negative, and do not need sorting.
            failure=cov_cluster(fit,10007*group1-300000,use_correction=icorrect==1)
            if (failure%status/=0) error stop 'Negative/sparse groups were rejected'
            call compare(failure%cov,one%cov,4)
            double_cluster=cov_cluster_2groups(fit,10007*group1-300000, &
                103*group2+200000,use_correction=icorrect==1)
            if (double_cluster%status/=0) error stop 'Negative/sparse pairs were rejected'
            call compare(double_cluster%cov,both%cov,6)
        end if
        if (icase<=6) then
            failure=cov_hac(fit,nlags=0,use_correction=icorrect==1)
            call compare(failure%cov,white%cov,2)
            double_cluster=cov_cluster_2groups(fit,group1,group1,use_correction=icorrect==1)
            call compare(double_cluster%cov,one%cov,6)
        end if
        ngood=ngood+1
        deallocate(x,y,group1,group2,expected)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es12.4)','Sandwich covariance passed ',ngood, &
        ' reference cases, ',checks,' checks; maximum scaled discrepancy ',max_error
contains
    subroutine compare(actual,reference,method)
        real(dp), intent(in) :: actual(:,:) !! Fortran covariance matrix
        real(dp), intent(in) :: reference(:,:) !! Statsmodels reference
        integer, intent(in) :: method !! Label identifying test
        if (any(shape(actual)/=shape(reference))) error stop 'Invalid covariance shape'
        reference_scale=max(1.0_dp,maxval(abs(reference)))
        err=maxval(abs(actual-reference))/reference_scale
        max_error=max(max_error,err)
        checks=checks+size(actual)
        if (err>5.0e-10_dp) then
            print *, 'FAIL case',icase,'method',trim(names(method)),'scaled error',err
            print *, 'Actual:',actual
            print *, 'Reference:',reference
            error stop 1
        end if
    end subroutine compare
end program test_sandwich_covariance
