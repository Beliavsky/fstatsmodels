! SPDX-License-Identifier: MIT
! Compare all five Fortran covariance tests with statsmodels 0.14.6 fixtures.
program test_multivariate_cov
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_multivariate_cov, only : covariance_test_results, &
        test_cov_oneway, test_cov_spherical, test_cov_diagonal, &
        test_cov_blockdiagonal, test_cov
    implicit none
    integer, parameter :: dp=real64
    integer :: u, i, j, k, kind, p, m, n, nc, checks
    integer, allocatable :: sizes(:)
    real(dp), allocatable :: cov(:,:,:)
    real(dp) :: expected(11), measured(11), error, max_error
    type(covariance_test_results) :: res,second
    character(len=1024) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename) == 0) &
        filename='test/fixtures/multivariate_cov_statsmodels_reference.dat'
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) nc
    max_error=0.0_dp
    checks=0
    do k=1,nc
        read(u,*) kind,p,m,n
        if (allocated(sizes)) deallocate(sizes)
        allocate(sizes(m))
        sizes=0
        if (kind==1 .or. kind==4) read(u,*) sizes
        if (allocated(cov)) deallocate(cov)
        allocate(cov(p,p,max(2,m)))
        cov=0.0_dp
        do j=1,merge(m,1,kind==1)
            do i=1,p
                read(u,*) cov(i,:,j)
            end do
        end do
        if (kind==5) then
            do i=1,p
                read(u,*) cov(i,:,2)
            end do
        end if
        read(u,*) expected
        select case(kind)
        case(1)
            res=test_cov_oneway(cov(:,:,1:m),sizes)
        case(2)
            res=test_cov_spherical(cov(:,:,1),n)
        case(3)
            res=test_cov_diagonal(cov(:,:,1),n)
        case(4)
            res=test_cov_blockdiagonal(cov(:,:,1),n,sizes)
        case(5)
            res=test_cov(cov(:,:,1),n,cov(:,:,2))
        case default
            error stop 'Invalid fixture kind'
        end select
        if (res%status/=0) then
            print *, 'Reference case failed',k,kind,trim(res%message)
            error stop 1
        end if
        measured=[res%statistic,res%pvalue,res%df,res%statistic_base, &
            res%statistic_chi2,res%pvalue_chi2,res%df_chi2, &
            res%statistic_f,res%pvalue_f,res%df_f]
        if (kind==1) then
            j=11
        else
            j=3
        end if
        do i=1,j
            error=abs(measured(i)-expected(i))/max(1.0_dp,abs(expected(i)))
            if (error>1.0e-9_dp) then
                print *, 'Difference',k,kind,i,measured(i),expected(i),error
                error stop 'Failed Python statsmodels covariance reference'
            end if
            max_error=max(max_error,error)
        end do
        checks=checks+j
        ! Invariance under a common positive rescaling of the covariance.
        if (kind==1) then
            second=test_cov_oneway(7.0_dp*cov(:,:,1:m),sizes)
        else if (kind==2) then
            second=test_cov_spherical(7.0_dp*cov(:,:,1),n)
        else if (kind==3) then
            second=test_cov_diagonal(7.0_dp*cov(:,:,1),n)
        else if (kind==4) then
            second=test_cov_blockdiagonal(7.0_dp*cov(:,:,1),n,sizes)
        else
            second=test_cov(7.0_dp*cov(:,:,1),n,7.0_dp*cov(:,:,2))
        end if
        if (second%status/=0) error stop 'Rescaling returned failure'
        error=abs(second%statistic-res%statistic)/max(1.0_dp,abs(res%statistic))
        if (error>5.0e-10_dp) then
            print *, 'Rescaling failure',k,kind,error
            error stop 1
        end if
        checks=checks+1
    end do
    close(u)
    ! The univariate covariance-equality case is also meaningful (p=1).
    res=test_cov_oneway(reshape([1.0_dp,2.0_dp],[1,1,2]),[12,15])
    if (res%status /= 0 .or. res%statistic < 0.0_dp .or. res%pvalue < 0.0_dp .or. &
        res%pvalue > 1.0_dp) error stop 'p=1 variance-equality case failed'
    ! Invalid shapes, non-PD, nonsymmetric, NaN, bad sample size / group partition.
    res=test_cov_spherical(reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),2)
    if (res%status == 0) error stop 'Invalid sample size not rejected'
    res=test_cov_diagonal(reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp],[2,2]),20)
    if (res%status == 0) error stop 'Indefinite covariance not rejected'
    res=test_cov_blockdiagonal(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),20,[2])
    if (res%status == 0) error stop 'Invalid block partition not rejected'
    res=test_cov_oneway(reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp, &
                                 1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2,2]),[30,32])
    if (res%status == 0) error stop 'Invalid group covariance not rejected'
    res=test_cov(reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),20, &
                 reshape([1.0_dp,0.1_dp,0.2_dp,1.0_dp],[2,2]))
    if (res%status == 0) error stop 'Nonsymmetric null not rejected'
    block
        real(dp) :: invalid(2,2)
        invalid=0.0_dp
        invalid(1,1)=ieee_value(1.0_dp,ieee_quiet_nan)
        invalid(2,2)=1.0_dp
        res=test_cov_diagonal(invalid,20)
        if (res%status==0) error stop 'NaN covariance not rejected'
    end block
    print *, 'Passed',nc,'Python statsmodels covariance cases and',checks, &
         'numerical/invariance assertions; max scaled error=',max_error
end program test_multivariate_cov
