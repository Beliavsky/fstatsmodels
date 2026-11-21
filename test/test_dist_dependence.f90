! SPDX-License-Identifier: MIT
program test_dist_dependence
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_dist_dependence, only : distance_statistics, distance_covariance, &
        distance_correlation, distance_variance, distance_covariance_test, &
        distance_dependence_results, distance_independence_test_results
    implicit none
    integer, parameter :: dp = real64
    integer :: u, i, j, k, mode, n, px, py, b, seed, hits, numerical_cases, &
        permutation_cases, failures, checks
    real(dp) :: expected(8), reference_perm(2), observed(8), worst, nan, val
    real(dp), allocatable :: x(:,:), y(:,:), xd(:,:), yd(:,:)
    type(distance_dependence_results) :: stats, precomputed
    type(distance_independence_test_results) :: test, duplicate
    character(len=128) :: comment

    failures = 0
    checks = 0
    worst = 0.0_dp
    open(newunit=u,file='test/fixtures/dist_dependence_reference.txt',status='old',action='read')
    read(u,'(a)') comment
    read(u,*) numerical_cases
    do k=1,numerical_cases
        read(u,*) mode,n,px,py
        allocate(x(n,px),y(n,py))
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) y(i,:)
        end do
        read(u,*) expected
        select case(mode)
        case(11)
            stats = distance_statistics(x(:,1),y(:,1))
            val = distance_covariance(x(:,1),y(:,1))
            call check_close(val,expected(3),'cov 11',k,5.0e-11_dp)
            val = distance_correlation(x(:,1),y(:,1))
            call check_close(val,expected(2),'cor 11',k,5.0e-11_dp)
        case(12)
            stats = distance_statistics(x(:,1),y)
            val = distance_covariance(x(:,1),y)
            call check_close(val,expected(3),'cov 12',k,5.0e-11_dp)
            val = distance_correlation(x(:,1),y)
            call check_close(val,expected(2),'cor 12',k,5.0e-11_dp)
        case(21)
            stats = distance_statistics(x,y(:,1))
            val = distance_covariance(x,y(:,1))
            call check_close(val,expected(3),'cov 21',k,5.0e-11_dp)
            val = distance_correlation(x,y(:,1))
            call check_close(val,expected(2),'cor 21',k,5.0e-11_dp)
        case(22)
            stats = distance_statistics(x,y)
            val = distance_covariance(x,y)
            call check_close(val,expected(3),'cov 22',k,5.0e-11_dp)
            val = distance_correlation(x,y)
            call check_close(val,expected(2),'cor 22',k,5.0e-11_dp)
        case default
            error stop 'Invalid mode in fixture'
        end select
        if (stats%status/=0) then
            print *, 'Numerical case status=',stats%status,'case=',k,trim(stats%message)
            failures=failures+1
        else
            observed = [stats%test_statistic,stats%distance_correlation,stats%distance_covariance, &
                stats%dvar_x,stats%dvar_y,stats%s,0.0_dp,0.0_dp]
            do j=1,6
                call check_close(observed(j),expected(j),'statistics',k,5.0e-11_dp)
            end do
        end if
        call check_close(distance_variance(x),expected(4),'variance x',k,5.0e-11_dp)
        call check_close(distance_variance(y),expected(5),'variance y',k,5.0e-11_dp)
        if (px==1) call check_close(distance_variance(x(:,1)),expected(4),'variance rank1',k,5.0e-11_dp)
        ! Pass precomputed pairwise distances (one or both matrices).
        allocate(xd(n,n),yd(n,n))
        do j=1,n
            do i=1,n
                xd(i,j) = norm2(x(i,:)-x(j,:))
                yd(i,j) = norm2(y(i,:)-y(j,:))
            end do
        end do
        precomputed = distance_statistics(x,y,x_dist=xd,y_dist=yd)
        if (precomputed%status/=0) then
            print *, 'Precomputed case failed=',k,trim(precomputed%message)
            failures=failures+1
        else
            call check_close(precomputed%test_statistic,expected(1),'precomputed T',k,5.0e-11_dp)
            call check_close(precomputed%distance_correlation,expected(2),'precomputed cor',k,5.0e-11_dp)
        end if
        precomputed = distance_statistics(x,y,x_dist=xd)
        call check_close(precomputed%distance_covariance,expected(3),'precomputed x',k,5.0e-11_dp)
        precomputed = distance_statistics(x,y,y_dist=yd)
        call check_close(precomputed%distance_covariance,expected(3),'precomputed y',k,5.0e-11_dp)
        ! The asymptotic approximation's statistic differs from n*dCov^2.
        test = distance_covariance_test(x,y,method='asym')
        if (test%status/=0 .or. test%method/='asym') then
            print *, 'Asymptotic case status=',test%status,'case=',k,trim(test%message)
            failures=failures+1
        else
            call check_close(test%test_statistic,expected(7),'asym T',k,5.0e-11_dp)
            call check_close(test%pvalue,expected(8),'asym p',k,5.0e-11_dp)
        end if
        deallocate(x,y,xd,yd)
    end do
    read(u,*) permutation_cases
    do k=1,permutation_cases
        read(u,*) mode,n,px,py,b,seed,hits
        allocate(x(n,px),y(n,py))
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) y(i,:)
        end do
        read(u,*) reference_perm
        select case(mode)
        case(11)
            test = distance_covariance_test(x(:,1),y(:,1),b=b,method='emp',seed=seed)
        case(12)
            test = distance_covariance_test(x(:,1),y,b=b,method='emp',seed=seed)
        case(21)
            test = distance_covariance_test(x,y(:,1),b=b,method='emp',seed=seed)
        case(22)
            test = distance_covariance_test(x,y,b=b,method='emp',seed=seed)
        end select
        if (test%status/=0 .or. test%method/='emp' .or. test%n_permutations/=b) then
            print *, 'Permutation case status=',test%status,'case=',k,trim(test%message)
            failures=failures+1
        else
            if (test%n_extreme/=hits) then
                print *, 'Permutation hit mismatch case=',k, 'Fortran=',test%n_extreme,'reference=',hits
                failures=failures+1
            end if
            call check_close(test%empirical_pvalue,reference_perm(1),'empirical raw p',k,2.0e-11_dp)
            call check_close(test%pvalue,reference_perm(2),'empirical final p',k,2.0e-11_dp)
            if (test%used_asymptotic_fallback .neqv. (hits==0.or.hits==b)) then
                print *, 'Fallback flag mismatch in case ',k
                failures=failures+1
            end if
        end if
        deallocate(x,y)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,i0,a,es12.4)', 'Distance-dependence tests: ',numerical_cases, &
        ' numeric, ',permutation_cases,' permutation cases. Max scaled error = ',worst
    if (failures /= 0) then
        print *, 'FAILURES=',failures,' checks=',checks
        error stop 'Distance-dependence verification FAILED'
    end if
    print '(a,i0)', 'Distance-dependence verification PASSED; checks=',checks
contains
    subroutine check_close(actual,ref,what,case_number,tolerance)
        real(dp), intent(in) :: actual !! calculated value
        real(dp), intent(in) :: ref !! independently generated reference
        character(len=*), intent(in) :: what !! checked quantity
        integer, intent(in) :: case_number !! test index
        real(dp), intent(in) :: tolerance !! maximum scaled error
        real(dp) :: err
        checks = checks+1
        err = abs(actual-ref)/(1.0_dp+abs(ref))
        if (.not.(err<=tolerance)) then
            print *, 'Error in ',trim(what),' at ',case_number,': actual=',actual, ' reference=',ref
            failures=failures+1
        end if
        if (err>worst) worst=err
    end subroutine check_close

    subroutine check_status(got,wanted,what)
        integer, intent(in) :: got !! returned status
        integer, intent(in) :: wanted !! expected status
        character(len=*), intent(in) :: what !! test name
        checks=checks+1
        if (got/=wanted) then
            print *, 'Status mismatch in ',what,': got ',got,' expected ',wanted
            failures=failures+1
        end if
    end subroutine check_status

    subroutine edge_cases()
        real(dp) :: a(5),b(5),xlarge(501,1),ylarge(501,2),bad_dist(5,5)
        integer :: ii
        a = [-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp]
        b = a*a
        stats = distance_statistics(a,b)
        call check_status(stats%status,0,'nonmonotonic functional dependence')
        if (stats%distance_correlation<0.3_dp) then
            print *, 'Nonmonotonic nonlinear dependence not captured'
            failures=failures+1
        end if
        ! Ordinary Pearson correlation is exactly zero for this example.
        if (abs(sum(a*b))>1.0e-10_dp) error stop 'Test data not zero-correlation'
        stats = distance_statistics(a,a)
        call check_close(stats%distance_correlation,1.0_dp,'self-distance correlation',0,1.0e-13_dp)
        stats = distance_statistics(a,a(:4))
        call check_status(stats%status,1,'mismatched observation counts')
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        a(3) = nan
        stats = distance_statistics(a,b)
        call check_status(stats%status,1,'nonfinite data')
        a(3)=0.0_dp
        bad_dist=0.0_dp
        bad_dist(1,2)=1.0_dp
        stats=distance_statistics(a,b,x_dist=bad_dist)
        call check_status(stats%status,1,'nonsymmetric distance matrix')
        bad_dist(2,1)=1.0_dp
        bad_dist(3,4)=-1.0_dp
        bad_dist(4,3)=-1.0_dp
        stats=distance_statistics(a,b,x_dist=bad_dist)
        call check_status(stats%status,1,'negative distance')
        bad_dist=0.0_dp
        bad_dist(1,1)=1.0_dp
        stats=distance_statistics(a,b,x_dist=bad_dist)
        call check_status(stats%status,1,'nonzero diagonal')
        stats=distance_statistics(a,b,x_dist=bad_dist(:4,:4))
        call check_status(stats%status,1,'wrong precomputed dimensions')
        stats=distance_statistics(a,spread(0.0_dp,1,5))
        call check_status(stats%status,2,'zero distance variance')
        if (.not.ieee_is_nan(stats%distance_correlation)) then
            print *, 'Zero distance variance must result in undefined distance correlation'
            failures=failures+1
        end if
        call check_close(distance_covariance(a,[(0.0_dp,ii=1,5)]),0.0_dp, &
            'constant outcome distance covariance',0,1.0e-13_dp)
        test=distance_covariance_test(a,[(0.0_dp,ii=1,5)],method='emp',b=10)
        call check_status(test%status,2,'undefined independence test for a constant')
        test=distance_covariance_test(a,b,method='does_not_exist')
        call check_status(test%status,1,'invalid method')
        test=distance_covariance_test(a,b,method='emp',b=0)
        call check_status(test%status,1,'zero permutation count')
        test=distance_covariance_test(a,b,method='emp',b=20,seed=0)
        call check_status(test%status,1,'invalid random seed')
        test=distance_covariance_test(a,b,method='auto',b=39,seed=123456)
        duplicate=distance_covariance_test(a,b,method='emp',b=39,seed=123456)
        call check_status(test%status,0,'auto empirical')
        if (test%method/='emp' .or. test%n_extreme/=duplicate%n_extreme .or. &
            abs(test%pvalue-duplicate%pvalue)>1.0e-15_dp) then
            print *, 'Auto empirical and explicit seeded empirical disagree'
            failures=failures+1
        end if
        do ii=1,501
            xlarge(ii,1) = real(ii,dp)/501.0_dp
            ylarge(ii,1) = sin(real(ii,dp))
            ylarge(ii,2) = cos(real(ii,dp))
        end do
        test=distance_covariance_test(xlarge,ylarge,method='auto')
        call check_status(test%status,0,'auto asymptotic n > 500')
        if (test%method/='asym' .or. test%n_permutations/=0) then
            print *, 'Auto selection should use asymptotic normal approximation for n>500'
            failures=failures+1
        end if
        ! Non-erroneous nonpositive p-values are not allowed.
        if (test%pvalue<0.0_dp.or.test%pvalue>1.0_dp) then
            print *, 'Invalid p-value range'
            failures=failures+1
        end if
        ! Calling the rank-two overload with one-column matrices must agree.
        stats=distance_statistics(reshape(a,[5,1]),reshape(b,[5,1]))
        call check_close(stats%distance_correlation,distance_correlation(a,b), &
            'one-column-rank-2 matches rank-1',0,1.0e-13_dp)
    end subroutine edge_cases
end program test_dist_dependence
