! SPDX-License-Identifier: MIT
program test_emplike
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_emplike, only : empirical_likelihood_result, el_moment_test, &
        el_mean_test, el_variance_test, el_correlation_test, el_regression_test
    implicit none
    integer, parameter :: dp=real64
    character(len=12) :: name
    integer :: n,p,nfix,sto,idx(3),i,u,ios,ncase,nfail
    real(dp) :: v(3),refstat,refp,maxerr,err,tol,wt_err,totw
    real(dp), allocatable :: rows(:,:),weights(:)
    type(empirical_likelihood_result) :: res
    ncase=0;nfail=0;maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/emplike_reference.txt',status='old',action='read')
    do
        read(u,*,iostat=ios) name,n,p,nfix,sto,idx,v,refstat,refp
        if (ios<0) exit
        if (ios/=0) error stop 'Malformed empirical likelihood fixture header'
        allocate(rows(n,5),weights(n))
        do i=1,n
            read(u,*,iostat=ios) rows(i,:)
            if (ios/=0) error stop 'Malformed empirical likelihood fixture observations'
        end do
        weights=rows(:,5)
        select case(trim(name))
        case('MEAN')
            res=el_mean_test(rows(:,1),v(1))
        case('VAR')
            res=el_variance_test(rows(:,1),v(1))
        case('CORR')
            res=el_correlation_test(rows(:,1),rows(:,2),v(1))
        case('REGFULL')
            res=el_regression_test(rows(:,1),rows(:,2:p+1),v(1:p))
        case('REGPROF','REGFIX')
            res=el_regression_test(rows(:,1),rows(:,2:p+1),v(1:nfix),idx(1:nfix),sto/=0)
        case default
            error stop 'Unknown empirical likelihood fixture type'
        end select
        ncase=ncase+1
        if (res%status/=0) then
            if (nfail<20) print '(A,I0,3A)','Solver failed for ',ncase,' ',trim(name),' '//trim(res%message)
            nfail=nfail+1
            deallocate(rows,weights)
            cycle
        end if
        if (.not.ieee_is_finite(res%statistic) .or. .not.ieee_is_finite(res%pvalue)) then
            nfail=nfail+1
            deallocate(rows,weights)
            cycle
        end if
        tol=3.0e-5_dp
        if (name=='CORR') tol=8.0e-4_dp
        err=abs(res%statistic-refstat)/max(1.0_dp,abs(refstat))
        maxerr=max(maxerr,err)
        if (err>tol .or. abs(res%pvalue-refp)>tol) then
            if (nfail<20) then
                print '(A,I0,2A,ES18.9,A,ES18.9,A,ES18.9)', 'Discrepancy case ',ncase,' ', &
                    trim(name),res%statistic,' expected ',refstat,' err ',err
            end if
            nfail=nfail+1
        end if
        totw=sum(res%weights)
        if (abs(totw-1.0_dp)>2.0e-7_dp .or. any(res%weights<=0.0_dp)) then
            print *, 'Invalid weights for ',ncase,totw
            nfail=nfail+1
        end if
        wt_err=maxval(abs(res%weights-weights))
        if (wt_err>2.0e-4_dp) then
            if (nfail<20) print *, 'Weights discrepancy case ',ncase,trim(name),wt_err
            nfail=nfail+1
        end if
        deallocate(rows,weights)
    end do
    close(u)
    print '(A,I0,A,I0,A,ES12.4)', 'Empirical likelihood reference cases: ',ncase,' failures: ',nfail, &
        ' max normalized likelihood discrepancy: ',maxerr
    if (ncase/=90 .or. nfail/=0) error stop 'Empirical likelihood reference test failure'
    call edge_tests()
    print *, 'EMPIRICAL LIKELIHOOD verification PASSED'
contains
    subroutine edge_tests()
        type(empirical_likelihood_result) :: r
        real(dp) :: a(8),g(8,1),y(8),x(8,2)
        integer :: j
        a=[-1.0_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp,3.0_dp]
        r=el_mean_test(a,sum(a)/8.0_dp)
        if (r%status/=0 .or. abs(r%statistic)>1.0e-10_dp) error stop 'Mean at empirical mean'
        if (abs(r%pvalue-1.0_dp)>1.0e-10_dp) error stop 'Mean at empirical mean p-value'
        r=el_mean_test(a,99.0_dp)
        if (r%status==0) error stop 'Infeasible mean should return nonzero status'
        r=el_mean_test(a(1:1),0.0_dp)
        if (r%status==0) error stop 'Singleton mean invalid'
        r=el_variance_test(a,-1.0_dp)
        if (r%status==0) error stop 'Negative variance invalid'
        r=el_correlation_test(a,a,1.0_dp)
        if (r%status==0) error stop 'Boundary correlation invalid'
        g(:,1)=a-1.0_dp
        r=el_moment_test(g,1)
        if (r%status/=0) error stop 'Direct moment test failure'
        x(:,1)=1.0_dp
        x(:,2)=a
        do j=1,8
            y(j)=sin(a(j))
        end do
        r=el_regression_test(y,x,[0.2_dp,1.0_dp],[2,2])
        if (r%status==0) error stop 'Duplicate coefficient index accepted'
        r=el_regression_test(y,x,[0.1_dp,0.2_dp,0.3_dp],[1,2,1])
        if (r%status==0) error stop 'Oversized coefficient restriction accepted'
        r=el_regression_test(y,x,[0.1_dp,0.2_dp,0.3_dp])
        if (r%status==0) error stop 'Wrong-length full beta accepted'
    end subroutine edge_tests
end program test_emplike
