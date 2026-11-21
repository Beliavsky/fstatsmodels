! SPDX-License-Identifier: MIT
program test_correlation_factors
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels_correlation_tools, only : symmetric_eigen
    use statsmodels_correlation_factors, only : corr_nearest_factor, cov_nearest_factor_homog, &
        factor_fit_results
    implicit none
    integer, parameter :: dp = real64
    type(factor_fit_results) :: fit
    real(dp), allocatable :: a(:,:), expected(:,:), observed(:,:), eig(:), vec(:,:)
    real(dp), allocatable :: rhs(:,:), solve(:,:), whiten(:,:), ident(:,:)
    real(dp) :: ref_obj, err, rel_obj, worst_cov, worst_corr, worst_gap, mineig, logdet, nan
    integer :: nc,nv,ic,n,k,u,i,st,fail,passed,mode
    logical :: ok

    open(newunit=u,file='test/fixtures/correlation_factors_reference.txt',status='old',action='read')
    read(u,*) nc,nv
    worst_cov = 0.0_dp
    worst_corr = 0.0_dp
    worst_gap = 0.0_dp
    passed = 0
    fail = 0
    do ic = 1,nc+nv
        read(u,*) n,k,ref_obj
        allocate(a(n,n),expected(n,n),eig(n),vec(n,n),ident(n,n),rhs(n,n))
        do i = 1,n
            read(u,*) a(i,:)
        end do
        do i = 1,n
            read(u,*) expected(i,:)
        end do
        mode = 1
        if (ic > nc) mode = 2
        if (mode == 1) then
            fit = corr_nearest_factor(a,k,ctol=1.0e-7_dp,maxiter=2000)
        else
            fit = cov_nearest_factor_homog(a,k)
        end if
        if (fit%status == 1) then
            print *, 'Factor fit returned invalid status',ic,trim(fit%message)
            fail = fail+1
        else
            observed = fit%factor%to_matrix()
            err = maxval(abs(observed-expected)/(1.0_dp+abs(expected)))
            worst_gap = max(worst_gap,fit%objective-ref_obj)
            if (mode == 1) then
                worst_corr = max(worst_corr,err)
                rel_obj = fit%objective-ref_obj
                if (rel_obj > 1.0e-3_dp*(1.0_dp+ref_obj)) then
                    print *, 'Correlation objective mismatch',ic,n,k,'f, ref=',fit%objective,ref_obj, &
                        'err=',err,'grad=',fit%projected_gradient,'iter=',fit%iterations
                    fail = fail+1
                else if (maxval(abs([(observed(i,i)-1.0_dp,i=1,n)])) > 1.0e-9_dp) then
                    print *, 'Correlation diagonal invalid',ic
                    fail = fail+1
                else
                    passed = passed+1
                end if
            else
                worst_cov = max(worst_cov,err)
                if (err > 5.0e-5_dp) then
                    print *, 'Covariance reference mismatch',ic,n,k,err,ref_obj,fit%objective
                    fail = fail+1
                else
                    passed = passed+1
                end if
            end if
            call symmetric_eigen(observed,eig,vec,ok)
            mineig = minval(eig)
            if (.not. ok .or. mineig < -1.0e-9_dp) then
                print *, 'Fitted matrix is not PSD',ic,mineig
                fail = fail+1
            end if
            if (minval(fit%factor%diagonal) > 1.0e-6_dp) then
                rhs = 0.0_dp
                do i = 1,n
                    rhs(i,i) = 1.0_dp
                end do
                solve = fit%factor%solve(rhs,st)
                if (st /= 0) then
                    print *, 'Woodbury solve failed',ic
                    fail = fail+1
                else if (maxval(abs(matmul(observed,solve)-rhs)) > 3.0e-7_dp) then
                    print *, 'Woodbury inaccurate',ic,maxval(abs(matmul(observed,solve)-rhs))
                    fail = fail+1
                end if
                whiten = fit%factor%decorrelate(rhs,st)
                ident = matmul(whiten,matmul(observed,transpose(whiten)))
                if (st /= 0 .or. maxval(abs(ident-rhs)) > 3.0e-7_dp) then
                    print *, 'Whitening inaccurate',ic,maxval(abs(ident-rhs))
                    fail = fail+1
                end if
                if (mineig > 0.0_dp) then
                    logdet = fit%factor%logdet(st)
                    if (st /= 0 .or. abs(logdet-sum(log(eig))) > 5.0e-6_dp) then
                        print *, 'Logdet inaccurate',ic,logdet,sum(log(eig))
                        fail = fail+1
                    end if
                end if
                deallocate(solve,whiten)
            end if
            deallocate(observed)
        end if
        deallocate(a,expected,eig,vec,ident,rhs)
    end do
    close(u)
    ! Invalid argument paths; algorithms return status rather than aborting.
    fit = corr_nearest_factor(reshape([1.0_dp,0.4_dp,0.4_dp,1.0_dp],[2,2]),0)
    if (fit%status /= 1) fail=fail+1
    fit = corr_nearest_factor(reshape([1.0_dp,0.4_dp,0.4_dp,1.0_dp],[2,2]),2)
    if (fit%status /= 1) fail=fail+1
    fit = corr_nearest_factor(reshape([1.0_dp,0.4_dp,0.4_dp,1.0_dp],[2,2]),1,ctol=-0.1_dp)
    if (fit%status /= 1) fail=fail+1
    fit = cov_nearest_factor_homog(reshape([1.0_dp,0.4_dp,0.1_dp,1.0_dp],[2,2]),1)
    if (fit%status /= 1) fail=fail+1
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    fit = corr_nearest_factor(reshape([1.0_dp,nan,nan,1.0_dp],[2,2]),1)
    if (fit%status /= 1) fail=fail+1
    print '(a,i0,a,i0,a,es11.3,a,es11.3,a,es11.3)', 'Factor tests: passed=',passed, &
        ' failed=',fail,' max_corr_err=',worst_corr,' max_cov_err=',worst_cov, &
        ' worst_objective_gap=',worst_gap
    if (fail > 0 .or. passed /= nc+nv) error stop 'Correlation-factor reference suite FAILED'
end program test_correlation_factors
