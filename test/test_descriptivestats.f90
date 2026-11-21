! SPDX-License-Identifier: MIT
program test_descriptivestats
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : describe, describe_numeric, descriptive_stats_results
    implicit none
    integer, parameter :: dp = real64
    type(descriptive_stats_results) :: fit, single
    real(dp), allocatable :: x(:,:), levels(:), values(:,:), expected(:,:), expected_p(:,:)
    real(dp) :: alpha, nan, error, maximum_error
    integer :: io, cases, k, n, p, nq, use_student, i, j, checks
    integer :: expected_nobs, expected_missing, expected_count, expected_mode_count
    maximum_error=0.0_dp
    checks=0
    open(newunit=io, file='test/fixtures/descriptivestats_reference.dat', &
        status='old', action='read')
    read(io,*) cases
    if (cases/=180) error stop 'Unexpected description reference size'
    do k=1,cases
        read(io,*) n, p, alpha, use_student, nq
        allocate(x(n,p),levels(nq),expected(20,p),expected_p(nq,p))
        read(io,*) levels
        do i=1,n
            read(io,*) x(i,:)
        end do
        fit=describe(x,alpha=alpha,use_t=(use_student/=0),percentiles=levels)
        if (fit%status/=0) then
            print '(a,i0,2a)', 'Description case ',k,': ',trim(fit%message)
            error stop 'Description failed'
        end if
        if (fit%nrows/=n.or.fit%ncols/=p) error stop 'Description dimensions'
        if (any(shape(fit%percentile_values)/=[nq,p])) error stop 'Percentile dimensions'
        do j=1,p
            read(io,*) expected_nobs,expected_missing,expected_count,expected_mode_count
            read(io,*) expected(:,j)
            if (fit%nobs(j)/=expected_nobs.or.fit%missing(j)/=expected_missing.or. &
                fit%count(j)/=expected_count.or.fit%mode_count(j)/=expected_mode_count) then
                print '(a,3i0)', 'Case/column/count ',k,j,fit%count(j)
                error stop 'Description counts discrepancy'
            end if
            checks=checks+4
            values=reshape([fit%mean(j), fit%std(j), fit%std_err(j), &
                fit%lower_ci(j), fit%upper_ci(j), fit%iqr(j), fit%iqr_normal(j), &
                fit%mad(j), fit%mad_normal(j), fit%coef_var(j), fit%range(j), &
                fit%minimum(j), fit%maximum(j), fit%skew(j), fit%kurtosis(j), &
                fit%jarque_bera(j), fit%jarque_bera_pval(j), fit%mode(j), &
                fit%mode_freq(j), fit%median(j)], [20,1])
            do i=1,20
                error=abs(values(i,1)-expected(i,j))/(1.0_dp+abs(expected(i,j)))
                if (.not.(error<=2.0e-10_dp)) then
                    print '(a,3i0,2es22.13)', 'Case,col,stat ', k,j,i,values(i,1),expected(i,j)
                    error stop 'Description numerical discrepancy'
                end if
                maximum_error=max(maximum_error,error)
                checks=checks+1
            end do
        end do
        do i=1,nq
            read(io,*) expected_p(i,:)
        end do
        do j=1,p
            do i=1,nq
                error=abs(fit%percentile_values(i,j)-expected_p(i,j))/(1.0_dp+abs(expected_p(i,j)))
                if (.not.(error<=2.0e-10_dp)) then
                    print '(a,3i0,2es22.13)', 'Percentile case,col,q ',k,j,i, &
                        fit%percentile_values(i,j),expected_p(i,j)
                    error stop 'Percentile discrepancy'
                end if
                maximum_error=max(maximum_error,error)
                checks=checks+1
            end do
        end do
        if (p==1) then
            single=describe_numeric(x(:,1),alpha=alpha,use_t=(use_student/=0),percentiles=levels)
            if (single%status/=0.or.abs(single%mean(1)-fit%mean(1))>1.0e-12_dp) &
                error stop 'Vector descriptive-statistics interface'
            checks=checks+1
        end if
        deallocate(x,levels,expected,expected_p,values)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=describe([real(dp)::])
    if (fit%status==0) error stop 'Empty data accepted'
    fit=describe([1.0_dp,2.0_dp],alpha=1.0_dp)
    if (fit%status==0) error stop 'Invalid alpha accepted'
    fit=describe([1.0_dp,2.0_dp],percentiles=[25.0_dp,25.0_dp])
    if (fit%status==0) error stop 'Duplicated percentiles accepted'
    fit=describe([1.0_dp,2.0_dp],percentiles=[0.0_dp])
    if (fit%status==0) error stop 'Invalid percentile accepted'
    fit=describe([nan,nan])
    if (fit%status/=0.or.fit%count(1)/=0.or..not.ieee_is_nan(fit%mean(1))) &
        error stop 'All missing column'
    fit=describe([1.0_dp,2.0_dp,2.0_dp,1.0_dp])
    if (fit%status/=0.or.fit%mode(1)/=1.0_dp.or.fit%mode_count(1)/=2) &
        error stop 'Tied mode selection'
    checks=checks+6
    print '(a,i0,a,es13.5)', 'Descriptive statistics checks: ',checks, &
        ' maximum scaled error ',maximum_error
    print '(a)', 'DESCRIPTIVE STATISTICS PASSED'
end program test_descriptivestats
