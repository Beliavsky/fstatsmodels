! SPDX-License-Identifier: MIT
program test_grenander_fdr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_local_fdr_grenander, only : local_fdr_correction, local_fdr_correction_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: p(:), expected_tail(:), expected_local(:)
    integer :: unit, i, n, ncases, icase, flag, ncheck, errors
    real(dp) :: pi0, tol, scaled, max_error
    logical :: flag_sorted
    character(len=512) :: path
    type(local_fdr_correction_results) :: result
    path='test/fixtures/grenander_fdr_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    ncheck=0
    errors=0
    max_error=0.0_dp
    do icase=1,ncases
        read(unit,*) n,pi0,flag
        flag_sorted=flag/=0
        allocate(p(n),expected_tail(n),expected_local(n))
        read(unit,*) p
        read(unit,*) expected_tail
        read(unit,*) expected_local
        result=local_fdr_correction(p,null_proportion=pi0,is_sorted=flag_sorted)
        if (result%status/=0) then
            print *, 'ERROR case ',icase, trim(result%message)
            error stop 'Grenander FDR reference failed'
        end if
        if (size(result%fdr)/=n .or. size(result%lfdr)/=n) error stop 'Unexpected shape'
        do i=1,n
            scaled=abs(result%fdr(i)-expected_tail(i))/max(1.0_dp,abs(expected_tail(i)))
            max_error=max(max_error,scaled)
            ncheck=ncheck+1
            if (scaled>2.0e-10_dp) then
                if (errors<20) print '(a,3i7,3es20.10)','Tail mismatch ',icase,i,n, &
                    result%fdr(i),expected_tail(i),scaled
                errors=errors+1
            end if
            scaled=abs(result%lfdr(i)-expected_local(i))/max(1.0_dp,abs(expected_local(i)))
            max_error=max(max_error,scaled)
            ncheck=ncheck+1
            if (scaled>2.0e-10_dp) then
                if (errors<20) print '(a,3i7,3es20.10)','Local mismatch',icase,i,n, &
                    result%lfdr(i),expected_local(i),scaled
                errors=errors+1
            end if
            if (.not. ieee_is_finite(result%fdr(i)) .or. .not. ieee_is_finite(result%lfdr(i))) &
                error stop 'Nonfinite estimate'
            if (result%fdr(i)<0.0_dp .or. result%fdr(i)>1.0_dp .or. &
                result%lfdr(i)<0.0_dp .or. result%lfdr(i)>1.0_dp) &
                error stop 'FDR outside [0,1]'
            if (flag_sorted .and. i>1) then
                if (i>1) then
                    if (result%fdr(i)+2.0e-12_dp<result%fdr(i-1) .or. &
                        result%lfdr(i)+2.0e-12_dp<result%lfdr(i-1)) &
                        error stop 'Sorted FDR is not nondecreasing'
                end if
            end if
        end do
        deallocate(p,expected_tail,expected_local)
    end do
    close(unit)
    if (errors>0) then
        print *, 'Total mismatches ',errors
        error stop 'Reference mismatches'
    end if
    result=local_fdr_correction([real(dp)::])
    if (result%status/=0.or.size(result%fdr)/=0) error stop 'Empty input failed'
    result=local_fdr_correction([0.0_dp,0.0_dp,0.01_dp,0.3_dp])
    if (result%status/=0) error stop 'Zero p-values failed'
    if (any(result%fdr(:2)/=0.0_dp) .or. any(result%lfdr(:2)/=0.0_dp)) &
        error stop 'Zero p-values FDR failed'
    result=local_fdr_correction([0.7_dp,0.2_dp],is_sorted=.true.)
    if (result%status==0) error stop 'Mis-sorted accepted'
    result=local_fdr_correction([0.1_dp,0.2_dp],null_proportion=-0.1_dp)
    if (result%status==0) error stop 'Negative null proportion accepted'
    result=local_fdr_correction([0.1_dp,0.2_dp],null_proportion=1.1_dp)
    if (result%status==0) error stop 'Oversized null proportion accepted'
    result=local_fdr_correction([0.1_dp,1.01_dp])
    if (result%status==0) error stop 'Out-of-range p-value accepted'
    result=local_fdr_correction([0.1_dp,ieee_value(0.0_dp,ieee_quiet_nan)])
    if (result%status==0) error stop 'NaN p-value accepted'
    result=local_fdr_correction([0.0_dp,0.0_dp,0.0_dp])
    if (result%status/=0) error stop 'All-zero p-values failed'
    if (any(result%fdr/=0.0_dp).or.any(result%lfdr/=0.0_dp)) &
        error stop 'All-zero FDR values failed'
    print '(a,i0,a,i0,a,es12.4)', 'Grenander FDR references: ',ncases, &
        ' datasets; ',ncheck,' FDR comparisons; max abs diff ',max_error
    print *, 'Input validation and zero-p-value tests: PASS'
end program test_grenander_fdr
