program test_anovarm
    use, intrinsic :: iso_fortran_env, only : real64, error_unit
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : anova_rm, anova_rm_results
    implicit none
    integer, parameter :: dp = real64
    type(anova_rm_results) :: res, byvector
    integer, allocatable :: subjects(:), factors(:,:)
    real(dp), allocatable :: y(:)
    integer :: unit, ios, ncase, i, j, n, nf, mask, checks, case_no
    real(dp) :: fref, df1, df2, pref, errmax, err
    character(len=16) :: aggregate
    character(len=1024) :: filename

    filename = 'test/fixtures/anovarm_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open AnovaRM fixture'
    read(unit,*) ncase
    checks = 0
    errmax = 0.0_dp
    do case_no = 1,ncase
        read(unit,*) n,nf,aggregate
        allocate(subjects(n),factors(n,nf),y(n))
        do i = 1,n
            read(unit,*) subjects(i),(factors(i,j),j=1,nf),y(i)
        end do
        res = anova_rm(y,subjects,factors,aggregate=trim(aggregate))
        if (res%status /= 0) then
            write(error_unit,'(a,i0,2a)') 'Case ',case_no,': ',trim(res%message)
            error stop 'AnovaRM failed'
        end if
        if (size(res%effect_mask) /= 2**nf-1) error stop 'Incorrect effect count'
        do i = 1,2**nf-1
            read(unit,*) mask,fref,df1,df2,pref
            if (mask /= res%effect_mask(i)) error stop 'Incorrect effect bit mask'
            err = abs(res%f_value(i)-fref)/max(1.0_dp,abs(fref))
            errmax = max(errmax,err)
            if (err > 1.0e-8_dp) then
                write(error_unit,'(a,2i8,3es22.11)') 'F mismatch ',case_no,i,res%f_value(i),fref,err
                error stop 'AnovaRM incorrect F'
            end if
            err = abs(res%p_value(i)-pref)
            errmax = max(errmax,err)
            if (err > 5.0e-10_dp) then
                write(error_unit,'(a,2i8,3es22.11)') 'P mismatch ',case_no,i,res%p_value(i),pref,err
                error stop 'AnovaRM incorrect p'
            end if
            if (abs(res%df_num(i)-df1) > 1.0e-10_dp .or. abs(res%df_den(i)-df2) > 1.0e-10_dp) &
                error stop 'AnovaRM incorrect degrees of freedom'
            if (res%ss_error(i) <= 0.0_dp .or. res%ss_effect(i) < 0.0_dp) &
                error stop 'AnovaRM invalid sum of squares'
            checks = checks+5
        end do
        if (nf == 1) then
            byvector = anova_rm(y,subjects,factors(:,1),aggregate=trim(aggregate))
            if (byvector%status /= 0) error stop 'Vector generic failed'
            if (abs(byvector%f_value(1)-res%f_value(1)) > 1.0e-12_dp) error stop 'Vector generic differs'
            checks = checks+2
        end if
        deallocate(subjects,factors,y)
    end do
    close(unit)
    ! Distinct error paths and zero-error variance diagnostics.
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp], [1,1,2,2], [1,1,1,2])
    if (res%status == 0) error stop 'Missing cell accepted'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp], [1,1,1,2,2], [1,1,2,1,2])
    if (res%status == 0) error stop 'Duplicate cell accepted without aggregation'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp], [1,1,1,2,2], [1,1,2,1,2],aggregate='mean')
    if (res%status /= 0 .and. res%status /= 2) error stop 'Mean aggregation not accepted'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp], [1,1,2,2], [1,2,1,2],aggregate='median')
    if (res%status == 0) error stop 'Invalid aggregation accepted'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp], [1,2,2,2], [1,2,2])
    if (res%status == 0) error stop 'Mismatched input lengths accepted'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp], [1,1,1,1], [1,2,1,2])
    if (res%status == 0) error stop 'Single-subject input accepted'
    res = anova_rm([1.0_dp,2.0_dp,3.0_dp,4.0_dp], [1,1,2,2], [2,2,2,2])
    if (res%status == 0) error stop 'Single-level input accepted'
    res = anova_rm([ieee_value(1.0_dp,ieee_quiet_nan),2.0_dp,3.0_dp,4.0_dp], &
        [1,1,2,2], [1,2,1,2])
    if (res%status == 0) error stop 'NaN input accepted'
    print '(a,i0,a,i0,a,es13.5)', 'PASS AnovaRM cases=',ncase,', checks=',checks,', max error=',errmax
end program test_anovarm
