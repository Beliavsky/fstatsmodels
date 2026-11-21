! SPDX-License-Identifier: MIT
! Numerical reference regression for the statsmodels 0.15 Mann-Whitney planning formula.
program test_rank_samplesize
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_nonparametric, only : samplesize_rank_compare_onetail, &
        power_rank_compare_onetail, rank_samplesize_results, rank_power_results
    implicit none
    integer, parameter :: dp=real64
    type(rank_samplesize_results) :: fit
    type(rank_power_results) :: achieved
    real(dp), allocatable :: syn(:), ref(:)
    real(dp) :: alpha, pow_target, ratio, expected(6), max_scaled, nanval
    integer :: unit, ios, cases, k, nt, nr, nchecks
    character(len=32) :: alt
    character(len=512) :: path

    path='test/fixtures/rank_samplesize_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Unable to open rank sample-size fixtures'
    read(unit,*,iostat=ios) cases
    if (ios/=0) error stop 'Invalid rank sample-size header'
    nchecks=0
    max_scaled=0.0_dp
    do k=1,cases
        read(unit,*,iostat=ios) nt,nr,alpha,pow_target,ratio,alt
        if (ios/=0) error stop 'Invalid fixture case header'
        allocate(syn(nt),ref(nr))
        read(unit,*,iostat=ios) syn
        if (ios/=0) error stop 'Invalid fixture synthetic sample'
        read(unit,*,iostat=ios) ref
        if (ios/=0) error stop 'Invalid fixture reference sample'
        read(unit,*,iostat=ios) expected
        if (ios/=0) error stop 'Invalid fixture reference outputs'
        fit=samplesize_rank_compare_onetail(syn,ref,alpha,pow_target,ratio,trim(alt))
        if (fit%status/=0) then
            write(*,*) 'Unexpected status:',k,fit%status,fit%message
            error stop 'Rank planning sample-size fit failed'
        end if
        call check_close(fit%nobs_total,expected(1),'nobs_total',k)
        call check_close(fit%nobs_treat,expected(2),'nobs_treat',k)
        call check_close(fit%nobs_ref,expected(3),'nobs_ref',k)
        call check_close(fit%relative_effect,expected(4),'effect',k)
        call check_close(fit%power,pow_target,'target power',k)
        call check_close(fit%alpha,alpha,'alpha',k)
        nchecks=nchecks+6
        achieved=power_rank_compare_onetail(syn,ref,fit%nobs_total,alpha,ratio,trim(alt))
        if (achieved%status/=0) error stop 'Rank planning inverse-power calculation failed'
        if (expected(6)>0.0_dp) then
            call check_close(achieved%power,expected(5),'inverse power',k)
        else
            if (achieved%power<0.0_dp .or. achieved%power>1.0_dp) &
                error stop 'Inverse power is out of range for zero variance'
        end if
        if (expected(6)>0.0_dp) call check_close(achieved%power,pow_target,'power roundtrip',k)
        call check_close(achieved%nobs_total,fit%nobs_total,'inverse size',k)
        call check_close(achieved%nobs_treat,fit%nobs_treat,'inverse n_treat',k)
        call check_close(achieved%nobs_ref,fit%nobs_ref,'inverse n_ref',k)
        call check_close(achieved%relative_effect,fit%relative_effect,'inverse effect',k)
        nchecks=nchecks+6
        deallocate(syn,ref)
    end do
    close(unit)

    ! Explicit default argument and qualitative tests for power monotonicity.
    fit=samplesize_rank_compare_onetail([2.0_dp,3.0_dp,4.0_dp,7.0_dp], &
        [0.0_dp,1.0_dp,3.0_dp,5.0_dp], 0.05_dp,0.8_dp)
    if (fit%status/=0) error stop 'Default planning API failed'
    achieved=power_rank_compare_onetail([2.0_dp,3.0_dp,4.0_dp,7.0_dp], &
        [0.0_dp,1.0_dp,3.0_dp,5.0_dp], fit%nobs_total,0.05_dp)
    call check_close(achieved%power,0.8_dp,'default roundtrip',0)
    achieved=power_rank_compare_onetail([2.0_dp,3.0_dp,4.0_dp,7.0_dp], &
        [0.0_dp,1.0_dp,3.0_dp,5.0_dp], 2.0_dp*fit%nobs_total,0.05_dp)
    if (achieved%status/=0 .or. achieved%power<=0.8_dp) error stop 'Power does not increase with n'
    nchecks=nchecks+2

    ! Validation matches statsmodels' data, range, direction and no-effect checks.
    fit=samplesize_rank_compare_onetail([real(dp)::],[1.0_dp],0.05_dp,0.8_dp)
    if (fit%status/=1) error stop 'Accepted empty synthetic data'
    fit=samplesize_rank_compare_onetail([1.0_dp],[real(dp)::],0.05_dp,0.8_dp)
    if (fit%status/=1) error stop 'Accepted empty reference data'
    nanval=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=samplesize_rank_compare_onetail([nanval],[1.0_dp],0.05_dp,0.8_dp)
    if (fit%status/=1) error stop 'Accepted NaN data'
    fit=samplesize_rank_compare_onetail([1.0_dp],[0.0_dp],0.0_dp,0.8_dp)
    if (fit%status/=1) error stop 'Accepted alpha=0'
    fit=samplesize_rank_compare_onetail([1.0_dp],[0.0_dp],0.05_dp,1.0_dp)
    if (fit%status/=1) error stop 'Accepted power=1'
    fit=samplesize_rank_compare_onetail([1.0_dp],[0.0_dp],0.05_dp,0.8_dp,0.0_dp)
    if (fit%status/=1) error stop 'Accepted zero ratio'
    fit=samplesize_rank_compare_onetail([1.0_dp],[0.0_dp],0.05_dp,0.8_dp,alternative='bad')
    if (fit%status/=1) error stop 'Accepted unsupported alternative'
    fit=samplesize_rank_compare_onetail([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],0.05_dp,0.8_dp)
    if (fit%status/=2) error stop 'Accepted relative effect of 0.5'
    fit=samplesize_rank_compare_onetail([0.0_dp],[1.0_dp],0.05_dp,0.8_dp,alternative='larger')
    if (fit%status/=3) error stop 'Accepted mismatched larger alternative'
    fit=samplesize_rank_compare_onetail([1.0_dp],[0.0_dp],0.05_dp,0.8_dp,alternative='smaller')
    if (fit%status/=3) error stop 'Accepted mismatched smaller alternative'
    achieved=power_rank_compare_onetail([1.0_dp],[0.0_dp],0.0_dp,0.05_dp)
    if (achieved%status/=1) error stop 'Accepted zero total for power'
    nchecks=nchecks+11

    print '(a,i0,a,i0,a,es13.5)', &
        'Rank sample-size/power PASS: ',cases,' datasets; checks=',nchecks, &
        '; maximum scaled difference=',max_scaled

contains
    subroutine check_close(actual,reference,label,caseid)
        real(dp), intent(in) :: actual !! Fortran value
        real(dp), intent(in) :: reference !! NumPy / SciPy reference value
        character(len=*), intent(in) :: label !! Compared quantity
        integer, intent(in) :: caseid !! Index for debugging
        real(dp) :: err
        err=abs(actual-reference)/(1.0_dp+abs(reference))
        max_scaled=max(max_scaled,err)
        if (.not.(err<2.0e-10_dp)) then
            write(*,*) 'Mismatch: ',caseid,' ',label,actual,reference,err
            error stop 'Rank planning numerical mismatch'
        end if
    end subroutine check_close
end program test_rank_samplesize
