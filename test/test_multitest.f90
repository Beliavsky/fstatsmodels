! SPDX-License-Identifier: MIT
! Independent regression fixtures generated using Python statsmodels 0.14.6.
program test_multitest
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_multitest, only : multitest_results, multipletests, &
        fdrcorrection, fdrcorrection_twostage
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ncase, icase, n, iters, sorted_flag, return_flag, expected_m0, nstage, &
        i, io, nchecked
    real(dp) :: alpha, sidak_ref, bonf_ref, max_err, nan
    real(dp), allocatable :: p(:), adjusted_ref(:), stages_ref(:)
    integer, allocatable :: reject_ref(:)
    character(len=24) :: mode
    character(len=32) :: method
    type(multitest_results) :: fit

    open(newunit=unit,file='test/fixtures/multitest_reference.txt',status='old',action='read',iostat=io)
    if (io/=0) error stop 'Could not open multiple-testing reference fixtures'
    read(unit,*) ncase
    max_err=0.0_dp
    nchecked=0
    do icase=1,ncase
        read(unit,*,iostat=io) mode,n,method,alpha,iters,sorted_flag,return_flag,expected_m0,nstage
        if (io/=0) error stop 'Malformed multiple-testing fixture header'
        allocate(p(n),adjusted_ref(n),reject_ref(n))
        read(unit,*) p
        read(unit,*) reject_ref
        read(unit,*) adjusted_ref
        read(unit,*) sidak_ref,bonf_ref
        if (nstage>0) then
            allocate(stages_ref(nstage))
            read(unit,*) stages_ref
        end if
        select case (mode)
        case ('multi')
            fit=multipletests(p,alpha,trim(method),iters,sorted_flag/=0,return_flag/=0)
        case ('fdr')
            fit=fdrcorrection(p,alpha,trim(method),sorted_flag/=0)
        case ('twostage')
            fit=fdrcorrection_twostage(p,alpha,trim(method),iters,sorted_flag/=0)
        case default
            error stop 'Unrecognized reference test mode'
        end select
        if (fit%status/=0) then
            print *, 'Case ',icase,' mode=',trim(mode),' method=',trim(method),' status ',fit%status,trim(fit%message)
            error stop 'Reference case returned failed status'
        end if
        if (fit%ntests/=n) error stop 'Incorrect number of tests'
        if (.not. allocated(fit%reject) .or. .not. allocated(fit%pvalues_corrected)) &
            error stop 'Missing test output arrays'
        if (size(fit%reject)/=n .or. size(fit%pvalues_corrected)/=n) error stop 'Incorrect array dimensions'
        do i=1,n
            if (fit%reject(i).neqv.(reject_ref(i)/=0)) then
                print *, 'Case ',icase,' method ',trim(method),' wrong reject at ',i
                error stop 'Incorrect rejection decision'
            end if
            call close_enough('pvalues_corrected',fit%pvalues_corrected(i),adjusted_ref(i))
        end do
        call close_enough('alpha_sidak',fit%alpha_sidak,sidak_ref)
        call close_enough('alpha_bonferroni',fit%alpha_bonferroni,bonf_ref)
        if (fit%m0/=expected_m0) then
            print *,icase, ' m0 got ',fit%m0,' expected ',expected_m0
            error stop 'Incorrect estimated null count'
        end if
        if (nstage>0) then
            if (.not. allocated(fit%alpha_stages)) error stop 'Missing stage thresholds'
            if (size(fit%alpha_stages)/=nstage) then
                print *,icase,trim(method),' stages got ',size(fit%alpha_stages), ' expected ',nstage
                error stop 'Wrong number of FDR stages'
            end if
            do i=1,nstage
                call close_enough('alpha_stages',fit%alpha_stages(i),stages_ref(i))
            end do
            deallocate(stages_ref)
        else
            if (allocated(fit%alpha_stages)) error stop 'Unexpected FDR stage thresholds'
        end if
        nchecked=nchecked+1
        deallocate(p,adjusted_ref,reject_ref)
    end do
    close(unit)

    fit=multipletests([real(dp)::])
    if (fit%status==0) error stop 'Empty input should be rejected'
    fit=multipletests([-0.0001_dp,0.02_dp])
    if (fit%status==0) error stop 'Negative p-values should be rejected'
    fit=multipletests([0.1_dp,1.00001_dp])
    if (fit%status==0) error stop 'p-values above one should be rejected'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=multipletests([0.03_dp,nan])
    if (fit%status==0) error stop 'NaN input should be rejected'
    fit=multipletests([0.01_dp],alpha=0.0_dp)
    if (fit%status==0) error stop 'alpha=0 should be rejected'
    fit=multipletests([0.01_dp],alpha=1.0_dp)
    if (fit%status==0) error stop 'alpha=1 should be rejected'
    fit=multipletests([0.01_dp],method='unrecognized')
    if (fit%status==0) error stop 'Unknown method should be rejected'
    fit=multipletests([0.01_dp],method='fdr_tsbh',maxiter=-2)
    if (fit%status==0) error stop 'Invalid maxiter should be rejected'
    fit=multipletests([0.04_dp,0.03_dp],is_sorted=.true.)
    if (fit%status==0) error stop 'Unsorted input with is_sorted should be rejected'
    fit=fdrcorrection([0.01_dp],method='unrecognized')
    if (fit%status==0) error stop 'Unknown FDR correction should be rejected'
    fit=fdrcorrection_twostage([0.01_dp],method='unrecognized')
    if (fit%status==0) error stop 'Unknown two-stage method should be rejected'
    fit=multipletests([0.0_dp,1.0_dp],method='sidak')
    if (fit%status/=0 .or. any(abs(fit%pvalues_corrected-[0.0_dp,1.0_dp])>1.0e-15_dp)) &
        error stop 'Sidak should handle exact p-value endpoints'

    print '(A,I0,A,ES12.4)', 'MULTITEST PASSED reference_cases=',nchecked, &
        ' max_abs_error=',max_err
contains
    subroutine close_enough(label,computed,expected)
        character(len=*), intent(in) :: label   !! Numerical field being compared
        real(dp), intent(in) :: computed         !! Fortran result
        real(dp), intent(in) :: expected         !! Python reference
        real(dp) :: err
        if (.not. ieee_is_finite(computed) .or. .not. ieee_is_finite(expected)) then
            if (.not. ieee_is_finite(computed) .and. .not. ieee_is_finite(expected)) then
                if (computed>0.0_dp .and. expected>0.0_dp) return ! Both +infinity
            end if
            print *,icase,trim(method),trim(label),' nonfinite computed/reference ',computed,expected
            error stop 'Mismatched nonfinite reference values'
        end if
        err=abs(computed-expected)
        max_err=max(max_err,err)
        if (err>2.0e-12_dp+5.0e-11_dp*abs(expected)) then
            print *, 'Case ',icase,trim(mode),trim(method),trim(label),' computed ',computed,' expected ',expected
            error stop 'Incorrect numerical result'
        end if
    end subroutine close_enough
end program test_multitest
