! SPDX-License-Identifier: MIT
program test_survival_inference
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : survfunc_right, survfunc_results, surv_quantile_ci_results, surv_band_results
    implicit none
    character(len=8), parameter :: methods(5)=[character(len=8) :: 'cloglog','linear','log','logit','asinsqrt']
    character(len=1024) :: path
    type(survfunc_results) :: fit, reversed, bad
    type(surv_quantile_ci_results) :: ci
    type(surv_band_results) :: blog, barc
    real(dp), allocatable :: time(:), entry(:), reference(:,:)
    integer, allocatable :: event(:)
    real(dp) :: p, a, estimate, lo, hi, maxerr, nan
    integer :: unit, ios, ncase, n, m, np, na, i, j, k, l, icase, accepted, nchecks
    integer :: empty_ci, infinite_ci

    path='test/fixtures/survival_inference_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open survival inference reference file'
    read(unit,*) ncase
    nchecks=0
    maxerr=0.0_dp
    empty_ci=0
    infinite_ci=0
    do icase=1,ncase
        read(unit,*) n,m,np,na
        allocate(time(n),entry(n),event(n),reference(9,m))
        do i=1,n
            read(unit,*) time(i),event(i),entry(i)
        end do
        do j=1,m
            read(unit,*) reference(:,j)
        end do
        fit=survfunc_right(time,event,entry=entry)
        if (fit%status/=0) error stop 'KM fit failed'
        if (size(fit%surv_times)/=m) error stop 'Wrong event count'
        blog=fit%simultaneous_cb()
        barc=fit%simultaneous_cb(method=' HW ',transform='ARCSIN')
        if (blog%status/=0 .or. barc%status/=0) error stop 'Hall-Wellner bands failed'
        if (size(blog%lower)/=m .or. size(barc%lower)/=m) error stop 'Wrong band shape'
        do j=1,m
            call check('event time',fit%surv_times(j),reference(1,j))
            call check('risk count',real(fit%n_risk(j),dp),reference(2,j))
            call check('event count',real(fit%n_events(j),dp),reference(3,j))
            call check('survival',fit%surv_prob(j),reference(4,j))
            call check('SE',fit%surv_prob_se(j),reference(5,j))
            call check('log lower',blog%lower(j),reference(6,j))
            call check('log upper',blog%upper(j),reference(7,j))
            call check('arcsin lower',barc%lower(j),reference(8,j))
            call check('arcsin upper',barc%upper(j),reference(9,j))
            if (blog%defined(j) .neqv. ieee_is_finite(reference(6,j))) error stop 'Wrong band mask'
            if (barc%defined(j) .neqv. blog%defined(j)) error stop 'Inconsistent band masks'
            if (blog%defined(j)) then
                call check_band(blog,j,fit%surv_prob(j))
                call check_band(barc,j,fit%surv_prob(j))
            end if
        end do
        reversed=survfunc_right(time(n:1:-1),event(n:1:-1),entry=entry(n:1:-1))
        if (reversed%status/=0) error stop 'Reordered fit failed'
        do i=1,np
            read(unit,*) p,estimate
            call check('quantile',fit%quantile(p),estimate)
            if (ieee_is_finite(estimate)) then
                if (reversed%quantile(p)/=fit%quantile(p)) error stop 'Quantile not permutation invariant'
            else
                if (.not. ieee_is_nan(reversed%quantile(p))) error stop 'Reordered quantile should be NaN'
            end if
            do k=1,na
                do l=1,size(methods)
                    read(unit,*) a,lo,hi,accepted
                    ci=fit%quantile_ci(p,alpha=a,method=methods(l))
                    if (ci%status/=0) then
                        print *,ci%message
                        error stop 'Quantile CI failed'
                    end if
                    call check('CI lower',ci%lower,lo)
                    call check('CI upper',ci%upper,hi)
                    call check('CI accepted',real(ci%n_accepted,dp),real(accepted,dp))
                    if (ci%estimable .neqv. (accepted>0)) error stop 'Wrong CI estimable flag'
                    if (accepted==0) empty_ci=empty_ci+1
                    if (.not. ieee_is_finite(hi) .and. accepted>0) infinite_ci=infinite_ci+1
                end do
            end do
        end do
        deallocate(time,entry,event,reference)
    end do
    close(unit)

    ! Exact threshold and endpoint conventions, including failed-fit checks.
    fit=survfunc_right([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,1])
    icase=ncase+1
    if (fit%quantile(0.5_dp)/=3.0_dp) error stop 'Quantile threshold must be strict'
    if (fit%quantile(0.0_dp)/=1.0_dp) error stop 'Zero quantile convention'
    if (.not. ieee_is_nan(fit%quantile(1.0_dp))) error stop 'One quantile convention'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    if (.not. ieee_is_nan(fit%quantile(nan))) error stop 'NaN probability accepted'
    if (.not. ieee_is_nan(fit%quantile(-0.1_dp))) error stop 'Negative probability accepted'
    if (.not. ieee_is_nan(bad%quantile(0.5_dp))) error stop 'Unfitted quantile accepted'
    ci=bad%quantile_ci(0.5_dp)
    if (ci%status==0) error stop 'Unfitted quantile CI accepted'
    ci=fit%quantile_ci(0.0_dp)
    if (ci%status==0) error stop 'Endpoint quantile CI accepted'
    ci=fit%quantile_ci(0.5_dp,alpha=0.0_dp)
    if (ci%status==0) error stop 'Zero alpha accepted'
    ci=fit%quantile_ci(0.5_dp,alpha=nan)
    if (ci%status==0) error stop 'NaN alpha accepted'
    ci=fit%quantile_ci(0.5_dp,method='wrong')
    if (ci%status==0) error stop 'Unknown quantile CI method accepted'
    ci=fit%quantile_ci(0.5_dp,alpha=1.0e-30_dp,method=' CLOGLOG ')
    if (ci%status/=0 .or. .not. ci%estimable) error stop 'Very small alpha failed'
    blog=bad%simultaneous_cb()
    if (blog%status==0) error stop 'Unfitted band accepted'
    blog=fit%simultaneous_cb(alpha=0.10_dp)
    if (blog%status==0) error stop 'Non-95-percent Hall-Wellner accepted'
    blog=fit%simultaneous_cb(transform='wrong')
    if (blog%status==0) error stop 'Unknown band transformation accepted'
    blog=fit%simultaneous_cb(method='wrong')
    if (blog%status==0) error stop 'Unknown band method accepted'
    ! Extreme near-one survival: log-band intermediate exponent would overflow
    ! for the implied risk set of one billion, but final limits are well defined.
    fit=survfunc_right([1.0_dp,2.0_dp],[1,0])
    fit%n_risk(1)=1000000000
    fit%surv_prob(1)=1.0_dp-1.0e-9_dp
    fit%surv_prob_se(1)=fit%surv_prob(1)/sqrt(1.0e9_dp*(1.0e9_dp-1.0_dp))
    blog=fit%simultaneous_cb()
    if (blog%status/=0 .or. .not. blog%defined(1)) error stop 'Near-one log band failed'
    call check_band(blog,1,fit%surv_prob(1))
    call check('near-one lower',blog%lower(1),0.0_dp)
    call check('near-one upper',blog%upper(1),1.0_dp)
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' datasets; ',nchecks,' scalar comparisons; max scaled error ',maxerr
    print '(a,i0,a,i0)', 'Empty intervals: ',empty_ci,'; infinite upper bounds: ',infinite_ci
contains
    subroutine check(label,actual,expected)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        real(dp) :: err
        nchecks=nchecks+1
        if (ieee_is_nan(expected)) then
            if (ieee_is_nan(actual)) return
        else if (.not. ieee_is_finite(expected)) then
            if (.not. ieee_is_nan(actual)) then
                if (actual==expected) return
            end if
        else if (ieee_is_finite(actual)) then
            err=abs(actual-expected)/max(1.0_dp,abs(expected))
            maxerr=max(maxerr,err)
            if (err<=3.0e-12_dp) return
        end if
        print *, 'Case',icase,trim(label),actual,expected
        error stop 'Survival inference reference mismatch'
    end subroutine check

    subroutine check_band(b,j,s)
        type(surv_band_results), intent(in) :: b
        integer, intent(in) :: j
        real(dp), intent(in) :: s
        if (.not. ieee_is_finite(b%lower(j)) .or. .not. ieee_is_finite(b%upper(j))) error stop 'Nonfinite defined band'
        if (b%lower(j)<0.0_dp .or. b%upper(j)>1.0_dp) error stop 'Band outside probability range'
        if (b%lower(j)>s+1.0e-14_dp .or. b%upper(j)<s-1.0e-14_dp) error stop 'Band does not contain estimate'
    end subroutine check_band
end program test_survival_inference
