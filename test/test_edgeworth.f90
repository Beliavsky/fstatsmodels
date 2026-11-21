program test_edgeworth
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : expanded_normal, cumulant_from_moments, &
        edgeworth_normal_distribution, edgeworth_evaluation_result
    implicit none
    integer, parameter :: dp = real64
    integer :: u, ios, count, id, n, nx, checks, cumulant_cases, ierr
    real(dp), allocatable :: cum(:), x(:), e_pdf(:), e_cdf(:), e_sf(:), moments(:)
    real(dp) :: expected, observed, maxdiff, nanvalue
    type(edgeworth_normal_distribution) :: model
    type(edgeworth_evaluation_result) :: pdf, cdf, sf

    maxdiff = 0.0_dp
    checks = 0
    open(newunit=u,file='test/data/edgeworth_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open Edgeworth reference file'
    read(u,*,iostat=ios) count
    if (ios/=0 .or. count<1) error stop 'Invalid Edgeworth fixture header'
    do id = 1, count
        read(u,*,iostat=ios) n,nx
        if (ios/=0 .or. n<2 .or. n>6 .or. nx<1) error stop 'Invalid Edgeworth case dimensions'
        allocate(cum(n),x(nx),e_pdf(nx),e_cdf(nx),e_sf(nx))
        read(u,*,iostat=ios) cum
        if (ios/=0) error stop 'Missing cumulants'
        read(u,*,iostat=ios) x
        if (ios/=0) error stop 'Missing x'
        read(u,*,iostat=ios) e_pdf
        if (ios/=0) error stop 'Missing PDF reference'
        read(u,*,iostat=ios) e_cdf
        if (ios/=0) error stop 'Missing CDF reference'
        read(u,*,iostat=ios) e_sf
        if (ios/=0) error stop 'Missing survival reference'
        model = expanded_normal(cum)
        if (model%status/=0) then
            print *, 'Bad Edgeworth case',id,trim(model%message)
            error stop 'Valid Edgeworth cumulants rejected'
        end if
        pdf = model%pdf(x)
        cdf = model%cdf(x)
        sf = model%sf(x)
        call check_values(pdf,e_pdf,'PDF',id,checks,maxdiff)
        call check_values(cdf,e_cdf,'CDF',id,checks,maxdiff)
        call check_values(sf,e_sf,'SF',id,checks,maxdiff)
        if (maxval(abs(cdf%values + sf%values - 1.0_dp))>2.0e-12_dp) then
            error stop 'CDF and SF must sum to one'
        end if
        checks = checks+nx
        deallocate(cum,x,e_pdf,e_cdf,e_sf)
    end do
    close(u)

    open(newunit=u,file='test/data/edgeworth_cumulant_reference.txt', &
         status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open cumulant reference file'
    read(u,*,iostat=ios) cumulant_cases
    if (ios/=0 .or. cumulant_cases<1) error stop 'Invalid cumulant fixture header'
    do id = 1, cumulant_cases
        read(u,*,iostat=ios) n
        if (ios/=0 .or. n<1 .or. n>40) error stop 'Invalid cumulant case order'
        allocate(moments(n))
        read(u,*,iostat=ios) moments
        if (ios/=0) error stop 'Missing cumulant moments'
        read(u,*,iostat=ios) expected
        if (ios/=0) error stop 'Missing cumulant reference'
        observed = cumulant_from_moments(moments,n,ierr)
        if (ierr/=0) error stop 'Valid moments rejected'
        maxdiff = max(maxdiff,abs(observed-expected)/(1.0_dp+abs(expected)))
        if (abs(observed-expected)>2.0e-10_dp*(1.0_dp+abs(expected))) then
            print *, 'Bad cumulant case',id,' expected=',expected,' observed=',observed
            error stop 'Cumulant mismatch'
        end if
        checks=checks+1
        deallocate(moments)
    end do
    close(u)

    ! Extended cumulant recurrence: κ5 and κ6 of N(0,1) must be zero.
    observed = cumulant_from_moments([0.0_dp,1.0_dp,0.0_dp,3.0_dp,0.0_dp],5,ierr)
    if (ierr/=0 .or. abs(observed)>1.0e-12_dp) error stop 'Fifth cumulant not zero'
    observed = cumulant_from_moments([0.0_dp,1.0_dp,0.0_dp,3.0_dp,0.0_dp,15.0_dp],6,ierr)
    if (ierr/=0 .or. abs(observed)>1.0e-12_dp) error stop 'Sixth cumulant not zero'
    checks=checks+2

    ! Input-validation and tail-limit tests.
    model = expanded_normal([0.0_dp])
    if (model%status==0) error stop 'Too few cumulants not rejected'
    pdf = model%pdf([0.0_dp])
    if (pdf%status==0) error stop 'Uninitialized model accepted'
    model = expanded_normal([0.0_dp,-1.0_dp])
    if (model%status==0) error stop 'Negative variance accepted'
    model = expanded_normal([0.0_dp,0.0_dp])
    if (model%status==0) error stop 'Zero variance accepted'
    model = expanded_normal([0.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp])
    if (model%status==0) error stop 'Seventh cumulant unexpectedly supported'
    nanvalue = ieee_value(0.0_dp,ieee_quiet_nan)
    model = expanded_normal([0.0_dp,1.0_dp,nanvalue])
    if (model%status==0) error stop 'Nonfinite cumulant accepted'
    model = expanded_normal([0.0_dp,1.0_dp])
    pdf = model%pdf([nanvalue])
    if (pdf%status==0) error stop 'Nonfinite evaluation point accepted'
    cdf = model%cdf([-1.0e50_dp,1.0e50_dp])
    if (cdf%status/=0) error stop 'CDF tail evaluation failed'
    if (maxval(abs(cdf%values - [0.0_dp,1.0_dp]))>1.0e-14_dp) &
        error stop 'CDF tails incorrect'
    sf = model%sf([-1.0e50_dp,1.0e50_dp])
    if (sf%status/=0) error stop 'SF tail evaluation failed'
    if (maxval(abs(sf%values - [1.0_dp,0.0_dp]))>1.0e-14_dp) &
        error stop 'SF tails incorrect'
    observed = cumulant_from_moments([1.0_dp],2,ierr)
    if (ierr==0) error stop 'Insufficient moments accepted'
    observed = cumulant_from_moments([1.0_dp],0,ierr)
    if (ierr==0) error stop 'Zero cumulant order accepted'
    checks=checks+10

    print '(a,i0,a,i0,a,i0,a,es13.5)', 'EDGEWORTH PASSED: expansion cases=',count, &
        ', cumulant cases=',cumulant_cases, ', checks=',checks, &
        ', max scaled discrepancy=',maxdiff
contains
    subroutine check_values(actual,reference,what,id,checks,maxdiff)
        type(edgeworth_evaluation_result), intent(in) :: actual  !! Fortran calculated evaluations
        real(dp), intent(in) :: reference(:)                 !! Python reference evaluations
        character(len=*), intent(in) :: what                 !! Evaluation kind for diagnostic
        integer, intent(in) :: id                            !! Dataset index for diagnostic
        integer, intent(inout) :: checks                      !! Running assertion count
        real(dp), intent(inout) :: maxdiff                   !! Maximum scaled discrepancy seen
        real(dp) :: diff
        integer :: i
        if (actual%status/=0) then
            print *, trim(what),id,trim(actual%message)
            error stop 'Edgeworth evaluation returned an error'
        end if
        if (size(actual%values)/=size(reference)) error stop 'Incorrect evaluation shape'
        do i=1,size(reference)
            diff=abs(actual%values(i)-reference(i))/(1.0_dp+abs(reference(i)))
            maxdiff=max(maxdiff,diff)
            if (diff>2.0e-10_dp) then
                print *,trim(what),' case=',id,' index=',i,' expected=',reference(i), &
                    ' actual=',actual%values(i),' diff=',diff
                error stop 'Edgeworth reference mismatch'
            end if
            checks=checks+1
        end do
    end subroutine check_values
end program test_edgeworth
