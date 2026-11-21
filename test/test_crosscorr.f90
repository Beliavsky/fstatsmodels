! SPDX-License-Identifier: MIT
program test_crosscorr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : ccovf, ccf, ccf_result, ccf_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: x(:), y(:), expected_cov(:), expected_ccf(:), actual_cov(:), actual(:)
    real(dp), allocatable :: expected_bounds(:,:), actual_bounds(:,:), flat(:), direct(:)
    real(dp) :: alpha, dummy, nan, max_diff
    integer :: unit, ios, ncase, icase, n, m, h, iadj, idemean, ifft, expected_status, status, j, checks
    logical :: adjusted, demean, fft
    type(ccf_results) :: result
    character(len=512) :: fixture

    fixture='test/fixtures/crosscorr_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,fixture)
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'cannot open cross-correlation reference file'
    read(unit,*) ncase
    checks=0
    max_diff=0.0_dp
    do icase=1,ncase
        read(unit,*) n,m,h,iadj,idemean,ifft,alpha,expected_status
        adjusted=iadj==1
        demean=idemean==1
        fft=ifft==1
        allocate(x(n),y(m),expected_cov(n),expected_ccf(h))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) expected_cov
        if (h>0) then
            read(unit,*) expected_ccf
        else
            read(unit,*) dummy
        end if
        if (alpha>0.0_dp) then
            allocate(flat(2*h),expected_bounds(h,2))
            if (h>0) then
                read(unit,*) flat
            else
                read(unit,*) dummy
            end if
            do j=1,h
                expected_bounds(j,1)=flat(2*j-1)
                expected_bounds(j,2)=flat(2*j)
            end do
            deallocate(flat)
        end if
        actual_cov=ccovf(x,y,adjusted=adjusted,demean=demean,fft=fft,status=status)
        if (status/=0 .or. size(actual_cov)/=n) then
            print *, 'case',icase,'wrong ccovf status or length',status,size(actual_cov)
            error stop 1
        end if
        do j=1,n
            call compare(actual_cov(j),expected_cov(j),icase,j,'ccovf')
        end do
        if (alpha>0.0_dp) then
            result=ccf_result(x,y,adjusted=adjusted,fft=fft,nlags=h,alpha=alpha)
        else
            result=ccf_result(x,y,adjusted=adjusted,fft=fft,nlags=h)
        end if
        if (result%status/=expected_status .or. size(result%values)/=h .or. result%nlags/=h) then
            print *, 'case',icase,'wrong ccf status or size',result%status,expected_status, &
                size(result%values),h,trim(result%message)
            error stop 2
        end if
        if (result%nobs_x/=n .or. result%nobs_y/=m .or. (result%adjusted .neqv. adjusted)) &
            error stop 'incorrect result metadata'
        checks=checks+4
        do j=1,h
            call compare(result%values(j),expected_ccf(j),icase,j,'ccf')
        end do
        if (alpha>0.0_dp) then
            if (.not.allocated(result%confint)) error stop 'missing ccf confidence intervals'
            if (any(shape(result%confint)/=[h,2])) error stop 'bad confidence interval shape'
            do j=1,h
                call compare(result%confint(j,1),expected_bounds(j,1),icase,j,'lower bound')
                call compare(result%confint(j,2),expected_bounds(j,2),icase,j,'upper bound')
            end do
        else
            if (allocated(result%confint)) error stop 'unexpected confidence interval'
        end if
        if (mod(icase,19)==0) then
            if (alpha>0.0_dp) then
                actual=ccf(x,y,adjusted=adjusted,fft=fft,nlags=h,alpha=alpha,status=status,confint=actual_bounds)
            else
                actual=ccf(x,y,adjusted=adjusted,fft=fft,nlags=h,status=status,confint=actual_bounds)
            end if
            if (status/=result%status .or. size(actual)/=h) error stop 'array facade status mismatch'
            do j=1,h
                call compare(actual(j),result%values(j),icase,j,'array facade')
            end do
            if (alpha>0.0_dp) then
                if (.not.allocated(actual_bounds)) error stop 'array facade missing confidence intervals'
                do j=1,h
                    call compare(actual_bounds(j,1),result%confint(j,1),icase,j,'array lower')
                    call compare(actual_bounds(j,2),result%confint(j,2),icase,j,'array upper')
                end do
                deallocate(actual_bounds)
            else
                if (allocated(actual_bounds)) error stop 'facade returned unrequested bounds'
            end if
            deallocate(actual)
        end if
        if (mod(icase,31)==0) then
            direct=ccovf(x,y,adjusted=adjusted,demean=demean,fft=.not.fft,status=status)
            if (status/=0) error stop 'direct-versus-FFT status'
            do j=1,n
                call compare(direct(j),expected_cov(j),icase,j,'FFT/direct parity')
            end do
            deallocate(direct)
        end if
        deallocate(x,y,expected_cov,expected_ccf,actual_cov)
        if (allocated(expected_bounds)) deallocate(expected_bounds)
    end do
    close(unit)

    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    result=ccf_result([1.0_dp,2.0_dp],[2.0_dp,1.0_dp],nlags=-1)
    if (result%status/=1 .or. size(result%values)/=0) error stop 'negative nlags not rejected'
    result=ccf_result([1.0_dp,2.0_dp],[2.0_dp,1.0_dp],nlags=3)
    if (result%status/=1) error stop 'excess nlags not rejected'
    result=ccf_result([1.0_dp,2.0_dp],[2.0_dp,1.0_dp],alpha=1.0_dp)
    if (result%status/=2) error stop 'invalid alpha not rejected'
    result=ccf_result([1.0_dp,2.0_dp],[2.0_dp,1.0_dp],alpha=nan)
    if (result%status/=2) error stop 'NaN alpha not rejected'
    result=ccf_result([real(dp)::],[1.0_dp,2.0_dp])
    if (result%status/=1) error stop 'empty x not rejected'
    result=ccf_result([1.0_dp,2.0_dp],[real(dp)::])
    if (result%status/=1) error stop 'empty y not rejected'
    result=ccf_result([1.0_dp,nan],[3.0_dp,4.0_dp])
    if (result%status/=1 .or. .not.all(ieee_is_nan(result%values))) error stop 'nonfinite ccf not rejected'
    actual_cov=ccovf([1.0_dp,nan],[3.0_dp,4.0_dp],status=status)
    if (status/=1 .or. .not.all(ieee_is_nan(actual_cov))) error stop 'nonfinite ccovf not rejected'
    actual=ccf([1.0_dp,2.0_dp,3.0_dp],[2.0_dp,4.0_dp,7.0_dp],status=status)
    if (status/=0 .or. size(actual)/=3) error stop 'default nlags failed'
    actual=ccf([1.0_dp,2.0_dp,3.0_dp],[2.0_dp,4.0_dp,7.0_dp],nlags=0,status=status)
    if (status/=0 .or. size(actual)/=0) error stop 'zero nlags failed'

    print '(a,i0,a,i0,a,es12.4)', &
        'Cross-correlation reference cases PASS: ',ncase,', checks: ',checks,', max scaled diff: ',max_diff
contains
    subroutine compare(value, reference, case_id, pos, what)
        real(dp), intent(in) :: value      !! Fortran computed result
        real(dp), intent(in) :: reference  !! Python reference value
        integer, intent(in) :: case_id    !! fixture case index
        integer, intent(in) :: pos        !! lag / value index
        character(len=*), intent(in) :: what !! comparison label
        real(dp) :: diff
        checks=checks+1
        if (ieee_is_nan(reference)) then
            if (.not.ieee_is_nan(value)) then
                print *, 'case',case_id,'lag',pos,trim(what),'expected NaN',value
                error stop 10
            end if
        else if (.not.ieee_is_finite(value) .or. .not.ieee_is_finite(reference)) then
            print *, 'case',case_id,'lag',pos,trim(what),'invalid finite reference',value,reference
            error stop 11
        else
            diff=abs(value-reference)/(1.0_dp+abs(reference))
            max_diff=max(max_diff,diff)
            if (diff>3.0e-9_dp) then
                print *, 'case',case_id,'lag',pos,trim(what),'expected, actual, scaled error:',reference,value,diff
                error stop 12
            end if
        end if
    end subroutine compare
end program test_crosscorr
