program test_pccf
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : pccf, pccf_result, pccf_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, ncases, icase, n, h, requested, meth_id, j, stat, check_count, status
    real(dp) :: alpha, maxdiff, difference, tolerance
    real(dp), allocatable :: x(:), y(:), expected(:), expected_ci(:,:), actual(:), ci(:,:), flat(:)
    type(pccf_results) :: result
    character(len=16), parameter :: methods(8) = [character(len=16) :: &
        'ywm', 'yw', 'ols', 'ywmle', 'yw_adjusted', 'yw_mle', 'ywa', 'ywadjusted']
    character(len=512) :: fname
    fname='test/fixtures/pccf_reference.dat'
    ios=0
    if (command_argument_count()>=1) call get_command_argument(1,fname,status=ios)
    if (ios/=0 .or. len_trim(fname)==0) error stop 'Usage: test_pccf REFERENCE_PATH'
    open(newunit=unit,file=trim(fname),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open PCCF reference data'
    read(unit,*) ncases
    check_count=0
    maxdiff=0.0_dp
    do icase=1,ncases
        read(unit,*) n,h,requested,meth_id,alpha
        allocate(x(n),y(n),expected(h))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) expected
        if (alpha>0.0_dp) then
            allocate(expected_ci(h,2),flat(2*h))
            ! Python emits the (h,2) matrix in row-major order.
            read(unit,*) flat
            do j=1,h
                expected_ci(j,1)=flat(2*j-1)
                expected_ci(j,2)=flat(2*j)
            end do
            deallocate(flat)
        end if
        if (requested==-1) then
            if (alpha>0.0_dp) then
                result=pccf_result(x,y,method=methods(meth_id),alpha=alpha)
            else
                result=pccf_result(x,y,method=methods(meth_id))
            end if
        else
            if (alpha>0.0_dp) then
                result=pccf_result(x,y,nlags=requested,method=methods(meth_id),alpha=alpha)
            else
                result=pccf_result(x,y,nlags=requested,method=methods(meth_id))
            end if
        end if
        if (result%nlags /= h .or. size(result%values)/=h) then
            print *, 'case',icase,'unexpected lag count',result%nlags,h
            error stop 1
        end if
        if (result%status==1 .or. result%status==2) then
            print *, 'case',icase,'unexpected invalid status',result%message
            error stop 2
        end if
        do j=1,h
            call compare(result%values(j),expected(j),icase,j,'pccf')
            if (allocated(expected_ci)) then
                call compare(result%confint(j,1),expected_ci(j,1),icase,j,'lower')
                call compare(result%confint(j,2),expected_ci(j,2),icase,j,'upper')
            end if
        end do
        if (mod(icase,31)==0) then
            if (requested==-1) then
                if (alpha>0.0_dp) then
                    actual=pccf(x,y,method=methods(meth_id),alpha=alpha,status=stat,confint=ci)
                else
                    actual=pccf(x,y,method=methods(meth_id),status=stat)
                end if
            else
                if (alpha>0.0_dp) then
                    actual=pccf(x,y,nlags=requested,method=methods(meth_id),alpha=alpha,status=stat,confint=ci)
                else
                    actual=pccf(x,y,nlags=requested,method=methods(meth_id),status=stat)
                end if
            end if
            if (stat /= result%status .or. size(actual)/=h) error stop 'pccf facade has wrong status or length'
            do j=1,h
                call compare(actual(j),result%values(j),icase,j,'array')
            end do
            if (allocated(expected_ci)) then
                if (.not.allocated(ci)) error stop 'missing facade confint'
                do j=1,h
                    call compare(ci(j,1),result%confint(j,1),icase,j,'array lower')
                    call compare(ci(j,2),result%confint(j,2),icase,j,'array upper')
                end do
            else
                if (allocated(ci)) error stop 'unexpected confint when alpha omitted'
            end if
            if (allocated(ci)) deallocate(ci)
            if (allocated(actual)) deallocate(actual)
        end if
        deallocate(x,y,expected)
        if (allocated(expected_ci)) deallocate(expected_ci)
    end do
    close(unit)
    block
        real(dp) :: vec(4), nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        vec=[1.0_dp,2.0_dp,3.0_dp,4.0_dp]
        result=pccf_result(vec,vec(1:3),nlags=1)
        if (result%status/=1) error stop 'mismatched lengths not rejected'
        result=pccf_result(vec,vec,nlags=3)
        if (result%status/=1) error stop 'too many lags not rejected'
        result=pccf_result(vec,vec,nlags=0)
        if (result%status/=1) error stop 'zero lag not rejected'
        result=pccf_result(vec,vec,nlags=1,method='bad')
        if (result%status/=2) error stop 'bad method not rejected'
        result=pccf_result(vec,vec,nlags=1,alpha=0.0_dp)
        if (result%status/=2) error stop 'invalid alpha not rejected'
        vec(3)=nan
        result=pccf_result(vec,vec,nlags=1)
        if (result%status/=1) error stop 'NaNs not rejected'
    end block
    print '(a,i0,a,i0,a,es13.5)', 'PCCF datasets=',ncases,' checks=',check_count,' maxscaled=',maxdiff
contains
    subroutine compare(value,reference,case_id,lag,label)
        real(dp), intent(in) :: value       !! computed value
        real(dp), intent(in) :: reference   !! Python-reference value
        integer, intent(in) :: case_id     !! fixture index
        integer, intent(in) :: lag         !! lag index
        character(len=*), intent(in) :: label !! comparison name
        if (ieee_is_nan(reference)) then
            if (.not.ieee_is_nan(value)) then
                print *, case_id,lag,label,'expected NaN got',value
                error stop 3
            end if
        else
            if (ieee_is_nan(value)) then
                print *, case_id,lag,label,'unexpected NaN',reference
                error stop 4
            end if
            difference=abs(value-reference)/(1.0_dp+abs(reference))
            maxdiff=max(maxdiff,difference)
            tolerance=4.0e-9_dp
            if (difference>tolerance) then
                print *, case_id,lag,label,'actual=',value,'reference=',reference,'difference=',difference
                error stop 5
            end if
        end if
        check_count=check_count+1
    end subroutine compare
end program test_pccf
