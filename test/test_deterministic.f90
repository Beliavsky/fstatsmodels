! SPDX-License-Identifier: MIT
program test_deterministic
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : deterministic_terms_result, deterministic_process_model, &
        deterministic_process, time_trend, seasonality, fourier_terms
    implicit none
    integer, parameter :: dp=real64
    type(deterministic_process_model) :: model
    type(deterministic_terms_result) :: r1,r2,r3
    integer :: unit,st,ncases,ic,kind,n,degree,con,seas,nfour,drop,phase,first, &
        steps,rstart,rstop,i,assertions
    real(dp) :: period,maxdiff
    character(len=512) :: path
    path='test/data/deterministic_reference_0192.txt'
    if (command_argument_count()>=1) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open deterministic reference fixture'
    read(unit,*,iostat=st) ncases
    if (st/=0.or.ncases<1) error stop 'Invalid fixture count'
    assertions=0
    maxdiff=0.0_dp
    do ic=1,ncases
        read(unit,*,iostat=st) kind,n,degree,con,seas,nfour,drop,phase,first,period,steps,rstart,rstop
        if (st/=0) error stop 'Invalid fixture header'
        select case(kind)
        case(1)
            model=deterministic_process(n,period,con==1,degree,seas==1,nfour,drop==1,phase)
            if (model%status/=0) then
                print *, 'Case',ic,' failed construction: ',trim(model%message)
                error stop 'Failed to construct deterministic process'
            end if
            r1=model%in_sample()
            r2=model%out_of_sample(steps)
            r3=model%range(rstart,rstop)
        case(2)
            r1=time_trend(n,degree,con==1,first)
        case(3)
            r1=seasonality(n,nint(period),phase,first)
        case(4)
            r1=fourier_terms(n,period,nfour,first)
        case default
            error stop 'Unknown reference case'
        end select
        call compare_matrix(r1,unit,ic,1,assertions,maxdiff)
        if (kind==1) then
            call compare_matrix(r2,unit,ic,2,assertions,maxdiff)
            call compare_matrix(r3,unit,ic,3,assertions,maxdiff)
        else
            call skip_expected_empty(unit)
            call skip_expected_empty(unit)
        end if
    end do
    close(unit)
    r1=time_trend(4,2,.true.)
    call require(r1%status==0,'TimeTrend status',assertions)
    call require(all(abs(r1%values(4,:)-[1.0_dp,4.0_dp,16.0_dp])<1.0e-14_dp),&
        'TimeTrend values',assertions)
    r1=seasonality(6,3,2)
    call require(r1%status==0,'Seasonality status',assertions)
    call require(r1%values(1,2)==1.0_dp,'Seasonality phase',assertions)
    r1=fourier_terms(4,4.0_dp,1)
    call require(r1%status==0,'Fourier status',assertions)
    call require(abs(r1%values(2,1)-1.0_dp)<1.0e-14_dp,'Fourier phase',assertions)
    model=deterministic_process(12,4.0_dp,.true.,1,.true.)
    call require(model%status==0,'Process status',assertions)
    r1=model%in_sample()
    call require(r1%status==0,'Process in_sample',assertions)
    call require(size(r1%values,2)==5,'Process column count',assertions)
    call require(trim(r1%names(3))=='s(2,4)','Seasonal column name',assertions)
    call require(all(r1%values(1,3:5)==0.0_dp),'Dummy reference period',assertions)
    r1=model%out_of_sample(3)
    call require(r1%status==0,'Forecast terms',assertions)
    call require(r1%values(1,2)==13.0_dp,'Trend continuation',assertions)
    r1=model%range(10,15)
    call require(r1%status==0,'Cross-boundary range',assertions)
    call require(size(r1%values,1)==6,'Range length',assertions)
    call require(r1%values(6,2)==15.0_dp,'Range continuation',assertions)
    model=deterministic_process(-1)
    call require(model%status/=0,'Bad nobs',assertions)
    r1=fourier_terms(10,3.0_dp,2)
    call require(r1%status/=0,'Bad Fourier order',assertions)
    r1=seasonality(10,4,5)
    call require(r1%status/=0,'Bad seasonal initial',assertions)
    r1=time_trend(-1)
    call require(r1%status/=0,'Bad trend nobs',assertions)
    model=deterministic_process(12,4.0_dp,.true.,0,.true.,1)
    call require(model%status/=0,'Mutually exclusive seasonal/Fourier',assertions)
    model=deterministic_process(12,4.0_dp,.true.,1,.true.)
    r1=model%range(0,3)
    call require(r1%status/=0,'Bad range',assertions)
    r1=model%out_of_sample(-1)
    call require(r1%status/=0,'Bad forecast steps',assertions)
    print '(a,i0,a,i0,a,es12.4)', 'PASS deterministic: cases=',ncases, &
        ', assertions=',assertions,', max scaled error=',maxdiff
contains
    subroutine compare_matrix(out,handle,case_no,section,nchecked,diff)
        type(deterministic_terms_result), intent(in) :: out !! Output from one deterministic algorithm.
        integer, intent(in) :: handle               !! Fixture file unit.
        integer, intent(in) :: case_no              !! Case number.
        integer, intent(in) :: section              !! 1=in-sample, 2=forecast, 3=range.
        integer, intent(inout) :: nchecked           !! Number of numerical/shape checks.
        real(dp), intent(inout) :: diff              !! Maximum scaled discrepancy.
        integer :: nr,nc,k,j,istat
        real(dp), allocatable :: expected(:,:)
        real(dp) :: err
        read(handle,*,iostat=istat) nr,nc
        if (istat/=0) error stop 'Invalid fixture matrix shape'
        if (out%status/=0) then
            print *,'Case',case_no,' part',section,trim(out%message)
            error stop 'New routine returned error'
        end if
        if (size(out%values,1)/=nr.or.size(out%values,2)/=nc) then
            print *,'Case',case_no,' part',section,' got',shape(out%values),' expected',nr,nc
            error stop 'Mismatched deterministic matrix size'
        end if
        allocate(expected(nr,nc))
        if (nc>0) then
            do k=1,nr
                read(handle,*,iostat=istat) expected(k,:)
                if (istat/=0) error stop 'Invalid fixture matrix row'
            end do
            if (.not.all(ieee_is_finite(out%values))) error stop 'Nonfinite deterministic regressor'
            do j=1,nc
                do k=1,nr
                    err=abs(out%values(k,j)-expected(k,j))/max(1.0_dp,abs(expected(k,j)))
                    diff=max(diff,err)
                    nchecked=nchecked+1
                    if (err>4.0e-11_dp) then
                        print *, 'Case/part/row/col',case_no,section,k,j
                        print *, 'Got,expected,error:',out%values(k,j),expected(k,j),err
                        error stop 'Deterministic numerical discrepancy'
                    end if
                end do
            end do
        end if
        nchecked=nchecked+2
    end subroutine compare_matrix

    subroutine skip_expected_empty(handle)
        integer, intent(in) :: handle !! Fixture file unit.
        integer :: nr,nc,istat
        read(handle,*,iostat=istat) nr,nc
        if (istat/=0 .or. nr/=0 .or. nc/=0) error stop 'Expected empty fixture matrix'
    end subroutine skip_expected_empty

    subroutine require(check,message,nchecked)
        logical, intent(in) :: check             !! Logical assertion.
        character(len=*), intent(in) :: message !! Failure description.
        integer, intent(inout) :: nchecked      !! Assertion counter.
        nchecked=nchecked+1
        if (.not.check) then
            print *, message
            error stop 'Deterministic assertion failed'
        end if
    end subroutine require
end program test_deterministic
