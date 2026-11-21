program test_empirical_distribution
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels, only : step_function, stepfunction, step_function_results, &
        ecdf, ecdf_discrete, ecdfdiscrete, monotone_fn_inverter, &
        monotone_inverse_grid, monotone_inverse_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, kind, n, nq, side_code, case_id, cases, i, checks
    real(dp) :: ival, diff, maxdiff
    real(dp), allocatable :: x(:), y(:), query(:), expected(:), actual(:)
    character(len=5) :: side
    character(len=256) :: file_path
    type(step_function_results) :: step
    type(monotone_inverse_results) :: inv

    file_path='test/data/empirical_distribution_reference.txt'
    if (command_argument_count()>=1) call get_command_argument(1,file_path)
    open(newunit=unit,file=trim(file_path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing empirical-distribution reference fixture'
    read(unit,*,iostat=ios) cases
    if (ios/=0 .or. cases<=0) error stop 'Invalid empirical-distribution fixture header'
    checks=0
    maxdiff=0.0_dp
    do case_id=1,cases
        read(unit,*,iostat=ios) kind,n,nq,side_code,ival
        if (ios/=0 .or. n<=0 .or. nq<=0) error stop 'Invalid fixture case header'
        allocate(x(n),y(n),query(nq),expected(nq),actual(nq))
        read(unit,*,iostat=ios) x
        if (ios/=0) error stop 'Cannot read x grid'
        read(unit,*,iostat=ios) y
        if (ios/=0) error stop 'Cannot read y/weights'
        read(unit,*,iostat=ios) query
        if (ios/=0) error stop 'Cannot read query'
        read(unit,*,iostat=ios) expected
        if (ios/=0) error stop 'Cannot read expected values'
        side='left'
        if (side_code==1) side='right'
        select case(kind)
        case(1)
            step=step_function(x,y,ival=ival,side=side)
        case(8)
            step=step_function(x,y,ival=ival,sorted=.true.,side=side)
        case(2)
            step=ecdf(x,side=side)
        case(3)
            step=ecdf_discrete(x,side=side)
        case(4)
            step=ecdf_discrete(x,freq_weights=y,side=side)
        case(5)
            inv=monotone_inverse_grid(x,y)
        case(6)
            inv=monotone_fn_inverter(cubic_function,x)
        case(7)
            inv=monotone_fn_inverter(decreasing_function,x)
        case default
            error stop 'Unrecognized empirical-distribution case kind'
        end select
        if (kind==5 .or. kind==6 .or. kind==7) then
            if (inv%status/=0) then
                print *, 'Inverse case status failure', case_id, trim(inv%message)
                error stop 'Inverse not initialized'
            end if
            actual=inv%evaluate(query)
        else
            if (step%status/=0) then
                print *, 'Step case status failure', case_id, trim(step%message)
                error stop 'Step not initialized'
            end if
            actual=step%evaluate(query)
            if (size(step%x)/=size(step%y)) error stop 'Step grid size mismatch'
            if (any(step%y<min(ival,-100.0_dp)) .and. kind==1) &
                error stop 'Unreasonable step height'
        end if
        do i=1,nq
            diff=abs(actual(i)-expected(i))
            if (diff>2.0e-11_dp*(1.0_dp+abs(expected(i)))) then
                print *, 'Mismatch: case/kind/query',case_id,kind,i
                print *, 'Got, expected, query:',actual(i),expected(i),query(i)
                error stop 'Empirical-distribution reference mismatch'
            end if
            maxdiff=max(maxdiff,diff)
            checks=checks+1
        end do
        if (kind==5 .or. kind==6 .or. kind==7) then
            if (abs(inv%value(query(1))-expected(1))>2.0e-11_dp) &
                error stop 'Inverse scalar overload mismatch'
        else
            if (abs(step%value(query(1))-expected(1))>2.0e-11_dp) &
                error stop 'Step scalar overload mismatch'
        end if
        checks=checks+1
        deallocate(x,y,query,expected,actual)
    end do
    close(unit)

    ! Direct tests of Python boundary conventions and alias entry points.
    step=stepfunction([1.0_dp,2.0_dp,3.0_dp],[4.0_dp,5.0_dp,6.0_dp])
    if (step%status/=0) error stop 'stepfunction alias not exported'
    if (step%value(2.0_dp)/=4.0_dp) error stop 'StepFunction defaults to left side'
    if (step%value(2.5_dp)/=5.0_dp) error stop 'StepFunction right-limit mismatch'
    if (step%value(-2.0_dp)/=0.0_dp) error stop 'StepFunction initial value mismatch'
    step=ecdf([3.0_dp,3.0_dp,1.0_dp,4.0_dp])
    if (abs(step%value(3.0_dp)-0.75_dp)>1.0e-14_dp) &
        error stop 'ECDF right-side duplicate handling mismatch'
    step=ecdf([3.0_dp,3.0_dp,1.0_dp,4.0_dp],side='left')
    if (abs(step%value(3.0_dp)-0.25_dp)>1.0e-14_dp) &
        error stop 'ECDF left-side duplicate handling mismatch'
    step=ecdfdiscrete([1.0_dp,2.0_dp],[1.0_dp,3.0_dp])
    if (abs(step%value(1.0_dp)-0.25_dp)>1.0e-14_dp) &
        error stop 'ECDFDiscrete alias mismatch'
    if (any(abs(step%evaluate(reshape([0.0_dp,1.0_dp,2.0_dp,3.0_dp],[2,2])) &
        - reshape([0.0_dp,0.25_dp,1.0_dp,1.0_dp],[2,2]))>1.0e-14_dp)) &
        error stop 'StepFunction matrix overload mismatch'
    checks=checks+7

    ! Invalid input and interpolation-domain checks.
    step=step_function([1.0_dp],[2.0_dp,3.0_dp])
    if (step%status==0) error stop 'Step shape mismatch not rejected'
    step=step_function([1.0_dp],[2.0_dp],side='bad')
    if (step%status==0) error stop 'Invalid step side not rejected'
    step=step_function([2.0_dp,1.0_dp],[2.0_dp,3.0_dp],sorted=.true.)
    if (step%status==0) error stop 'Unsorted input not rejected'
    step=ecdf([real(dp)::])
    if (step%status==0) error stop 'Empty ECDF not rejected'
    step=ecdf_discrete([1.0_dp,2.0_dp],freq_weights=[0.0_dp,0.0_dp])
    if (step%status==0) error stop 'Zero total weight not rejected'
    step=ecdf_discrete([1.0_dp,2.0_dp],freq_weights=[1.0_dp,-1.0_dp])
    if (step%status==0) error stop 'Negative weight not rejected'
    inv=monotone_inverse_grid([1.0_dp,2.0_dp],[1.0_dp,1.0_dp])
    if (inv%status==0) error stop 'Repeated inverse function values not rejected'
    inv=monotone_inverse_grid([1.0_dp,2.0_dp,3.0_dp],[1.0_dp,4.0_dp,9.0_dp])
    if (inv%status/=0) error stop 'Valid inverse rejected'
    if (.not.ieee_is_nan(inv%value(-10.0_dp))) error stop 'Out-of-domain inverse must return NaN'
    checks=checks+9
    print '(a,i0,a,i0,a,es12.4)', 'PASSED ',cases, &
        ' empirical-distribution datasets, ',checks,' checks; maximum absolute difference ',maxdiff

contains

    function cubic_function(value) result(yval)
        real(dp), intent(in) :: value  !! callback input
        real(dp) :: yval
        yval=value**3+2.0_dp*value
    end function cubic_function

    function decreasing_function(value) result(yval)
        real(dp), intent(in) :: value  !! callback input
        real(dp) :: yval
        yval=-exp(value)
    end function decreasing_function

end program test_empirical_distribution
