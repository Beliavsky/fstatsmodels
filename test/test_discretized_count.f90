program test_discretized_count
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : discretized_count, discretized_count_model, &
        discretized_count_quantile_results, count_distribution_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u, ios, n_cases, icase, fam, nc, nq, checks, i
    integer, allocatable :: counts(:)
    real(dp) :: shape, scale, off, maxdiff, value, tol, nan_value
    real(dp) :: probe_levels(3)=[0.1_dp,0.5_dp,0.9_dp]
    real(dp), allocatable :: expected_pmf(:), expected_cdf(:), expected_sf(:)
    real(dp), allocatable :: expected_ppf(:), expected_isf(:), levels(:)
    type(discretized_count_model) :: model
    type(count_distribution_results) :: result
    type(discretized_count_quantile_results) :: qres
    character(len=20) :: family

    checks=0
    maxdiff=0.0_dp
    tol=2.0e-11_dp
    open(newunit=u,file='test/data/discretized_count_reference.txt', &
        status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open DiscretizedCount references'
    read(u,*,iostat=ios) n_cases
    if (ios/=0 .or. n_cases/=400) error stop 'Invalid DiscretizedCount fixture header'
    do icase=1,n_cases
        read(u,*,iostat=ios) fam,shape,scale,off,nc,nq
        if (ios/=0 .or. nc<1 .or. nq<0) error stop 'Invalid fixture dimensions'
        allocate(counts(nc),expected_pmf(nc),expected_cdf(nc),expected_sf(nc), &
                 levels(nq),expected_ppf(nq),expected_isf(nq))
        read(u,*,iostat=ios) counts
        if (ios/=0) error stop 'Cannot read fixture counts'
        read(u,*,iostat=ios) expected_pmf
        if (ios/=0) error stop 'Cannot read fixture PMF'
        read(u,*,iostat=ios) expected_cdf
        if (ios/=0) error stop 'Cannot read fixture CDF'
        read(u,*,iostat=ios) expected_sf
        if (ios/=0) error stop 'Cannot read fixture SF'
        if (nq>0) then
            read(u,*,iostat=ios) levels
            read(u,*,iostat=ios) expected_ppf
            read(u,*,iostat=ios) expected_isf
        else
            call skip_record(u)
            call skip_record(u)
            call skip_record(u)
        end if
        if (ios/=0) error stop 'Cannot read fixture quantile values'
        select case(fam)
        case(1)
            family='expon'
            model=discretized_count(family,scale=scale,d_offset=off)
        case(2)
            family='gamma'
            model=discretized_count(family,[shape],scale,d_offset=off)
        case(3)
            family='weibull'
            model=discretized_count(family,[shape],scale,d_offset=off)
        case(4)
            family='lognorm'
            model=discretized_count(family,[shape],scale,d_offset=off)
        case default
            error stop 'Unknown fixture family'
        end select
        if (model%status/=0) then
            print *, icase,fam,trim(model%message)
            error stop 'Rejected a valid family'
        end if
        result=model%evaluate(counts)
        if (result%status/=0) then
            print *,icase,trim(result%message)
            error stop 'Cannot evaluate valid distribution'
        end if
        call check_vectors(result%pmf,expected_pmf,icase,'pmf')
        do i=1,size(result%pmf)
            if (result%pmf(i)>0.0_dp) then
                if (abs(result%logpmf(i)-log(result%pmf(i)))>tol) &
                    error stop 'log-PMF not consistent with PMF'
                checks=checks+1
            end if
        end do
        call check_vectors(result%cdf,expected_cdf,icase,'cdf')
        call check_vectors(result%sf,expected_sf,icase,'sf')
        if (nq>0) then
            qres=model%ppf(levels)
            if (qres%status/=0) then
                print *,icase,trim(qres%message)
                error stop 'PPF did not converge'
            end if
            call check_vectors(qres%values,expected_ppf,icase,'ppf')
            qres=model%isf(levels)
            if (qres%status/=0) error stop 'ISF did not converge'
            call check_vectors(qres%values,expected_isf,icase,'isf')
        end if
        deallocate(counts,expected_pmf,expected_cdf,expected_sf, &
                   levels,expected_ppf,expected_isf)
    end do
    close(u)

    ! A user-defined continuous CDF and SF can be supplied without an external dependency.
    model=discretized_count(exp_cdf,exp_sf,shape=[1.7_dp],scale=2.0_dp)
    if (model%status/=0) error stop 'Callback constructor rejected valid callbacks'
    result=model%evaluate([0,1,2,3])
    if (result%status/=0) error stop 'Callback distribution failed'
    do i=0,3
        value=exp(-real(i,dp)/(1.7_dp*2.0_dp))-&
              exp(-real(i+1,dp)/(1.7_dp*2.0_dp))
        if (abs(result%pmf(i+1)-value)>1.0e-12_dp) error stop 'Callback PMF mismatch'
        checks=checks+1
    end do
    qres=model%ppf([0.1_dp,0.5_dp,0.9_dp])
    if (qres%status/=0) error stop 'Callback PPF error'
    do i=1,3
        result=model%evaluate([int(qres%values(i))])
        if (result%cdf(1)<probe_levels(i)) error stop 'Invalid callback PPF'
        checks=checks+1
    end do
    qres=model%rvs(64)
    if (qres%status/=0 .or. size(qres%values)/=64) error stop 'Sampling failed'
    if (any(qres%values<0.0_dp)) error stop 'Invalid sampled count'
    checks=checks+64
    qres=model%ppf([0.0_dp,1.0_dp])
    if (qres%status/=0) error stop 'Quantile endpoint failure'
    if (qres%values(1)/=-1.0_dp) error stop 'PPF(0) should be -1'
    if (.not.(qres%values(2)>huge(1.0_dp))) error stop 'PPF(1) should be infinity'
    checks=checks+2
    qres=model%isf([1.0_dp,0.0_dp])
    if (qres%status/=0) error stop 'Inverse survival endpoint failure'
    if (qres%values(1)/=-1.0_dp) error stop 'ISF(1) should be -1'
    if (.not.(qres%values(2)>huge(1.0_dp))) error stop 'ISF(0) should be infinity'
    checks=checks+2
    model=discretized_count('gamma',shape=[1.5_dp],scale=-1.0_dp)
    if (model%status==0) error stop 'Negative scale accepted'
    model=discretized_count('gamma',shape=[-2.0_dp])
    if (model%status==0) error stop 'Negative shape accepted'
    model=discretized_count('unknown')
    if (model%status==0) error stop 'Unknown family accepted'
    model=discretized_count('gamma')
    if (model%status==0) error stop 'Missing shape accepted'
    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    model=discretized_count('gamma',shape=[nan_value])
    if (model%status==0) error stop 'NaN shape accepted'
    model=discretized_count('expon')
    qres=model%ppf([-0.1_dp])
    if (qres%status==0) error stop 'Negative probability accepted'
    qres=model%ppf([nan_value])
    if (qres%status==0) error stop 'NaN probability accepted'
    result=model%evaluate([0])
    if (result%status/=0) error stop 'Default exponential distribution failed'
    model=discretized_count('expon',max_count=2)
    qres=model%ppf([0.99_dp])
    if (qres%status==0) error stop 'Maximum quantile count ignored'
    checks=checks+9
    print '(a,i0,a,es12.4)', 'DiscretizedCount checks passed: ', checks, &
        '; maximum scaled difference = ',maxdiff

contains
    subroutine skip_record(unit)
        integer, intent(in) :: unit
        character(len=1000) :: str
        integer :: io
        read(unit,'(a)',iostat=io) str
        if (io/=0) error stop 'Missing empty quantile record'
    end subroutine skip_record

    subroutine check_vectors(actual,expected,case_id,quantity)
        real(dp), intent(in) :: actual(:), expected(:)
        integer, intent(in) :: case_id
        character(len=*), intent(in) :: quantity
        real(dp) :: diff
        if (size(actual)/=size(expected)) error stop 'Bad result length'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite result'
        diff=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxdiff=max(maxdiff,diff)
        if (diff>tol) then
            print *, 'DiscretizedCount mismatch:',quantity,case_id,' diff ',diff
            print *, ' actual ',actual
            print *, ' expected ',expected
            error stop 'Reference mismatch'
        end if
        checks=checks+size(actual)
    end subroutine check_vectors

    function exp_cdf(x,shape,scale) result(probability)
        real(dp), intent(in) :: x,shape(:),scale
        real(dp) :: probability
        probability=0.0_dp
        if (x>0.0_dp) probability=1.0_dp-exp(-x/(shape(1)*scale))
    end function exp_cdf

    function exp_sf(x,shape,scale) result(probability)
        real(dp), intent(in) :: x,shape(:),scale
        real(dp) :: probability
        probability=1.0_dp
        if (x>0.0_dp) probability=exp(-x/(shape(1)*scale))
    end function exp_sf
end program test_discretized_count
