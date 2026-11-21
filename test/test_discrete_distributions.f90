program test_discrete_distributions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : count_distribution_results, genpoisson_p, &
        truncatedpoisson, truncatednegbin, zipoisson, zigenpoisson, zinegbin
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, family, ncases, case_id, n, j, truncation, checks
    integer, allocatable :: k(:)
    real(dp), allocatable :: ref_pmf(:), ref_cdf(:)
    real(dp) :: mu, alpha, p, w, diff, maxdiff, tol
    type(count_distribution_results) :: result
    character(len=256) :: filepath

    filepath='test/data/discrete_distribution_reference.txt'
    call get_command_argument(1,filepath,status=ios)
    if (ios/=0 .or. len_trim(filepath)==0) filepath='test/data/discrete_distribution_reference.txt'
    open(newunit=unit,file=trim(filepath),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing discrete-distribution reference fixture'
    read(unit,*,iostat=ios) ncases
    if (ios/=0 .or. ncases<1) error stop 'Bad discrete-distribution reference header'
    checks=0
    maxdiff=0.0_dp
    tol=2.0e-11_dp
    do case_id=1,ncases
        read(unit,*,iostat=ios) family,n,mu,alpha,p,w,truncation
        if (ios/=0 .or. n<1) error stop 'Bad discrete-distribution case header'
        allocate(k(n),ref_pmf(n),ref_cdf(n))
        do j=1,n
            read(unit,*,iostat=ios) k(j),ref_pmf(j),ref_cdf(j)
            if (ios/=0) error stop 'Bad discrete-distribution reference row'
        end do
        select case(family)
        case(1)
            result=genpoisson_p(k,mu,alpha,p)
        case(2)
            result=truncatedpoisson(k,mu,truncation)
        case(3)
            result=truncatednegbin(k,mu,alpha,p,truncation)
        case(4)
            result=zipoisson(k,mu,w)
        case(5)
            result=zigenpoisson(k,mu,alpha,p,w)
        case(6)
            result=zinegbin(k,mu,alpha,p,w)
        case default
            error stop 'Unknown reference distribution'
        end select
        if (result%status/=0) then
            print *, 'Case status failure:',case_id,trim(result%message)
            error stop 'Distribution evaluation failed'
        end if
        do j=1,n
            diff=abs(result%pmf(j)-ref_pmf(j))
            maxdiff=max(maxdiff,diff)
            if (diff>tol*(1.0_dp+abs(ref_pmf(j)))) then
                print *, 'PMF case/family/k:',case_id,family,k(j)
                print *, 'Got/expected:',result%pmf(j),ref_pmf(j)
                error stop 'Probability mass mismatch'
            end if
            checks=checks+1
            diff=abs(result%cdf(j)-ref_cdf(j))
            maxdiff=max(maxdiff,diff)
            if (diff>tol*(1.0_dp+abs(ref_cdf(j)))) then
                print *, 'CDF case/family/k:',case_id,family,k(j)
                print *, 'Got/expected:',result%cdf(j),ref_cdf(j)
                error stop 'Cumulative probability mismatch'
            end if
            checks=checks+1
            if (abs(result%cdf(j)+result%sf(j)-1.0_dp)>tol) &
                error stop 'Survival function complement mismatch'
            checks=checks+1
            if (result%pmf(j)>1.0e-200_dp) then
                if (.not.ieee_is_finite(result%logpmf(j))) error stop 'Log PMF unexpectedly infinite'
                if (abs(exp(result%logpmf(j))-result%pmf(j))>tol) &
                    error stop 'Log PMF inconsistency'
            end if
            checks=checks+1
        end do
        deallocate(k,ref_pmf,ref_cdf)
    end do
    close(unit)

    result=genpoisson_p([0,1],-1.0_dp,0.1_dp,2.0_dp)
    if (result%status==0) error stop 'Negative mean not rejected'
    result=truncatedpoisson([0,1],2.0_dp,-2)
    if (result%status==0) error stop 'Invalid truncation not rejected'
    result=truncatednegbin([0,1],2.0_dp,-0.2_dp,2.0_dp,0)
    if (result%status==0) error stop 'Invalid NB dispersion not rejected'
    result=zipoisson([0,1],2.0_dp,1.1_dp)
    if (result%status==0) error stop 'Invalid inflation probability not rejected'
    result=zigenpoisson([0,1],2.0_dp,-100.0_dp,2.0_dp,0.2_dp)
    if (result%status==0) error stop 'Invalid generalized Poisson scale not rejected'
    result=zinegbin([0,1],1.0_dp,0.2_dp,2.0_dp,0.4_dp)
    if (result%status/=0) error stop 'Valid ZINB rejected'
    if (abs(result%pmf(1)+result%pmf(2)-result%cdf(2))>tol) &
        error stop 'ZINB PMF CDF identity failed'
    checks=checks+6
    print '(a,i0,a,i0,a,es12.4)', 'PASSED ',ncases,' distribution datasets, ', &
        checks,' assertions; max abs diff=',maxdiff
end program test_discrete_distributions
