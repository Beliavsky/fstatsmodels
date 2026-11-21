program test_power_planning
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : two_sample_power_results, two_sample_size_results, &
        power_proportions_2indep, samplesize_proportions_2indep_onetail, &
        power_poisson_ratio_2indep, power_poisson_diff_2indep, power_negbin_ratio_2indep
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: alt_names(-1:1)=[character(len=12) :: 'smaller','two-sided','larger']
    character(len=12), parameter :: method_names(0:2)=[character(len=12) :: 'alt','score','ftotal']
    type(two_sample_power_results) :: res
    type(two_sample_size_results) :: sz
    integer :: u,ios,ncase,icase,kind,acode,mcode,nchecks,nerrors
    real(dp) :: a,b,n,r,alpha,v,exposure,dispersion,expected,expected0,expected1,expectedp,max_error
    character(len=12) :: alt,method
    open(newunit=u,file='test/data/power_planning_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open statsmodels power reference fixture'
    read(u,*) ncase
    nchecks=0
    nerrors=0
    max_error=0.0_dp
    do icase=1,ncase
        read(u,*,iostat=ios) kind,a,b,n,r,alpha,v,exposure,dispersion,acode,mcode, &
                expected,expected0,expected1,expectedp
        if (ios/=0) error stop 'Unexpected end of statsmodels power reference fixture'
        alt=alt_names(acode)
        method=method_names(mcode)
        select case(kind)
        case(1)
            res=power_proportions_2indep(a,b,n,ratio=r,alpha=alpha,value=v,alternative=trim(alt))
        case(2)
            sz=samplesize_proportions_2indep_onetail(a,b,n,ratio=r,alpha=alpha,value=v,alternative=trim(alt))
            if (sz%status/=0) then
                print *, 'Sample-size failure', icase, trim(sz%message)
                error stop 1
            end if
            call check(sz%nobs1,expected,'sample size')
            call check(sz%nobs2,expected*r,'second sample size')
            call check(sz%std_null,expected0,'sample-size null SE')
            call check(sz%std_alt,expected1,'sample-size alternative SE')
            call check(sz%p_pooled,expectedp,'sample-size pooled')
            cycle
        case(3)
            res=power_poisson_ratio_2indep(a,b,n,nobs_ratio=r,exposure=exposure,value=v, &
                alpha=alpha,dispersion=dispersion,alternative=trim(alt),method_var=trim(method))
        case(4)
            res=power_poisson_diff_2indep(a,b,n,nobs_ratio=r,alpha=alpha,value=v, &
                alternative=trim(alt),method_var=trim(method))
        case(5)
            res=power_negbin_ratio_2indep(a,b,n,nobs_ratio=r,exposure=exposure,value=v, &
                alpha=alpha,dispersion=dispersion,alternative=trim(alt),method_var=trim(method))
        case default
            error stop 'Unknown fixture case kind'
        end select
        if (res%status/=0) then
            print *, 'Power failure case ',icase,' kind ',kind,trim(res%message)
            error stop 1
        end if
        call check(res%power,expected,'power')
        call check(res%std_null,expected0,'null SE')
        call check(res%std_alt,expected1,'alternative SE')
        call check(res%nobs2,n*r,'group 2 sample size')
        if (kind==1) call check(res%p_pooled,expectedp,'pooled proportion')
    end do
    close(u)
    ! Non-finite inputs, invalid proportions, null ratios and unknown alternatives.
    res=power_proportions_2indep(0.5_dp,0.8_dp,100.0_dp)
    if(res%status==0) error stop 'Accepted impossible proportions'
    res=power_proportions_2indep(0.1_dp,0.5_dp,-100.0_dp)
    if(res%status==0) error stop 'Accepted negative group size'
    res=power_proportions_2indep(0.1_dp,0.5_dp,100.0_dp,value=0.01_dp)
    if(res%status==0) error stop 'Accepted unsupported nonzero null difference'
    res=power_proportions_2indep(0.1_dp,0.5_dp,100.0_dp,alternative='nonsense')
    if(res%status==0) error stop 'Accepted invalid alternative'
    sz=samplesize_proportions_2indep_onetail(0.0_dp,0.5_dp,0.8_dp)
    if(sz%status==0) error stop 'Accepted zero difference for sample-size inversion'
    sz=samplesize_proportions_2indep_onetail(0.1_dp,0.5_dp,1.2_dp)
    if(sz%status==0) error stop 'Accepted target power above 1'
    res=power_poisson_ratio_2indep(0.8_dp,1.0_dp,100.0_dp,value=0.0_dp)
    if(res%status==0) error stop 'Accepted log-rate null ratio 0'
    res=power_poisson_ratio_2indep(0.8_dp,1.0_dp,100.0_dp,method_var='bad')
    if(res%status==0) error stop 'Accepted unsupported Poisson variance method'
    res=power_poisson_diff_2indep(0.8_dp,1.0_dp,100.0_dp,nobs_ratio=0.0_dp)
    if(res%status==0) error stop 'Accepted group 2 ratio zero'
    res=power_negbin_ratio_2indep(0.8_dp,1.0_dp,100.0_dp,dispersion=-0.1_dp)
    if(res%status==0) error stop 'Accepted negative negative-binomial dispersion'
    res=power_negbin_ratio_2indep(0.8_dp,1.0_dp,100.0_dp,method_var='bad')
    if(res%status==0) error stop 'Accepted unknown NB variance method'
    ! Public defaults, including statsmodels' defaults where meaningful.
    res=power_poisson_ratio_2indep(0.8_dp,1.0_dp,100.0_dp)
    if(res%status/=0) error stop 'Default ratio test failed'
    res=power_negbin_ratio_2indep(0.8_dp,1.0_dp,100.0_dp)
    if(res%status/=0) error stop 'Default negative-binomial test failed'
    print '(a,i0,a,i0,a,es11.4)', 'PASS: ',ncase,' statsmodels datasets, ', &
        nchecks,' comparisons; max scaled error=',max_error
contains
    subroutine check(actual,reference,description)
        real(dp), intent(in) :: actual    !! Fortran result
        real(dp), intent(in) :: reference !! Python statsmodels 0.14.6 reference
        character(len=*), intent(in) :: description !! measurement name
        real(dp) :: diff
        nchecks=nchecks+1
        diff=abs(actual-reference)/max(1.0_dp,abs(reference))
        max_error=max(max_error,diff)
        if (diff>5.0e-9_dp) then
            print *, 'FAIL case:',icase,' kind:',kind,' measurement: ',trim(description)
            print *, 'Actual ',actual,' expected ',reference,' scaled difference ',diff
            error stop 1
        end if
    end subroutine check
end program test_power_planning
