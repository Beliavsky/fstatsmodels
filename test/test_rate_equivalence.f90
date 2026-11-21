program test_rate_equivalence
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : rate_equivalence_power_results, &
        power_equivalence_poisson_2indep, power_equivalence_neginb_2indep
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: poisson_methods(0:1)=[character(len=12) :: 'alt','score']
    character(len=12), parameter :: nb_methods(0:2)=[character(len=12) :: 'alt','ftotal','score']
    type(rate_equivalence_power_results) :: res,rdefault,rexplicit
    integer :: u,ios,ncase,icase,kind,method_code,nchecks
    real(dp) :: rate1,rate2,nobs1,low,upp,ratio,expo,alpha,disp
    real(dp) :: expected,tail1,tail2,s0low,s0upp,sa,max_error,nan
    character(len=12) :: method
    open(newunit=u,file='test/data/rate_equivalence_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open equivalence reference fixture'
    read(u,*) ncase
    nchecks=0
    max_error=0.0_dp
    do icase=1,ncase
        read(u,*,iostat=ios) kind,rate1,rate2,nobs1,low,upp,ratio,expo,alpha,disp, &
            method_code,expected,tail1,tail2,s0low,s0upp,sa
        if (ios/=0) error stop 'Unexpected end of equivalence fixture'
        select case(kind)
        case(1)
            method=poisson_methods(method_code)
            res=power_equivalence_poisson_2indep(rate1,rate2,nobs1,low,upp,nobs_ratio=ratio, &
                exposure=expo,alpha=alpha,dispersion=disp,method_var=trim(method))
        case(2)
            method=nb_methods(method_code)
            res=power_equivalence_neginb_2indep(rate1,rate2,nobs1,low,upp,nobs_ratio=ratio, &
                exposure=expo,alpha=alpha,dispersion=disp,method_var=trim(method))
        case default
            error stop 'Unknown reference kind'
        end select
        if (res%status/=0) then
            print *, 'Failed statsmodels dataset',icase,trim(res%message)
            error stop 1
        end if
        call check(res%power,expected,'equivalence power')
        call check(res%power_margins(1),tail1,'lower non-rejection tail')
        call check(res%power_margins(2),tail2,'upper non-rejection tail')
        call check(res%std_null_low,s0low,'lower null standard deviation')
        call check(res%std_null_upp,s0upp,'upper null standard deviation')
        call check(res%std_alt,sa,'alternative standard deviation')
        call check(res%effect_low,log(rate1/rate2)-log(low),'lower log margin effect')
        call check(res%effect_upp,log(rate1/rate2)-log(upp),'upper log margin effect')
        call check(res%nobs1,nobs1,'first group size')
        call check(res%nobs2,nobs1*ratio,'second group size')
        call check(res%nobs_ratio,ratio,'size ratio')
        call check(res%alpha,alpha,'test size')
    end do
    close(u)
    nan=ieee_value(1.0_dp,ieee_quiet_nan)
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp)
    if(res%status/=0) error stop 'Default Poisson equivalence test failed'
    rdefault=res
    rexplicit=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp, &
        nobs_ratio=1.0_dp,exposure=1.0_dp,alpha=0.05_dp,dispersion=1.0_dp,method_var='alt')
    if(rexplicit%status/=0) error stop 'Explicit Poisson defaults failed'
    call check(rdefault%power,rexplicit%power,'Poisson optional defaults')
    res=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp)
    if(res%status/=0) error stop 'Default negative binomial equivalence test failed'
    rdefault=res
    rexplicit=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp, &
        nobs_ratio=1.0_dp,exposure=1.0_dp,alpha=0.05_dp,dispersion=0.0_dp,method_var='alt')
    call check(rdefault%power,rexplicit%power,'NB optional defaults')
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,1.2_dp,0.8_dp)
    if(res%status==0) error stop 'Accepted reversed equivalence bounds'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,0.8_dp)
    if(res%status==0) error stop 'Accepted equal equivalence bounds'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.0_dp,1.2_dp)
    if(res%status==0) error stop 'Accepted zero lower bound'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,dispersion=0.0_dp)
    if(res%status==0) error stop 'Accepted zero Poisson dispersion'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,method_var='bad')
    if(res%status==0) error stop 'Accepted unknown Poisson variance method'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,nobs_ratio=0.0_dp)
    if(res%status==0) error stop 'Accepted nobs2/nobs1=0'
    res=power_equivalence_poisson_2indep(1.0_dp,1.0_dp,nan,0.8_dp,1.2_dp)
    if(res%status==0) error stop 'Accepted NaN sample size'
    res=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,dispersion=-0.05_dp)
    if(res%status==0) error stop 'Accepted negative NB dispersion'
    res=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,method_var='bad')
    if(res%status==0) error stop 'Accepted unknown NB variance method'
    res=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,alpha=1.0_dp)
    if(res%status==0) error stop 'Accepted invalid significance level'
    res=power_equivalence_neginb_2indep(1.0_dp,1.0_dp,150.0_dp,0.8_dp,1.2_dp,exposure=-1.0_dp)
    if(res%status==0) error stop 'Accepted negative exposure'
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' statsmodels datasets, ', &
        nchecks,' comparisons, maximum scaled discrepancy ',max_error
contains
    subroutine check(actual,reference,name)
        real(dp), intent(in) :: actual         !! computed Fortran value
        real(dp), intent(in) :: reference      !! Python statsmodels reference value
        character(len=*), intent(in) :: name !! description for diagnostics
        real(dp) :: diff
        nchecks=nchecks+1
        diff=abs(actual-reference)/max(1.0_dp,abs(reference))
        max_error=max(max_error,diff)
        if(diff>5.0e-10_dp) then
            print *, 'Mismatch in reference case',icase,' kind ',kind,' field ',trim(name)
            print *, actual,reference,diff
            error stop 1
        end if
    end subroutine check
end program test_rate_equivalence
