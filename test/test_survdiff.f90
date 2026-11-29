program test_survdiff
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : survdiff, survdiff_results
    implicit none
    type(survdiff_results) :: fit, alt
    real(dp), allocatable :: t(:), en(:), score(:), cov(:,:)
    integer, allocatable :: event(:), g(:), st(:)
    integer :: u, nc, ic, n, k, mode, code, up, i, total_up, comparisons
    real(dp) :: p, q, chisq, pv, maxerr
    character(len=512) :: path
    character(len=7), parameter :: methods(0:3)=[character(len=7)::'logrank','gb','tw','fh']
    path='test/fixtures/survdiff_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    total_up=0
    comparisons=0
    maxerr=0.0_dp
    do ic=1,nc
        read(u,*) n,k,mode,code,p,q,up
        allocate(t(n),en(n),event(n),g(n),st(n),score(k-1),cov(k-1,k-1))
        do i=1,n
            read(u,*) t(i),event(i),g(i),st(i),en(i)
        end do
        read(u,*) score
        do i=1,k-1
            read(u,*) cov(i,:)
        end do
        read(u,*) chisq,pv
        fit=run(t,event,g,en,st,mode,code,p,q)
        call valid(fit)
        if (fit%df/=k-1 .or. fit%nobs/=n) error stop 'Incorrect df or nobs'
        if (fit%nstrata/=merge(3+merge(1,0,k>=4),1,mode==1.or.mode==3)) error stop 'Strata count'
        if (any(fit%group_labels/=[(7*i-19,i=0,k-1)])) error stop 'Group label ordering'
        if (fit%weight_type/=methods(code)) error stop 'Weight label'
        call check([fit%chisq,fit%pvalue],[chisq,pv])
        call check(fit%score,score)
        call check(reshape(fit%covariance,[(k-1)**2]),reshape(cov,[(k-1)**2]))
        call check([fit%observed_minus_expected,fit%variance],[score(1),cov(1,1)])
        alt=run(t(n:1:-1),event(n:1:-1),g(n:1:-1),en(n:1:-1),st(n:1:-1),mode,code,p,q)
        call valid(alt)
        call check([alt%chisq,alt%pvalue],[chisq,pv])
        call check(alt%score,score)
        call check(reshape(alt%covariance,[(k-1)**2]),reshape(cov,[(k-1)**2]))
        alt=run(t,event,-g,en,st,mode,code,p,q)
        call valid(alt)
        call check([alt%chisq,alt%pvalue],[chisq,pv])
        total_up=total_up+up
        deallocate(t,en,event,g,st,score,cov)
    end do
    close(u)
    ic=nc+1
    fit=survdiff([1.0_dp,2.0_dp,3.0_dp],[1,0,0],[1,1,2])
    call valid(fit)
    call check([fit%chisq,fit%observed_minus_expected,fit%variance],[0.5_dp,1.0_dp/3,2.0_dp/9])
    alt=survdiff([1.0_dp,2.0_dp,3.0_dp],[1,0,0],[1,1,2],weight_type='GB')
    call valid(alt)
    call check([alt%chisq,alt%observed_minus_expected,alt%variance],[0.5_dp,1.0_dp,2.0_dp])
    alt=survdiff([1.0_dp,2.0_dp,3.0_dp],[1,0,0],[1,1,2],weight_type='tw')
    call valid(alt)
    call check([alt%chisq,alt%observed_minus_expected,alt%variance],[0.5_dp,sqrt(3.0_dp)/3,2.0_dp/3])
    alt=survdiff([1.0_dp,2.0_dp,3.0_dp],[1,0,0],[1,1,2],weight_type='fh',fh_p=0.0_dp)
    call valid(alt)
    call check([alt%chisq,alt%pvalue],[fit%chisq,fit%pvalue])
    ! Entry at event time is excluded.
    alt=survdiff([1.0_dp,2.0_dp,3.0_dp],[1,0,0],[1,1,2],entry=[0.0_dp,1.0_dp,0.0_dp])
    call valid(alt)
    call check([alt%chisq,alt%observed_minus_expected,alt%variance],[1.0_dp,0.5_dp,0.25_dp])
    fit=survdiff([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,0],[1,2,1,2], &
        strata=[-5,-5,7,7],weight_type='fh',fh_p=1.0_dp)
    call valid(fit)
    call check([fit%chisq,fit%observed_minus_expected,fit%variance],[2.0_dp,1.0_dp,0.5_dp])
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],weight_type='fh')
    if (fit%status/=1) error stop 'Missing FH exponent'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],weight_type='fh',fh_p=-1.0_dp)
    if (fit%status/=1) error stop 'Negative FH exponent'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],weight_type='fh',fh_p=ieee_value(1.0_dp,ieee_quiet_nan))
    if (fit%status/=1) error stop 'NaN FH exponent'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],weight_type='bad')
    if (fit%status/=1) error stop 'Unknown weight'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],strata=[1])
    if (fit%status/=1) error stop 'Wrong strata length'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,1])
    if (fit%status/=1) error stop 'One group'
    fit=survdiff([1.0_dp,2.0_dp],[0,0],[1,2])
    if (fit%status/=2) error stop 'All censored'
    fit=survdiff([1.0_dp,1.0_dp],[1,1],[1,2])
    if (fit%status/=2) error stop 'All fail together'
    fit=survdiff([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,0,1,0],[1,2,3,3],strata=[1,1,2,2])
    if (fit%status/=2) error stop 'Singular three-group covariance'
    fit=survdiff([1.0_dp,2.0_dp],[1,1],[1,2],weight_type='fh',fh_p=0.0_dp,fh_q=1.0_dp)
    if (fit%status/=2) error stop 'All informative weights zero'
    n=30000
    allocate(t(n),event(n),g(n))
    do i=1,n
        g(i)=mod(i,3)
        t(i)=merge(1.0_dp,2.0_dp,g(i)==0)
        event(i)=merge(1,0,g(i)==0)
    end do
    fit=survdiff(t,event,g)
    call valid(fit)
    call check([fit%chisq,fit%pvalue],[real(n-1,dp),0.0_dp])
    fit=survdiff(t(:90),event(:90),g(:90))
    call valid(fit)
    if (fit%pvalue<=0.0_dp .or. abs(fit%pvalue/exp(-44.5_dp)-1.0_dp)>1.0e-10_dp) error stop 'Small chi-square tail'
    print '(a,i0,a,i0,a,i0,a,es12.5)', 'PASS: ',nc,' cases, ',total_up,' upstream, ',comparisons, &
        ' scalar comparisons; maximum scaled error ',maxerr
contains
    function run(t,e,g,en,st,mode,code,p,q) result(res)
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: e(:)
        integer, intent(in) :: g(:)
        real(dp), intent(in) :: en(:)
        integer, intent(in) :: st(:)
        integer, intent(in) :: mode
        integer, intent(in) :: code
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        type(survdiff_results) :: res
        select case(mode)
        case(0)
            res=dispatch(t,e,g,code,p,q)
        case(1)
            res=dispatch(t,e,g,code,p,q,strata=st)
        case(2)
            res=dispatch(t,e,g,code,p,q,entry=en)
        case(3)
            res=dispatch(t,e,g,code,p,q,entry=en,strata=st)
        end select
    end function run
    function dispatch(t,e,g,code,p,q,entry,strata) result(res)
        real(dp), intent(in) :: t(:)
        integer, intent(in) :: e(:)
        integer, intent(in) :: g(:)
        integer, intent(in) :: code
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        real(dp), intent(in), optional :: entry(:)
        integer, intent(in), optional :: strata(:)
        type(survdiff_results) :: res
        if (code==3) then
            res=survdiff(t,e,g,entry,methods(code),strata,fh_p=p,fh_q=q)
        else
            res=survdiff(t,e,g,entry,methods(code),strata)
        end if
    end function dispatch
    subroutine valid(res)
        type(survdiff_results), intent(in) :: res
        if (res%status/=0) then
            print *, 'case',ic,trim(res%message)
            error stop 'Survival comparison failed'
        end if
    end subroutine valid
    subroutine check(actual,expected)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'Reference shape'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite result'
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err)
        comparisons=comparisons+size(actual)
        if (err>2.0e-10_dp) then
            print *, 'case',ic,'error',err,'actual',actual,'expected',expected
            error stop 'Reference mismatch'
        end if
    end subroutine check
end program test_survdiff
