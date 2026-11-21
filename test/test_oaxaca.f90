! SPDX-License-Identifier: MIT
program test_oaxaca
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : oaxaca_two_fold, oaxaca_three_fold, oaxaca_results
    implicit none
    integer, parameter :: dp=real64
    character(len=24), parameter :: methods(5)=[character(len=24) :: &
        'pooled','nuemark','cotton','reimers','self_submitted']
    type(oaxaca_results) :: res
    real(dp), allocatable :: x(:,:), y(:), bfirst(:), bsecond(:), &
        xfirst(:), xsecond(:), bref(:)
    real(dp) :: labels(2), three(4), two(3), weight, maxdiff
    real(dp) :: badx(12,3), bady(12)
    integer :: num_cases, icase, n, p, b, k, hasc, isswap, nfirst, nsecond
    integer :: unit, i, m, checks

    maxdiff=0.0_dp
    checks=0
    open(newunit=unit,file='test/fixtures/oaxaca_reference.dat',status='old',action='read')
    read(unit,*) num_cases
    if (num_cases<200) error stop 'Too few Oaxaca reference datasets'
    do icase=1,num_cases
        read(unit,*) n,p,b,hasc,isswap,weight
        k=p-1
        if (hasc==0) k=k+1
        allocate(x(n,p),y(n),bfirst(k),bsecond(k),xfirst(k),xsecond(k),bref(k))
        do i=1,n
            read(unit,*) y(i),x(i,:)
        end do
        read(unit,*) labels,nfirst,nsecond
        read(unit,*) bfirst
        read(unit,*) bsecond
        read(unit,*) xfirst
        read(unit,*) xsecond
        read(unit,*) three
        res=oaxaca_three_fold(y,x,b,hasconst=hasc==1,swap=isswap==1)
        if (res%status/=0) then
            print *, 'Three-fold failed case ',icase,': ',trim(res%message)
            error stop 'oaxaca_three_fold'
        end if
        call check('three endowments',res%endowments,three(1))
        call check('three coefficients',res%coefficients,three(2))
        call check('three interaction',res%interaction,three(3))
        call check('three gap',res%gap,three(4))
        call check('sum of three effects',res%endowments+res%coefficients+res%interaction,res%gap)
        if (res%model_type/=3) error stop 'Three-fold model type'
        call check_group(res,labels,nfirst,nsecond,bfirst,bsecond,xfirst,xsecond)
        do m=1,5
            read(unit,*) two
            read(unit,*) bref
            if (m==5) then
                res=oaxaca_two_fold(y,x,b,hasconst=hasc==1,swap=isswap==1, &
                    method=trim(methods(m)),weight=weight)
            else
                res=oaxaca_two_fold(y,x,b,hasconst=hasc==1,swap=isswap==1, &
                    method=trim(methods(m)))
            end if
            if (res%status/=0) then
                print *, 'Two-fold failed case ',icase,' method ',trim(methods(m)),': ',trim(res%message)
                error stop 'oaxaca_two_fold'
            end if
            if (res%model_type/=2 .or. res%method/=trim(methods(m))) error stop 'Two-fold metadata'
            call check('two unexplained',res%unexplained,two(1))
            call check('two explained',res%explained,two(2))
            call check('two gap',res%gap,two(3))
            call check('sum of two effects',res%unexplained+res%explained,res%gap)
            call check_array('reference coefficients',res%params_reference,bref)
            call check_group(res,labels,nfirst,nsecond,bfirst,bsecond,xfirst,xsecond)
        end do
        deallocate(x,y,bfirst,bsecond,xfirst,xsecond,bref)
    end do
    close(unit)

    ! Explicit error/status behavior: no STOP inside the library.
    badx(:,1)=[(real(mod(i,2),dp),i=1,12)]
    badx(:,2)=[(real(i,dp)/12.0_dp,i=1,12)]
    badx(:,3)=1.0_dp
    bady=3.0_dp+2.0_dp*badx(:,2)+0.7_dp*badx(:,1)
    res=oaxaca_three_fold(bady,badx,0)
    call invalid('bad bifurcate zero',res)
    res=oaxaca_two_fold(bady,badx,4)
    call invalid('bad bifurcate past p',res)
    res=oaxaca_three_fold(bady(:10),badx,1)
    call invalid('mismatched sample sizes',res)
    badx(:,1)=0.0_dp
    res=oaxaca_two_fold(bady,badx,1)
    call invalid('single group',res)
    badx(:,1)=[(real(mod(i,3),dp),i=1,12)]
    res=oaxaca_three_fold(bady,badx,1)
    call invalid('three groups',res)
    badx(:,1)=[(real(mod(i,2),dp),i=1,12)]
    badx(1,2)=ieee_value(0.0_dp,ieee_quiet_nan)
    res=oaxaca_two_fold(bady,badx,1)
    call invalid('NaN predictors',res)
    badx(1,2)=1.0_dp/12.0_dp
    res=oaxaca_two_fold(bady,badx,1,method='nonsense')
    call invalid('invalid reference model',res)
    res=oaxaca_two_fold(bady,badx,1,method='self_submitted')
    call invalid('missing manual weight',res)
    res=oaxaca_two_fold(bady,badx,1,method='self_submitted',weight=-0.1_dp)
    call invalid('negative manual weight',res)
    res=oaxaca_two_fold(bady,badx,1,method='self_submitted',weight=1.1_dp)
    call invalid('manual weight > 1',res)
    res=oaxaca_two_fold(bady,badx,1,method='self_submitted', &
        weight=ieee_value(0.0_dp,ieee_quiet_nan))
    call invalid('NaN manual weight',res)
    badx(:,2)=badx(:,3)
    res=oaxaca_three_fold(bady,badx,1)
    call invalid('rank deficient group model',res)
    badx(:,2)=[(real(i,dp)/12.0_dp,i=1,12)]
    badx(:,1)=0.0_dp
    badx(12,1)=1.0_dp
    res=oaxaca_three_fold(bady,badx,1)
    call invalid('too few group observations',res)

    print '(A,I0,A,ES12.4)', 'OAXACA PASSED: ', checks, ' numerical and validation checks; max scaled difference ',maxdiff
contains
    subroutine check(name,got,expected)
        character(len=*), intent(in) :: name       !! Report label for failed check
        real(dp), intent(in) :: got                  !! Observed Fortran result
        real(dp), intent(in) :: expected             !! Reference statsmodels result
        real(dp) :: d
        d=abs(got-expected)/(1.0_dp+abs(expected))
        if (.not.(d<5.0e-9_dp)) then
            print *, 'Oaxaca mismatch ',name,': got ',got,' expected ',expected,' scaled ',d
            error stop 'Oaxaca reference mismatch'
        end if
        maxdiff=max(maxdiff,d)
        checks=checks+1
    end subroutine check
    subroutine check_array(name,got,expected)
        character(len=*), intent(in) :: name       !! Test label
        real(dp), intent(in) :: got(:)               !! Result array
        real(dp), intent(in) :: expected(:)          !! Reference array
        integer :: j
        if (size(got)/=size(expected)) error stop 'Oaxaca vector shape mismatch'
        do j=1,size(got)
            call check(name,got(j),expected(j))
        end do
    end subroutine check_array
    subroutine check_group(r, expected_labels, nf, ns, bf, bs, xf, xs)
        type(oaxaca_results), intent(in) :: r        !! Two- or three-fold result
        real(dp), intent(in) :: expected_labels(2)  !! Python statsmodels group ordering
        integer, intent(in) :: nf                   !! Expected first sample count
        integer, intent(in) :: ns                   !! Expected second sample count
        real(dp), intent(in) :: bf(:)                !! First-group OLS coefficients
        real(dp), intent(in) :: bs(:)                !! Second-group OLS coefficients
        real(dp), intent(in) :: xf(:)                !! First-group predictor means
        real(dp), intent(in) :: xs(:)                !! Second-group predictor means
        if (r%n_first/=nf .or. r%n_second/=ns) error stop 'Incorrect group sample sizes'
        checks=checks+2
        call check('first label',r%group_first,expected_labels(1))
        call check('second label',r%group_second,expected_labels(2))
        call check_array('first beta',r%params_first,bf)
        call check_array('second beta',r%params_second,bs)
        call check_array('first predictors',r%mean_first,xf)
        call check_array('second predictors',r%mean_second,xs)
    end subroutine check_group
    subroutine invalid(name,r)
        character(len=*), intent(in) :: name        !! Invalid-input scenario
        type(oaxaca_results), intent(in) :: r        !! Expected failure result
        if (r%status==0 .or. len_trim(r%message)==0) then
            print *, 'Unexpectedly accepted ',name
            error stop 'Oaxaca invalid-input handling'
        end if
        checks=checks+1
    end subroutine invalid
end program test_oaxaca
