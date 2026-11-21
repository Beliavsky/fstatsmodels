! SPDX-License-Identifier: MIT
program test_leybourne_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : leybourne, leybourne_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ios,ncases,idx,n,p,regid,varid,i,checks
    real(dp) :: expected(5),e,max_error
    real(dp),allocatable :: x(:),expected_ar(:)
    type(leybourne_results) :: r
    character(len=512) :: fixture
    character(len=2) :: reg
    character(len=5) :: variance
    fixture='test/fixtures/leybourne_mle_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing Leybourne Gaussian MLE fixture'
    read(unit,*) ncases
    if (ncases<20) error stop 'Too few Gaussian MLE cases'
    checks=0
    max_error=0.0_dp
    do idx=1,ncases
        read(unit,*) n,p,regid,varid
        read(unit,*) expected
        allocate(x(n),expected_ar(p))
        if (p>0) read(unit,*) expected_ar
        read(unit,*) x
        reg='c'
        if (regid==1) reg='ct'
        variance='var94'
        if (varid==1) variance='var99'
        r=leybourne(x,arlags=p,regression=trim(reg),method='mle',varest=trim(variance))
        if (r%status/=0) then
            print *, 'MLE case, reg, p, variance:',idx,reg,p,variance,trim(r%message)
            error stop 'Gaussian MLE failed'
        end if
        call near('statistic',r%statistic,expected(1))
        call near('pvalue',r%pvalue,expected(2))
        call near('theta',r%theta,expected(3))
        call near('var94',r%var94,expected(4))
        call near('var99',r%var99,expected(5))
        do i=1,p
            call near('AR coefficient',r%arparams(i),expected_ar(i))
        end do
        deallocate(x,expected_ar)
    end do
    close(unit)
    print '(a,i0,a,i0,a,es12.4)', 'Leybourne MLE PASS: ',ncases,' datasets, ',checks, &
        ' numerical checks, maximum scaled discrepancy ',max_error
contains
    subroutine near(label,actual,reference)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: reference
        e=abs(actual-reference)/max(1.0_dp,abs(reference))
        max_error=max(max_error,e)
        if (e>1.0e-2_dp) then
            print *, 'MLE discrepancy at dataset',idx,trim(label),' actual',actual,'ref',reference,'scaled error',e
            error stop 'Gaussian MLE comparison failed'
        end if
        checks=checks+1
    end subroutine near
end program test_leybourne_mle
