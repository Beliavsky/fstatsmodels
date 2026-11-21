! SPDX-License-Identifier: MIT
program test_coint
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : coint, coint_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: y(:), x(:,:), ref_beta(:)
    real(dp) :: ref_stat,ref_p,ref_crit(3),ref_r2,maxdiff,d,nan
    type(coint_results) :: fit,bad,fitvec
    integer :: unit,io,ncase,idx,n,k,maxlag,lag_expected,i,j,checks
    character(len=3) :: trend
    character(len=6) :: autolag
    character(len=1024) :: file_name

    file_name='test/coint_reference.txt'
    if (command_argument_count()>=1) call get_command_argument(1,file_name)
    if (len_trim(file_name)==0) error stop 'Expected reference fixture path'
    open(newunit=unit,file=trim(file_name),status='old',action='read',iostat=io)
    if (io/=0) error stop 'Could not open cointegration references'
    read(unit,*) ncase
    checks=0
    maxdiff=0.0_dp
    do idx=1,ncase
        read(unit,*) n,k,trend,maxlag,autolag
        read(unit,*) ref_stat,ref_p,ref_crit,ref_r2,lag_expected
        allocate(y(n),x(n,k),ref_beta(k+merge(0,1,trend=='n')+ &
            merge(0,1,trend=='n'.or.trend=='c')+merge(1,0,trend=='ctt')))
        read(unit,*) ref_beta
        do i=1,n
            read(unit,*) y(i),x(i,:)
        end do
        if (maxlag<0) then
            fit=coint(y,x,trend=trim(trend),autolag=trim(autolag))
        else
            fit=coint(y,x,trend=trim(trend),maxlag=maxlag,autolag=trim(autolag))
        end if
        if (fit%status/=0) then
            print *, 'coint status fail:',idx,trim(fit%message),n,k,trend,maxlag,autolag
            error stop 'Cointegration test failed on reference input'
        end if
        if (fit%usedlag/=lag_expected) then
            print *, 'lag mismatch',idx,fit%usedlag,lag_expected
            error stop 'Cointegration residual lag mismatch'
        end if
        if (fit%nobs/=n.or.fit%nseries/=k+1) error stop 'Incorrect metadata'
        if (size(fit%coefficients)/=size(ref_beta)) then
            print *, 'coef sizes:',size(fit%coefficients),size(ref_beta),trend
            error stop 'Coefficient vector wrong size'
        end if
        if (size(fit%residuals)/=n) error stop 'Residual vector wrong size'
        call checkval(fit%statistic,ref_stat,5.0e-8_dp)
        call checkval(fit%pvalue,ref_p,5.0e-8_dp)
        call checkval(fit%r_squared,ref_r2,5.0e-8_dp)
        do j=1,3
            if (trend=='n') then
                if (ieee_is_finite(fit%critical_values(j))) error stop 'No-constant critical values must be NaN'
            else
                call checkval(fit%critical_values(j),ref_crit(j),1.0e-10_dp)
            end if
        end do
        do j=1,size(ref_beta)
            call checkval(fit%coefficients(j),ref_beta(j),5.0e-8_dp)
        end do
        checks=checks+6+size(ref_beta)
        if (k==1) then
            fitvec=coint(y,x(:,1),trend=trim(trend),maxlag=max(0,fit%maxlag),autolag=trim(autolag))
            if (fitvec%status/=0) error stop 'Vector-input overload failed'
            call checkval(fitvec%statistic,fit%statistic,1.0e-10_dp)
            call checkval(fitvec%pvalue,fit%pvalue,1.0e-10_dp)
            checks=checks+2
        end if
        deallocate(y,x,ref_beta)
    end do
    close(unit)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    bad=coint([1.0_dp,2.0_dp],[1.0_dp,2.0_dp])
    if (bad%status==0) error stop 'Short input should fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,29)])
    if (bad%status==0) error stop 'Unequal length must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],trend='BAD')
    if (bad%status==0) error stop 'Invalid trend must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],method='other')
    if (bad%status==0) error stop 'Invalid method must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],maxlag=18)
    if (bad%status==0) error stop 'Overlarge ADF lag must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],autolag='foo')
    if (bad%status==0) error stop 'Invalid autolag must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],maxlag=-2)
    if (bad%status==0) error stop 'Negative maxlag must fail'
    bad=coint([ (real(i,dp),i=1,30) ],[(real(i,dp),i=1,30)],trend='n')
    if (bad%status/=0.or..not.bad%collinear.or.bad%pvalue/=0.0_dp) &
        error stop 'Perfect collinearity should give p=0 and diagnostic'
    bad=coint([ (real(i,dp),i=1,30) ], &
        [ (real(i,dp),i=1,30) ]+nan)
    if (bad%status==0) error stop 'Nonfinite observations must fail'
    checks=checks+9
    print '(a,i0,a,i0,a,es12.4)', 'Cointegration: ',ncase,' Python references, ',checks, &
        ' checks; max scaled discrepancy ',maxdiff
contains
    subroutine checkval(actual,reference,tolerance)
        real(dp), intent(in) :: actual       !! Fortran result
        real(dp), intent(in) :: reference    !! Python statsmodels reference
        real(dp), intent(in) :: tolerance    !! maximum accepted scaled discrepancy
        if (.not.ieee_is_finite(actual).or..not.ieee_is_finite(reference)) &
            error stop 'Expected finite value'
        d=abs(actual-reference)/(1.0_dp+abs(reference))
        maxdiff=max(maxdiff,d)
        if (d>tolerance) then
            print *, 'Mismatch case',idx,'actual/expected:',actual,reference,'difference',d, &
                ' n k trend mode',n,k,trend,autolag
            error stop 'Cointegration numerical mismatch'
        end if
    end subroutine checkval
end program test_coint
