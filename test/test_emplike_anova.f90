! SPDX-License-Identifier: MIT
program test_emplike_anova
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : empirical_likelihood_anova_result, el_anova
    implicit none
    integer, parameter :: dp=real64
    type(empirical_likelihood_anova_result) :: fit, other
    real(dp), allocatable :: x(:), w(:), z(:)
    integer, allocatable :: g(:)
    integer :: nc, i, j, k, n, mode, df, u, label, countj, checks
    real(dp) :: mu, lr, pv, mass, maxerr, tol, stat
    character(len=512) :: filename
    filename='test/fixtures/emplike_anova_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) nc
    checks=0; maxerr=0.0_dp
    do i=1,nc
        read(u,*) mode,n,k,df,mu,lr,pv
        allocate(x(n),g(n),w(n))
        do j=1,n
            read(u,*) g(j),x(j),w(j)
        end do
        if (mode==0) then
            fit=el_anova(x,g)
        else
            fit=el_anova(x,g,mu=mu)
        end if
        if (fit%status/=0) then
            print *, 'Case',i,trim(fit%message)
            error stop 'ANOVA fit failed'
        end if
        if (fit%df/=df .or. (fit%fixed_mean .neqv. (mode==1))) error stop 'Degrees of freedom or mode'
        if (size(fit%group_labels)/=k .or. size(fit%weights)/=n) error stop 'Unexpected result dimensions'
        tol=2.0e-8_dp
        call check(fit%common_mean,mu,tol,'common mean')
        call check(fit%statistic,lr,tol,'LR statistic')
        call check(fit%pvalue,pv,tol,'pvalue')
        if (pv>tiny(1.0_dp)) then
            call check(fit%pvalue/pv,1.0_dp,2.0e-7_dp,'relative pvalue')
        end if
        call check(sum(fit%weights),1.0_dp,2.0e-12_dp,'probability sum')
        if (any(fit%weights<=0.0_dp)) error stop 'Nonpositive probability'
        call check(-2.0_dp*sum(log(real(n,dp)*fit%weights)),fit%statistic,2.0e-12_dp,'LR from weights')
        call check(sum(fit%group_statistics),fit%statistic,2.0e-12_dp,'LR decomposition')
        do j=1,n
            call check(fit%weights(j),w(j),tol,'probability')
        end do
        do j=1,k
            label=fit%group_labels(j); countj=count(g==label)
            if (countj/=fit%group_sizes(j)) error stop 'Group size'
            if (j>1) then
                if (label<=fit%group_labels(j-1)) error stop 'Group ordering'
            end if
            mass=sum(fit%weights,mask=g==label)
            call check(mass,real(countj,dp)/real(n,dp),2.0e-12_dp,'group mass')
            call check(sum(x,mask=g==label)/real(countj,dp),fit%group_means(j),2.0e-12_dp,'sample mean')
            call check(sum(x*fit%weights,mask=g==label)/mass,fit%common_mean,2.0e-11_dp,'weighted group mean')
            stat=-2.0_dp*sum(log(real(n,dp)*fit%weights),mask=g==label)
            call check(stat,fit%group_statistics(j),2.0e-12_dp,'group LR')
        end do
        if (i<=12) then
            if (mode==0) then
                other=el_anova(4.0_dp-2.5_dp*x(n:1:-1),-g(n:1:-1))
            else
                other=el_anova(4.0_dp-2.5_dp*x(n:1:-1),-g(n:1:-1),mu=4.0_dp-2.5_dp*mu)
            end if
            if (other%status/=0) error stop 'Affine invariance fit failed'
            call check(other%statistic,fit%statistic,tol,'affine LR')
            call check(other%common_mean,4.0_dp-2.5_dp*mu,tol,'affine mean')
            do j=1,n
                call check(other%weights(n+1-j),fit%weights(j),tol,'affine weight')
            end do
        end if
        if (mode==1) then
            other=el_anova(x,g,mu=mu,statsmodels_compat=.true.)
            if (other%status/=0 .or. other%df/=k-1) error stop 'Compatibility mode'
            call check(other%statistic,fit%statistic,2.0e-12_dp,'compatibility LR')
            if (other%pvalue>fit%pvalue+1.0e-12_dp) error stop 'Compatibility pvalue direction'
        else
            other=el_anova(x,g,mu=fit%common_mean)
            if (other%status/=0) error stop 'Profile reevaluation failed'
            call check(other%statistic,fit%statistic,2.0e-10_dp,'profile LR')
        end if
        deallocate(x,g,w)
    end do
    close(u)
    fit=el_anova([0.0_dp,1.0_dp,1.0_dp,2.0_dp],[1,1,2,2])
    if (fit%status/=2 .or. ieee_is_finite(fit%statistic) .or. allocated(fit%weights)) error stop 'Touching ranges'
    fit=el_anova([0.0_dp,1.0_dp,2.0_dp,3.0_dp],[1,1,2,2])
    if (fit%status/=2) error stop 'Disjoint ranges'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1,2,2],mu=1.0_dp)
    if (fit%status/=2) error stop 'Boundary fixed mean'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1,2,2],mu=huge(1.0_dp))
    if (fit%status/=2) error stop 'Distant fixed mean'
    fit=el_anova([0.0_dp,0.0_dp,1.0_dp,3.0_dp],[1,1,2,2])
    if (fit%status/=1) error stop 'Constant group'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1,1,2])
    if (fit%status/=1) error stop 'Singleton group'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1,1,1])
    if (fit%status/=1) error stop 'One group'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1])
    if (fit%status/=1) error stop 'Length mismatch'
    fit=el_anova([0.0_dp,ieee_value(0.0_dp,ieee_quiet_nan),1.0_dp,3.0_dp],[1,1,2,2])
    if (fit%status/=1) error stop 'Nonfinite data'
    fit=el_anova([0.0_dp,2.0_dp,1.0_dp,3.0_dp],[1,1,2,2],mu=ieee_value(0.0_dp,ieee_quiet_nan))
    if (fit%status/=1) error stop 'Nonfinite mean'
    allocate(z(20000),g(20000))
    do j=1,size(z)
        g(j)=mod(j,5)-100
        z(j)=sin(real(j,dp))*2.0_dp+real(g(j)+100,dp)*0.04_dp
    end do
    fit=el_anova(z,g)
    if (fit%status/=0 .or. fit%df/=4) error stop 'Large sample'
    other=el_anova(z*1.0e-150_dp,g)
    if (other%status/=0) error stop 'Small scale'
    call check(other%statistic,fit%statistic,1.0e-8_dp,'scale LR')
    other=el_anova(z*1.0e150_dp,g)
    if (other%status/=0) error stop 'Large scale'
    call check(other%statistic,fit%statistic,1.0e-8_dp,'scale LR')
    print '(A,I0,A,I0,A,ES12.4)','PASS: ',nc,' cases, ',checks,' comparisons; max scaled error ',maxerr
contains
    subroutine check(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        real(dp), intent(in) :: tolerance
        character(len=*), intent(in) :: description
        real(dp) :: err
        if (.not.ieee_is_finite(actual)) error stop 'Nonfinite result'
        err=abs(actual-expected)/max(1.0_dp,abs(expected))
        if (err>tolerance) then
            print *, 'Case',i,description,actual,expected,err
            error stop 'Reference mismatch'
        end if
        checks=checks+1; maxerr=max(maxerr,err)
    end subroutine check
end program test_emplike_anova
