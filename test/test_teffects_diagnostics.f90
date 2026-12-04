! SPDX-License-Identifier: MIT
program test_teffects_diagnostics
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: teffects_fit, treatment_effects_results, overlap_summary, balance_table, &
        te_overlap_results, te_balance_results
    implicit none
    type(treatment_effects_results) :: fit
    type(te_overlap_results) :: o, oo
    type(te_balance_results) :: b, bb
    integer, allocatable :: t(:)
    real(dp), allocatable :: p(:), x(:,:), y(:)
    real(dp) :: bounds(2),row(6),actual(6),q(5),rr(3),errmax,scl,tr,nan
    integer :: u,ic,i,j,k,n,cases,g,checks
    character(len=512) :: path
    path='test/fixtures/teffects_diagnostics_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) cases
    checks=0; errmax=0.0_dp
    do ic=1,cases
        read(u,*) n,k
        read(u,*) bounds
        allocate(t(n),p(n),x(n,k))
        do i=1,n
            read(u,*) tr,p(i),x(i,:)
            t(i)=nint(tr)
        end do
        o=overlap_summary(t,p,bounds)
        if (o%status/=0) error stop 'overlap status'
        do g=1,2
            read(u,*) rr,q
            if (any([o%nobs(g),o%n_below(g),o%n_above(g)]/=nint(rr))) error stop 'overlap counts'
            actual(1:5)=[o%minimum(g),o%q25(g),o%median(g),o%q75(g),o%maximum(g)]
            do j=1,5
                call check(actual(j),q(j),1.0_dp)
            end do
            checks=checks+3
        end do
        do g=-1,1
            b=balance_table(t,p,x,g,bounds)
            if (b%status/=0) then
                print *,ic,g,trim(b%message)
                error stop 'balance status'
            end if
            do j=1,k
                read(u,*) row
                actual=[b%mean_control(j),b%mean_treated(j),b%mean_control_weighted(j), &
                        b%mean_treated_weighted(j),b%smd(j),b%smd_weighted(j)]
                scl=maxval(abs(x(:,j)))
                if (scl==0.0_dp) scl=1.0_dp
                do i=1,4
                    call check(actual(i),row(i),scl)
                end do
                do i=5,6
                    call check(actual(i),row(i),1.0_dp)
                end do
            end do
        end do
        deallocate(t,p,x)
    end do
    close(u)
    ! Verify the public result methods and use of the original clipping rule.
    ic=cases+1
    n=120; allocate(t(n),p(n),x(n,2),y(n))
    do i=1,n
        t(i)=mod(i,2); x(i,:)=[1.0_dp,sin(real(i,dp))]
        y(i)=0.3_dp+0.5_dp*x(i,2)+real(t(i),dp)+0.1_dp*cos(real(i,dp))
        p(i)=0.15_dp+0.7_dp*(x(i,2)+1.0_dp)/2.0_dp
    end do
    bounds=[0.2_dp,0.8_dp]
    fit=teffects_fit(y,x,t,'ipw',propensity_exog=x,effect_group=1,ps_bounds=bounds)
    if (fit%status/=0) error stop 'fitted logit integration'
    o=fit%overlap_summary(); oo=overlap_summary(t,fit%propensity_raw,bounds)
    if (o%status/=0.or.any(o%nobs/=oo%nobs)) error stop 'fitted overlap'
    call check(maxval(abs(o%median-oo%median)),0.0_dp,1.0_dp)
    do g=-1,1
        b=fit%balance_table(effect_group=g); bb=balance_table(t,fit%propensity_raw,x,g,bounds)
        if (b%status/=0.or.b%effect_group/=g) error stop 'fitted balance'
        call check(b%smd_weighted(2),bb%smd_weighted(2),1.0_dp)
    end do
    b=fit%balance_table()
    if (b%effect_group/=-1) error stop 'default target is ATE'
    fit=teffects_fit(y,x,t,'ipw',propensity=p,ps_bounds=bounds)
    b=fit%balance_table()
    if (b%status==0) error stop 'no stored selection design'
    b=fit%balance_table(x); bb=balance_table(t,p,x,ps_bounds=bounds)
    if (b%status/=0) error stop 'supplied scores'
    call check(b%smd_weighted(2),bb%smd_weighted(2),1.0_dp)
    o=fit%overlap_summary()
    if (o%status/=0.or.sum(o%n_below)/=count(p<bounds(1))) error stop 'raw scores'
    fit=teffects_fit(y,x,t,'ra')
    o=fit%overlap_summary(); b=fit%balance_table(x)
    if (o%status==0.or.b%status==0) error stop 'RA dummy scores must not be used'
    deallocate(t,p,x,y)
    ! Invalid inputs and one-observation overlap groups.
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    o=overlap_summary([0,1],[0.0_dp,1.0_dp])
    if (o%status/=0.or.any(o%median/=[0.0_dp,1.0_dp])) error stop 'singleton groups'
    o=overlap_summary([0,0],[0.1_dp,0.2_dp]); if (o%status==0) error stop 'one group'
    o=overlap_summary([0,2],[0.1_dp,0.2_dp]); if (o%status==0) error stop 'nonbinary'
    o=overlap_summary([0,1],[nan,0.2_dp]); if (o%status==0) error stop 'NaN propensity'
    o=overlap_summary([0,1],[-0.1_dp,0.2_dp]); if (o%status==0) error stop 'invalid propensity'
    o=overlap_summary([0,1],[0.1_dp]); if (o%status==0) error stop 'wrong length'
    o=overlap_summary([0,1],[0.1_dp,0.2_dp],[0.9_dp,0.1_dp]); if (o%status==0) error stop 'bounds order'
    b=balance_table([0,1],[0.1_dp,0.2_dp],reshape([1.0_dp,2.0_dp],[2,1]))
    if (b%status==0) error stop 'singleton balance'
    allocate(t(4),p(4),x(4,1)); t=[0,1,0,1]; p=[0.0_dp,1.0_dp,0.4_dp,0.6_dp]; x(:,1)=[0,1,2,3]
    b=balance_table(t,p,x,ps_bounds=[0.0_dp,1.0_dp]); if (b%status==0) error stop 'unclipped endpoint'
    b=balance_table(t,p,x,effect_group=2); if (b%status==0) error stop 'invalid target'
    b=balance_table(t,p,x(:3,:)); if (b%status==0) error stop 'wrong shape'
    x(1,1)=nan; b=balance_table(t,p,x); if (b%status==0) error stop 'NaN covariate'
    deallocate(t,p,x)
    ! Linear-memory large dataset; identical covariates in each group.
    n=100000; allocate(t(n),p(n),x(n,2))
    do i=1,n
        t(i)=mod(i,2); p(i)=0.5_dp; x(i,:)=[1.0_dp,real((i-1)/2,dp)]
    end do
    o=overlap_summary(t,p); b=balance_table(t,p,x)
    if (o%status/=0.or.b%status/=0.or.any(o%nobs/=n/2)) error stop 'large sample'
    call check(b%smd(2),0.0_dp,1.0_dp); call check(b%smd_weighted(2),0.0_dp,1.0_dp)
    call check(o%median(1),0.5_dp,1.0_dp)
    print *, 'PASS:',cases,' datasets, ',checks,' numerical/count checks; max scaled error=',errmax
contains
    subroutine check(a,e,s)
        real(dp),intent(in) :: a,e,s
        real(dp) :: err
        checks=checks+1
        if (ieee_is_nan(e)) then
            if (.not.ieee_is_nan(a)) error stop 'expected NaN'
            return
        end if
        if (.not.ieee_is_finite(a)) error stop 'unexpected nonfinite value'
        err=abs(a/max(abs(e),s)-e/max(abs(e),s))
        errmax=max(errmax,err)
        if (err>2.0e-11_dp) then
            print *, 'case/group/column/check:',ic,g,j,checks,' got/want/error:',a,e,err
            error stop 'reference comparison'
        end if
    end subroutine check
end program test_teffects_diagnostics
