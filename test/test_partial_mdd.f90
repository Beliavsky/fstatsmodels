! SPDX-License-Identifier: MIT
program test_partial_mdd
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan, ieee_is_finite
    use statsmodels_martingale_difference, only : partial_mdd_statistics, partial_mdd_test, &
        partial_mdd_results, partial_mdd_test_results, mdd_statistics, mdd_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    implicit none
    type(partial_mdd_results) :: s, a
    type(partial_mdd_test_results) :: t, v
    type(mdd_results) :: original
    real(dp), allocatable :: x(:,:), y(:,:), z(:,:), draws(:), big(:), vec(:)
    real(dp) :: expected(10), err=0.0_dp, nan, inf, sc, unit_sc, beta_sc, residual_sc
    integer :: io, nc, c, n, p, q, m, nb, seed, e, cd, rd, dd, overflow, ne, j, checks=0, ndraws=0, negative=0, ns
    integer, allocatable :: before(:), after(:)
    character(len=512) :: path
    path='test/fixtures/partial_mdd_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,q,m,nb,seed,e,cd,rd,dd,overflow,ne
        allocate(x(n,p),y(n,q),z(n,m),draws(nb))
        read(io,*) x
        read(io,*) y
        read(io,*) z
        read(io,*) expected
        s=partial_mdd_statistics(x,y,z)
        call require(s%status==mdd_success,'statistics status')
        call require(s%nobs==n.and.s%ndim==p.and.s%nresponse==q.and.s%ncontrols==m,'dimensions')
        call require(s%scale_exponent==e,'unit exponent')
        call require(s%control_degenerate.eqv.(cd==1),'control degeneracy')
        call require(s%residual_degenerate.eqv.(rd==1),'residual degeneracy')
        call require(s%joint_degenerate.eqv.(dd==1),'joint degeneracy')
        ! Numerical zero caused by exact orthogonality need not agree in the
        ! sign of tiny roundoff; overflow checks are restricted to substantial
        ! physical quantities (true huge nonzero estimates).
        sc=max(abs(expected(3)),expected(7)*expected(8))
        if (abs(expected(3))>1.0e-12_dp*sc.or..not.ieee_is_nan(expected(4))) then
            if (abs(expected(3))>1.0e-12_dp*sc.or.abs(expected(5))>1.0e-12_dp) &
                call require(s%units_overflow.eqv.(overflow==1),'overflow flag')
        end if
        unit_sc=abs(expected(1))
        if (abs(expected(3))>1.0e-12_dp*sc.or.expected(3)==0.0_dp) then
            call near(s%pmdd,expected(1),unit_sc,'physical partial MDD')
        end if
        call near(s%pmdc,expected(2),1.0_dp,'partial MDC')
        call near(s%scaled_pmdd,expected(3),sc,'scaled partial MDD')
        beta_sc=max(1.0_dp,abs(expected(5)))
        if (abs(expected(5))>1.0e-12_dp.or.cd==1) &
            call near(s%projection_beta,expected(4),abs(expected(4)),'physical coefficient')
        call near(s%scaled_projection_beta,expected(5),beta_sc,'scaled coefficient')
        call near(s%scaled_control_norm,expected(6),1.0_dp,'control norm')
        residual_sc=max(1.0_dp,expected(7))
        call near(s%scaled_residual_norm,expected(7),residual_sc,'residual norm')
        call near(s%scaled_joint_norm,expected(8),1.0_dp,'joint norm')
        if (s%pmdc< -1.0e-12_dp) negative=negative+1
        t=partial_mdd_test(x,y,z,nb,seed)
        if (rd==1.or.dd==1) then
            call require(t%status==mdd_degenerate,'degenerate test')
            call require(.not.allocated(t%draws).and.ieee_is_nan(t%pvalue),'degenerate inference')
        else
            call require(t%status==mdd_success,'test status')
            call require(t%nresamples==nb.and.t%seed==seed,'test options')
            call near(t%statistic,s%scaled_pmdd,sc,'observed statistic')
            call near(t%pvalue,expected(9),1.0_dp,'pvalue')
            call near(t%mcse,expected(10),1.0_dp,'MCSE')
            if (nb>0) then
                read(io,*) draws
                call require(allocated(t%draws),'allocated draws')
                call require(size(t%draws)==nb,'draw count')
                do j=1,nb
                    call near(t%draws(j),draws(j),max(sc,abs(draws(j))),'permutation draw')
                    ndraws=ndraws+1
                end do
                call require(t%n_extreme==ne,'exceedance count')
            else
                call require(.not.allocated(t%draws),'no draws')
            end if
        end if
        ! Exercise all seven mixed/vector overloads as available.
        if (p==1) then
            a=partial_mdd_statistics(x(:,1),y,z)
            v=partial_mdd_test(x(:,1),y,z,nb,seed)
            call compare_generic()
        end if
        if (q==1) then
            a=partial_mdd_statistics(x,y(:,1),z)
            v=partial_mdd_test(x,y(:,1),z,nb,seed)
            call compare_generic()
        end if
        if (m==1) then
            a=partial_mdd_statistics(x,y,z(:,1))
            v=partial_mdd_test(x,y,z(:,1),nb,seed)
            call compare_generic()
        end if
        if (p==1.and.q==1) then
            a=partial_mdd_statistics(x(:,1),y(:,1),z)
            v=partial_mdd_test(x(:,1),y(:,1),z,nb,seed)
            call compare_generic()
        end if
        if (p==1.and.m==1) then
            a=partial_mdd_statistics(x(:,1),y,z(:,1))
            v=partial_mdd_test(x(:,1),y,z(:,1),nb,seed)
            call compare_generic()
        end if
        if (q==1.and.m==1) then
            a=partial_mdd_statistics(x,y(:,1),z(:,1))
            v=partial_mdd_test(x,y(:,1),z(:,1),nb,seed)
            call compare_generic()
        end if
        if (p==1.and.q==1.and.m==1) then
            a=partial_mdd_statistics(x(:,1),y(:,1),z(:,1))
            v=partial_mdd_test(x(:,1),y(:,1),z(:,1),nb,seed)
            call compare_generic()
        end if
        deallocate(x,y,z,draws)
    end do
    close(io)
    c=nc+1
    vec=[-3.0_dp,-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    s=partial_mdd_statistics(vec,vec**2,0.0_dp*vec)
    original=mdd_statistics(vec,vec**2)
    call near(s%pmdd,original%mdd2_unbiased,abs(original%mdd2_unbiased),'constant Z reduces to MDD')
    call near(s%pmdc,original%mdc2_unbiased,1.0_dp,'constant Z reduces to MDC')
    a=partial_mdd_statistics(vec*4.0_dp+32.0_dp,vec**2*8.0_dp-10.0_dp,0.0_dp*vec)
    call near(a%pmdc,s%pmdc,1.0_dp,'translation and common predictor scaling')
    call near(a%pmdd,s%pmdd*256.0_dp,abs(a%pmdd),'physical scaling')
    s=partial_mdd_statistics(vec(:3),vec(:3),vec(:3))
    call require(s%status==mdd_invalid,'short sample')
    s=partial_mdd_statistics(vec,vec,vec(:7))
    call require(s%status==mdd_invalid,'shape mismatch')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    s=partial_mdd_statistics(vec,vec,[vec(:7),nan])
    call require(s%status==mdd_invalid,'nonfinite controls')
    s=partial_mdd_statistics(vec,[vec(:7),inf],vec)
    call require(s%status==mdd_invalid,'nonfinite response')
    s=partial_mdd_statistics([vec(:7),nan],vec,vec)
    call require(s%status==mdd_invalid,'nonfinite predictors')
    allocate(x(8,0))
    s=partial_mdd_statistics(x,vec,vec)
    call require(s%status==mdd_invalid,'empty columns')
    s=partial_mdd_statistics(vec,x,vec)
    call require(s%status==mdd_invalid,'empty response columns')
    s=partial_mdd_statistics(vec,vec,x)
    call require(s%status==mdd_invalid,'empty control columns')
    deallocate(x)
    t=partial_mdd_test(vec,vec**2,vec,nresamples=-1)
    call require(t%status==mdd_invalid,'negative count')
    t=partial_mdd_test(vec,vec**2,vec,seed=0)
    call require(t%status==mdd_invalid,'invalid seed')
    t=partial_mdd_test(vec,vec**2,vec,seed=2147483647)
    call require(t%status==mdd_invalid,'upper seed')
    t=partial_mdd_test(vec,vec**2,vec,nresamples=1000001)
    call require(t%status==mdd_budget,'resample limit')
    allocate(big(30000)); big=1.0_dp
    s=partial_mdd_statistics(big,big,big)
    call require(s%status==mdd_budget,'work limit')
    deallocate(big)
    call random_seed(size=ns)
    allocate(before(ns),after(ns))
    call random_seed(get=before)
    t=partial_mdd_test(vec,vec**2,cos(vec))
    v=partial_mdd_test(vec,vec**2,cos(vec),199,12345)
    call random_seed(get=after)
    call require(all(before==after),'no global RNG modification')
    call require(t%status==mdd_success.and.v%status==mdd_success,'default test status')
    call require(all(t%draws==v%draws),'reproducibility and defaults')
    print '(a,i0,a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',nc,' datasets; ',ndraws,' draws; ',negative, &
        ' negative estimates; ',checks,' checks; max scaled discrepancy ',err
contains
    subroutine compare_generic()
        call require(a%status==s%status.and.v%status==t%status,'generic statuses')
        call near(a%pmdc,s%pmdc,1.0_dp,'generic estimate')
        call near(v%pvalue,t%pvalue,1.0_dp,'generic test')
    end subroutine compare_generic
    subroutine require(ok,what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not.ok) then
            print *, 'case ',c,': ',what
            error stop 1
        end if
        checks=checks+1
    end subroutine require
    subroutine near(actual,ref,scale_ref,what)
        real(dp), intent(in) :: actual,ref,scale_ref
        character(len=*), intent(in) :: what
        real(dp) :: delta,scale0
        if (ieee_is_nan(ref)) then
            call require(ieee_is_nan(actual),what)
            return
        end if
        call require(ieee_is_finite(actual),what//' finite')
        scale0=max(abs(ref),scale_ref,tiny(1.0_dp))
        delta=abs(actual/scale0-ref/scale0)
        err=max(err,delta)
        if (delta>2.0e-10_dp) print *, 'actual, expected, scale, error: ',actual,ref,scale0,delta
        call require(delta<=2.0e-10_dp,what)
    end subroutine near
end program test_partial_mdd
