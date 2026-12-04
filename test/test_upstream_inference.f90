! SPDX-License-Identifier: MIT
program test_upstream_inference
    use iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels_rates, only: poisson_rate_test_result, nonequivalence_poisson_2indep
    use statsmodels_proportion, only: samplesize_confint_proportion
    use statsmodels_gof, only: chisquare_effectsize
    use statsmodels_weightstats, only: ztest, zconfint, ztost, weighted_test_result, &
        weighted_interval_result, weighted_tost_result
    implicit none
    type(poisson_rate_test_result) :: r
    type(weighted_test_result) :: z
    type(weighted_interval_result) :: ci
    type(weighted_tost_result) :: t
    type(weighted_test_result), allocatable :: zm(:)
    type(weighted_interval_result), allocatable :: cm(:)
    type(weighted_tost_result), allocatable :: tm(:)
    real(dp), allocatable :: x(:), y(:), a2(:,:), b2(:,:), ev(:)
    real(dp) :: e1,e2,lo,hi,pr,h,a,df,nn,v,dd,expected(9),err,mx=0.0_dp,scale
    integer :: u,ncase,i,c1,c2,n,m,checks=0,total=0
    character(len=20) :: method,mode,alt
    open(newunit=u,file='test/data/upstream_inference_reference.txt',status='old',action='read')
    read(u,*) ncase
    do i=1,ncase
        read(u,*) c1,e1,c2,e2,lo,hi,method,mode,expected(1:6)
        r=nonequivalence_poisson_2indep(c1,e1,c2,e2,lo,hi,method,mode)
        if(r%status/=0) then
            print *, i,r%message; error stop 'rate status'
        end if
        call cmp([r%statistic,r%pvalue,r%statistic_lower,r%pvalue_lower,r%statistic_upper,r%pvalue_upper],expected(:6))
    end do
    total=total+ncase
    read(u,*) ncase
    do i=1,ncase
        read(u,*) pr,h,a,v
        call cmp([samplesize_confint_proportion(pr,h,a)],[v])
    end do
    total=total+ncase
    read(u,*) ncase
    do i=1,ncase
        read(u,*) n,nn,df
        allocate(x(n),y(n))
        read(u,*) x
        read(u,*) y
        read(u,*) expected(:4)
        call cmp([chisquare_effectsize(x,y),chisquare_effectsize(x,y,cohen=.false.), &
            chisquare_effectsize(x,y,[nn,df]),chisquare_effectsize(x,y,[nn,df],.false.)],expected(:4))
        a2=reshape(x,[n,1]); b2=reshape([y,x],[n,2])
        ev=chisquare_effectsize(a2,b2)
        call cmp(ev,[expected(1),0.0_dp])
        ev=chisquare_effectsize(transpose(a2),transpose(b2),axis=2)
        call cmp(ev,[expected(1),0.0_dp])
        deallocate(x,y)
    end do
    total=total+ncase
    read(u,*) ncase
    do i=1,ncase
        read(u,*) n,m,dd,v,a,alt,mode,lo,hi
        allocate(x(n),y(m))
        read(u,*) x
        if(m>0) read(u,*) y
        read(u,*) expected
        if(m>0) then
            z=ztest(x,y,v,alt,mode,dd)
            ci=zconfint(x,y,v,a,alt,'pooled',dd)
            t=ztost(x,lo,hi,y,mode,dd)
        else
            z=ztest(x,value=v,alternative=alt,usevar=mode,ddof=dd)
            ci=zconfint(x,value=v,alpha=a,alternative=alt,ddof=dd)
            t=ztost(x,lo,hi,usevar=mode,ddof=dd)
        end if
        if(z%status/=0.or.ci%status/=0.or.t%status/=0) error stop 'z status'
        call cmp([z%statistic,z%pvalue,ci%lower,ci%upper,t%pvalue,t%statistic_low,t%pvalue_low, &
            t%statistic_upp,t%pvalue_upp],expected)
        a2=reshape([x,x],[n,2]); b2=reshape(y,[m,1])
        if(m>0) then
            zm=ztest(a2,b2,v,alt,mode,dd)
            cm=zconfint(a2,b2,v,a,alt,'pooled',dd)
            tm=ztost(a2,lo,hi,b2,mode,dd)
        else
            zm=ztest(a2,value=v,alternative=alt,usevar=mode,ddof=dd)
            cm=zconfint(a2,value=v,alpha=a,alternative=alt,ddof=dd)
            tm=ztost(a2,lo,hi,usevar=mode,ddof=dd)
        end if
        if(size(zm)/=2.or.size(cm)/=2.or.size(tm)/=2) error stop 'matrix shape'
        if(any(zm%status/=0).or.any(cm%status/=0).or.any(tm%status/=0)) error stop 'matrix status'
        call cmp(zm%statistic,[expected(1),expected(1)])
        call cmp(cm%lower,[expected(3),expected(3)])
        call cmp(cm%upper,[expected(4),expected(4)])
        call cmp(tm%pvalue,[expected(5),expected(5)])
        ! Test scale invariance without requiring huge physical sample variances.
        scale=1.0e150_dp
        if(mod(i,2)==0) scale=1.0e-150_dp
        if(m>0) then
            z=ztest(x*scale,y*scale,v*scale,alt,mode,dd)
        else
            z=ztest(x*scale,value=v*scale,alternative=alt,usevar=mode,ddof=dd)
        end if
        if(z%status/=0) error stop 'scale status'
        call cmp([z%statistic,z%pvalue],expected(:2))
        deallocate(x,y)
    end do
    total=total+ncase
    close(u)
    r=nonequivalence_poisson_2indep(2,1.0_dp,3,1.0_dp,2.0_dp,1.0_dp)
    if(r%status==0) error stop 'invalid margins'
    if(.not.ieee_is_nan(samplesize_confint_proportion(-0.1_dp,0.1_dp))) error stop 'invalid proportion'
    if(.not.ieee_is_nan(samplesize_confint_proportion(0.5_dp,0.0_dp))) error stop 'zero width'
    if(.not.ieee_is_nan(chisquare_effectsize([1.0_dp,-1.0_dp],[1.0_dp,1.0_dp]))) error stop 'negative cell'
    if(ieee_is_finite(chisquare_effectsize([1.0_dp,0.0_dp],[1.0_dp,1.0_dp]))) error stop 'zero null cell'
    z=ztest([1.0_dp,2.0_dp],ddof=2.0_dp)
    if(z%status==0) error stop 'invalid ddof'
    ci=zconfint([1.0_dp,2.0_dp],usevar='unequal')
    if(ci%status==0) error stop 'invalid zconfint method'
    t=ztost([1.0_dp,2.0_dp],2.0_dp,1.0_dp)
    if(t%status==0) error stop 'invalid equivalence bounds'
    checks=checks+8
    print *, 'UPSTREAM INFERENCE PASS: cases=',total,', checks=',checks,', max scaled error=',mx
contains
    subroutine cmp(got,ref)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: ref(:)
        integer :: j
        if(size(got)/=size(ref)) error stop 'shape'
        do j=1,size(ref)
            if(ieee_is_nan(ref(j))) then
                if(.not.ieee_is_nan(got(j))) error stop 'expected NaN'
            else if(.not.ieee_is_finite(ref(j))) then
                if(ieee_is_finite(got(j)).or.ieee_is_nan(got(j))) error stop 'expected infinity'
                if(sign(1.0_dp,got(j))/=sign(1.0_dp,ref(j))) error stop 'infinity sign'
            else
                if(.not.ieee_is_finite(got(j))) error stop 'nonfinite result'
                err=abs(got(j)-ref(j))/max(1.0_dp,abs(ref(j)))
                mx=max(mx,err)
                if(err>2.0e-9_dp) then
                    print *, 'case',i,'field',j,'got/ref',got(j),ref(j),err
                    error stop 'reference mismatch'
                end if
            end if
            checks=checks+1
        end do
    end subroutine cmp
end program test_upstream_inference
