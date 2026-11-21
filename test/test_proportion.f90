! SPDX-License-Identifier: MIT
program test_proportion
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_proportion
    implicit none
    integer, parameter :: dp = real64
    integer :: unit,ios,case_num,fail,c1,n1,c2,n2
    character(len=5) :: family
    character(len=24) :: method,comparison,alternative
    real(dp) :: value,alpha,low,upp,expected1,expected2,got1,got2,tolerance,diff,maxdiff
    type(proportion_interval_result) :: ci
    type(proportion_test_result) :: t
    case_num=0; fail=0; maxdiff=0.0_dp
    open(newunit=unit,file='test/fixtures/proportion_reference.txt',status='old',action='read')
    do
        read(unit,*,iostat=ios) family,c1,n1,c2,n2,value,alpha,low,upp, &
            method,comparison,alternative,expected1,expected2
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid proportion reference fixture'
        case_num=case_num+1
        got1=0.0_dp; got2=0.0_dp
        select case(trim(family))
        case('CI1')
            ci=proportion_confint(c1,n1,alpha=alpha,method=trim(method))
            if (ci%status==0) then
                got1=ci%lower; got2=ci%upper
            end if
        case('CI2')
            ci=confint_proportions_2indep(c1,n1,c2,n2,method=trim(method),compare=trim(comparison),alpha=alpha)
            if (ci%status==0) then
                got1=ci%lower; got2=ci%upper
            end if
        case('BT')
            t=binom_test(c1,n1,value,alternative=trim(alternative))
            if (t%status==0) got1=t%pvalue
        case('Z1')
            t=proportion_ztest(c1,n1,value,alternative=trim(alternative))
            if (t%status==0) then
                got1=t%statistic; got2=t%pvalue
            end if
        case('Z2')
            t=proportions_ztest([c1,c2],[n1,n2],value=value,alternative=trim(alternative))
            if (t%status==0) then
                got1=t%statistic; got2=t%pvalue
            end if
        case('ZT1')
            t=proportion_ztost(c1,n1,low,upp,trim(method))
            if (t%status==0) then
                got1=t%pvalue; got2=t%pvalue_lower
            end if
        case('ZT2')
            t=proportions_ztost([c1,c2],[n1,n2],low,upp,trim(method))
            if (t%status==0) then
                got1=t%pvalue; got2=t%pvalue_lower
            end if
        case('BTOS')
            t=binom_tost(c1,n1,low,upp)
            if (t%status==0) then
                got1=t%pvalue; got2=t%pvalue_lower
            end if
        case('TEST')
            t=test_proportions_2indep(c1,n1,c2,n2,value=value,method=trim(method), &
                compare=trim(comparison),alternative=trim(alternative))
            if (t%status==0) then
                got1=t%statistic; got2=t%pvalue
            end if
        case('TTOS')
            t=tost_proportions_2indep(c1,n1,c2,n2,low,upp,method=trim(method),compare=trim(comparison))
            if (t%status==0) then
                got1=t%pvalue; got2=t%pvalue_lower
            end if
        case('EFF')
            got1=proportion_effectsize(value,alpha)
        case default
            error stop 'Unknown proportion reference family'
        end select
        tolerance=2.0e-8_dp
        if ((family=='CI2' .or. family=='TEST') .and. method=='score') tolerance=1.0e-5_dp
        if (family=='TTOS' .and. method=='score') tolerance=1.0e-5_dp
        if (family=='CI1' .and. (method=='beta' .or. method=='jeffreys')) tolerance=1.0e-8_dp
        diff=max(abs(got1-expected1),abs(got2-expected2))
        maxdiff=max(maxdiff,diff/max(1.0_dp,abs(expected1),abs(expected2)))
        if (.not.ieee_is_finite(diff) .or. diff>tolerance*max(1.0_dp,abs(expected1),abs(expected2))) then
            fail=fail+1
            if (fail<=30) then
                print '(A,I0,2(1X,A),A,4(I0,1X))','FAIL ',case_num,trim(family),trim(method), &
                    ' counts ',c1,n1,c2,n2
                print '(A,2(ES22.12,1X),A,2(ES22.12,1X))',' got ',got1,got2,' expected ',expected1,expected2
                print '(A,ES12.4,2(1X,A))',' difference ',diff,trim(comparison),trim(alternative)
                if (family=='CI1' .or. family=='CI2') then
                    print '(A,I0,2A)',' CI status ',ci%status,' ',trim(ci%message)
                else if (family/='EFF') then
                    print '(A,I0,2A)',' Test status ',t%status,' ',trim(t%message)
                end if
            end if
        end if
    end do
    close(unit)
    print '(A,I0,A,I0,A,ES13.5)', 'Proportion reference cases: ',case_num,' failures: ',fail, &
        ' max normalized difference: ',maxdiff
    if (fail/=0) error stop 'Proportion references failed'
    call check_invalid_inputs()
    print '(A)','PROPORTION verification PASSED'
contains
    subroutine check_invalid_inputs()
        type(proportion_interval_result) :: ci0
        type(proportion_test_result) :: t0
        ci0=proportion_confint(-1,20)
        if (ci0%status==0) error stop 'Negative count incorrectly accepted'
        ci0=proportion_confint(1,0)
        if (ci0%status==0) error stop 'Zero denominator incorrectly accepted'
        ci0=proportion_confint(1,10,method='unknown')
        if (ci0%status==0) error stop 'Unknown CI method accepted'
        t0=binom_test(11,10)
        if (t0%status==0) error stop 'Count exceeding nobs incorrectly accepted'
        t0=proportion_ztest(1,20,0.5_dp,alternative='unknown')
        if (t0%status==0) error stop 'Unknown alternative accepted'
        t0=test_proportions_2indep(10,30,20,60,compare='unknown')
        if (t0%status==0) error stop 'Unknown comparison accepted'
        t0=tost_proportions_2indep(10,30,20,60,0.2_dp,0.1_dp)
        if (t0%status==0) error stop 'Reversed equivalence interval accepted'
        ci0=confint_proportions_2indep(10,20,20,30,alpha=1.0_dp)
        if (ci0%status==0) error stop 'Bad alpha accepted'
        if (ieee_is_finite(proportion_effectsize(-0.1_dp,0.3_dp))) error stop 'Bad effect size accepted'
    end subroutine
end program test_proportion
