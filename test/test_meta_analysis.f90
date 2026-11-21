! SPDX-License-Identifier: MIT
! Independent numerical regressions against statsmodels 0.14.6 meta_analysis.
program test_meta_analysis
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_meta_analysis, only : meta_analysis_results, meta_effects, &
        combine_effects, effectsize_smd, effectsize_2proportions
    implicit none
    integer, parameter :: dp = real64
    type(meta_analysis_results) :: fit
    type(meta_effects) :: es
    integer :: nc, ic, k, unit, failures, t_flag, i, n_pooled, n_smd, n_prop
    real(dp) :: alpha, maxdiff, err, bounds(2), nan_value
    real(dp) :: max_pool, max_smd, max_prop
    real(dp) :: ref(16), actual(16), refci(2,4), actci(2,4)
    real(dp), allocatable :: effect(:),variance(:),ref_fe(:),ref_re(:),ref_rel_fe(:),ref_rel_re(:)
    real(dp), allocatable :: a(:),b(:),c(:),d(:),n1(:),n2(:),refe(:),refv(:)
    character(len=70) :: name
    character(len=16) :: method, statistic, correction
    failures=0
    n_pooled=0
    n_smd=0
    n_prop=0
    max_pool=0.0_dp
    max_smd=0.0_dp
    max_prop=0.0_dp

    open(newunit=unit,file='test/data/meta_analysis_combine.txt',status='old',action='read')
    read(unit,*) nc
    do ic=1,nc
        read(unit,*) name
        read(unit,*) k,method,t_flag,alpha
        allocate(effect(k),variance(k),ref_fe(k),ref_re(k),ref_rel_fe(k),ref_rel_re(k))
        read(unit,*) effect
        read(unit,*) variance
        read(unit,*) ref
        do i=1,4
            read(unit,*) refci(:,i)
        end do
        read(unit,*) ref_fe
        read(unit,*) ref_re
        read(unit,*) ref_rel_fe
        read(unit,*) ref_rel_re
        fit=combine_effects(effect,variance,method,alpha,use_t=t_flag==1)
        if (fit%status/=0) then
            print '(A,A,A,I0,2A)',trim(name),' pooling failed (status ', ' ',fit%status,'): ',trim(fit%message)
            failures=failures+1
        else
            actual=[fit%tau2,fit%q,fit%q_re,fit%pvalue_q,fit%i2,fit%h2, &
                fit%mean_effect_fe,fit%mean_effect_re,fit%var_eff_w_fe,fit%var_eff_w_re, &
                fit%sd_eff_w_fe,fit%sd_eff_w_re,fit%scale_hksj_fe,fit%scale_hksj_re, &
                fit%var_hksj_fe,fit%var_hksj_re]
            actci(:,1)=fit%ci_fe
            actci(:,2)=fit%ci_re
            actci(:,3)=fit%ci_hksj_fe
            actci(:,4)=fit%ci_hksj_re
            maxdiff=max(maxval(abs(actual-ref)),maxval(abs(actci-refci)), &
                maxval(abs(fit%weights_fe-ref_fe)), maxval(abs(fit%weights_re-ref_re)), &
                maxval(abs(fit%weights_rel_fe-ref_rel_fe)),maxval(abs(fit%weights_rel_re-ref_rel_re)))
            max_pool=max(max_pool,maxdiff)
            if (maxdiff>1.0e-7_dp) then
                print '(A,A,ES14.6)',trim(name),' pooling reference mismatch ',maxdiff
                print *, 'max scalar delta', maxval(abs(actual-ref)), 'CI',maxval(abs(actci-refci))
                print *, 'tau2 computed/reference',fit%tau2,ref(1)
                failures=failures+1
            else
                n_pooled=n_pooled+1
            end if
        end if
        deallocate(effect,variance,ref_fe,ref_re,ref_rel_fe,ref_rel_re)
    end do
    close(unit)

    open(newunit=unit,file='test/data/meta_analysis_smd.txt',status='old',action='read')
    read(unit,*) nc
    do ic=1,nc
        read(unit,*) name
        read(unit,*) k
        allocate(a(k),b(k),c(k),d(k),n1(k),n2(k),refe(k),refv(k))
        read(unit,*) a
        read(unit,*) b
        read(unit,*) n1
        read(unit,*) c
        read(unit,*) d
        read(unit,*) n2
        read(unit,*) refe
        read(unit,*) refv
        es=effectsize_smd(a,b,n1,c,d,n2)
        if (es%status/=0) then
            print *, trim(name),' SMD failed ',trim(es%message)
            failures=failures+1
        else
            err=max(maxval(abs(es%effect-refe)),maxval(abs(es%variance-refv)))
            max_smd=max(max_smd,err)
            if (err>1.0e-12_dp) then
                print *, trim(name),' SMD mismatch',err
                failures=failures+1
            else
                n_smd=n_smd+1
            end if
        end if
        deallocate(a,b,n1,c,d,n2,refe,refv)
    end do
    close(unit)

    open(newunit=unit,file='test/data/meta_analysis_proportions.txt',status='old',action='read')
    read(unit,*) nc
    do ic=1,nc
        read(unit,*) name
        read(unit,*) k,statistic,correction
        allocate(a(k),b(k),c(k),d(k),refe(k),refv(k))
        read(unit,*) a
        read(unit,*) b
        read(unit,*) c
        read(unit,*) d
        read(unit,*) refe
        read(unit,*) refv
        select case (correction)
        case ('none')
            es=effectsize_2proportions(a,b,c,d,statistic)
        case ('tac')
            es=effectsize_2proportions(a,b,c,d,statistic,zero_method='tac')
        case ('clip')
            bounds=[1.0e-5_dp,1.0_dp-1.0e-5_dp]
            es=effectsize_2proportions(a,b,c,d,statistic,zero_method='clip',clip_bounds=bounds)
        case ('add')
            es=effectsize_2proportions(a,b,c,d,statistic,zero_correction=0.5_dp)
        end select
        if (es%status/=0) then
            print *, trim(name),' proportions failed ',trim(es%message)
            failures=failures+1
        else
            err=max(maxval(abs(es%effect-refe)),maxval(abs(es%variance-refv)))
            max_prop=max(max_prop,err)
            if (err>1.0e-10_dp) then
                print *, trim(name),' proportions mismatch',err
                failures=failures+1
            else
                n_prop=n_prop+1
            end if
        end if
        deallocate(a,b,c,d,refe,refv)
    end do
    close(unit)

    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=combine_effects([nan_value,1.0_dp],[0.1_dp,0.1_dp])
    call expect_invalid('nonfinite effect',fit%status)
    fit=combine_effects([0.1_dp],[0.2_dp])
    call expect_invalid('single study',fit%status)
    fit=combine_effects([0.1_dp,0.2_dp],[0.1_dp])
    call expect_invalid('mismatched arrays',fit%status)
    fit=combine_effects([0.1_dp,0.2_dp],[-0.1_dp,0.1_dp])
    call expect_invalid('negative variance',fit%status)
    fit=combine_effects([0.1_dp,0.2_dp],[0.1_dp,0.1_dp],method_re='mystery')
    call expect_invalid('unknown tau method',fit%status)
    fit=combine_effects([0.1_dp,0.2_dp],[0.1_dp,0.1_dp],alpha=1.0_dp)
    call expect_invalid('alpha boundary',fit%status)
    fit=combine_effects([1.0_dp,2.0_dp,3.0_dp,4.0_dp], &
        [0.1_dp,0.1_dp,0.1_dp,0.1_dp],method_re='pm',atol=1.0e-20_dp,maxiter=1)
    if (fit%status/=2) then
        print *, 'Expected nonconvergence warning after one Paule-Mandel iteration'
        failures=failures+1
    end if
    fit=combine_effects([0.0_dp,0.0_dp,0.0_dp],[0.1_dp,0.1_dp,0.1_dp],method_re='dl')
    call expect_invalid('raw DL inadmissible random variance',fit%status)
    fit=combine_effects([0.0_dp,0.0_dp,0.0_dp],[0.1_dp,0.1_dp,0.1_dp],method_re='dl',truncate_dl=.true.)
    if (fit%status/=0.or.abs(fit%tau2)>1.0e-12_dp) then
        print *, 'DL zero truncation failed'
        failures=failures+1
    end if
    fit=combine_effects([0.0_dp,0.0_dp,0.0_dp],[0.1_dp,0.1_dp,0.1_dp],method_re='pm')
    if (fit%status/=0.or.abs(fit%tau2)>1.0e-12_dp) then
        print *, 'PM zero-heterogeneity boundary failed'
        failures=failures+1
    end if
    es=effectsize_smd([1.0_dp],[0.0_dp],[10.0_dp],[0.2_dp],[0.0_dp],[12.0_dp])
    call expect_invalid('degenerate pooled SD',es%status)
    es=effectsize_2proportions([0.0_dp],[20.0_dp],[4.0_dp],[20.0_dp],statistic='or')
    call expect_invalid('unadjusted odds ratio at zero',es%status)
    es=effectsize_2proportions([1.0_dp],[20.0_dp],[3.0_dp],[20.0_dp],statistic='unknown')
    call expect_invalid('invalid proportion statistic',es%status)
    es=effectsize_2proportions([1.0_dp],[20.0_dp],[3.0_dp],[20.0_dp], &
        zero_method='clip',clip_bounds=[0.0_dp,1.0_dp])
    call expect_invalid('invalid clip bounds',es%status)
    es=effectsize_2proportions([21.0_dp],[20.0_dp],[3.0_dp],[20.0_dp])
    call expect_invalid('invalid event count',es%status)
    es=effectsize_2proportions([0.0_dp],[20.0_dp],[3.0_dp],[20.0_dp], &
        zero_method='clip',clip_bounds=[1.0e-5_dp,1.0_dp-1.0e-5_dp],statistic='or')
    if (es%status/=0) then
        print *, 'Clipped log odds ratio failed'
        failures=failures+1
    end if

    print '(A,I0,A,I0,A,I0,A,I0)', &
        'META_ANALYSIS: ',n_pooled,' pooling + ',n_smd,' SMD + ',n_prop, &
        ' proportions reference cases passed; failures=',failures
    print '(A,3(1X,ES12.3))', 'Reference maxima (pooling, SMD, proportions):', &
        max_pool,max_smd,max_prop
    if (failures/=0) error stop 'meta_analysis regression failed'
contains
    subroutine expect_invalid(label,status)
        character(len=*), intent(in) :: label     !! Negative test diagnostic
        integer, intent(in) :: status             !! Nonzero expected
        if (status==0) then
            print *, 'Expected failure for ',label
            failures=failures+1
        end if
    end subroutine expect_invalid
end program test_meta_analysis
