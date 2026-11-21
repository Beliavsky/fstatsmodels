! SPDX-License-Identifier: MIT
program test_diagnostic_gen
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : binned_chisquare_results, ordinal_choice_results, &
        ordinal_choice_matrix_results, ordinal_comparison_results, &
        ordinal_comparison_matrix_results, test_chisquare_binning, &
        prob_larger_ordinal_choice, prob_larger_2ordinal, &
        cov_multinomial, var_multinomial
    implicit none
    integer, parameter :: dp=real64
    type(binned_chisquare_results) :: binned
    type(ordinal_choice_results) :: item
    type(ordinal_choice_matrix_results) :: om
    type(ordinal_comparison_results) :: compare
    type(ordinal_comparison_matrix_results) :: compares, broadcast
    real(dp), allocatable :: observed(:,:), expected(:,:), key(:), freq(:,:), expected_binned(:,:), &
        resid_binned(:,:), bchi(:), p1(:,:), p2(:,:), middle(:,:), residual(:,:), &
        superiority1(:), superiority2(:), variance(:,:), cov(:,:,:), calc_cov(:,:,:)
    real(dp) :: stat,pval,refdf,refnc,refumvue,reflzd,refkrs,maxdiff
    real(dp) :: badprob(3), badmatrix(2,2)
    integer, allocatable :: sorting(:)
    integer :: ncal,nord,icase,n,k,g,sorted_flag,ordered_flag,override_df,u,i,j,code,checks

    open(newunit=u,file='test/fixtures/diagnostic_gen_reference.dat', &
        status='old',action='read')
    read(u,*) ncal,nord
    if (ncal < 200 .or. nord < 200) error stop 'Insufficient statsmodels reference cases'
    checks=0
    maxdiff=0.0_dp
    do icase=1,ncal
        read(u,*) n,k,g,sorted_flag,ordered_flag,override_df
        allocate(observed(n,k),expected(n,k),key(n),freq(g,k),expected_binned(g,k), &
            resid_binned(g,k),bchi(g),sorting(n))
        do i=1,n
            read(u,*) observed(i,:),expected(i,:),key(i)
        end do
        read(u,*) stat,pval,refdf,refnc,refumvue,reflzd,refkrs
        do i=1,g
            read(u,*) freq(i,:),expected_binned(i,:),resid_binned(i,:),bchi(i)
        end do
        read(u,*) sorting
        if (override_df>0) then
            if (sorted_flag==1) then
                binned=test_chisquare_binning(observed,expected,key,bins=g,df=override_df,ordered=ordered_flag==1)
            else
                binned=test_chisquare_binning(observed,expected,bins=g,df=override_df,ordered=ordered_flag==1)
            end if
        else
            if (sorted_flag==1) then
                binned=test_chisquare_binning(observed,expected,key,bins=g,ordered=ordered_flag==1)
            else
                binned=test_chisquare_binning(observed,expected,bins=g,ordered=ordered_flag==1)
            end if
        end if
        if (binned%status/=0) then
            print *, 'Binned chi-square failed case ',icase,': ',trim(binned%message)
            error stop 'Binned calibration error'
        end if
        call check('chisquare statistic',binned%statistic,stat)
        call check('chisquare p',binned%pvalue,pval)
        call check('nc',binned%nc,refnc)
        call check('nc_umvue',binned%nc_umvue,refumvue)
        call check('nc_lzd',binned%nc_lzd,reflzd)
        call check('nc_krs',binned%nc_krs,refkrs)
        if (binned%df/=nint(refdf)) error stop 'Binned chi-square df mismatch'
        checks=checks+1
        call check_matrix('binned observed frequencies',binned%freqs,freq)
        call check_matrix('binned expected frequencies',binned%probs,expected_binned)
        call check_matrix('binned pearson residuals',binned%resid_pearson,resid_binned)
        call check_vector('group chisquare',binned%chi2_stat_groups,bchi)
        if (any(binned%row_order/=sorting)) error stop 'Sorted calibration row IDs differ'
        if (binned%group_start(1)/=1 .or. binned%group_end(g)/=n) error stop 'Binning limits differ'
        checks=checks+2
        deallocate(observed,expected,key,freq,expected_binned,resid_binned,bchi,sorting)
    end do

    do icase=1,nord
        read(u,*) n,k
        allocate(p1(n,k),p2(n,k),middle(n,k),residual(n,k), &
            superiority1(n),superiority2(n),variance(n,k),cov(n,k,k))
        do i=1,n
            read(u,*) p1(i,:),p2(i,:),middle(i,:),residual(i,:), &
                superiority1(i),superiority2(i),variance(i,:)
            do j=1,k
                read(u,*) cov(i,j,:)
            end do
        end do
        om=prob_larger_ordinal_choice(p1)
        if (om%status/=0) error stop 'Ordinal matrix result invalid'
        call check_matrix('ordinal cdf mid',om%cdf_mid,middle)
        call check_matrix('ordinal probability residual',om%residual,residual)
        compares=prob_larger_2ordinal(p1,p2)
        if (compares%status/=0) error stop 'Ordinal comparison matrix status'
        call check_vector('ordinal p1',compares%prob1,superiority1)
        call check_vector('ordinal p2',compares%prob2,superiority2)
        calc_cov=cov_multinomial(p1,code)
        if (code/=0) error stop 'Invalid multinomial covariance matrix'
        do i=1,n
            call check_matrix('multinomial covariance',calc_cov(i,:,:),cov(i,:,:))
        end do
        call check_matrix('multinomial variance',var_multinomial(p1),variance)
        ! Public rank-1 and broadcast interfaces must return the same reference values.
        do i=1,n
            item=prob_larger_ordinal_choice(p1(i,:))
            if (item%status/=0) error stop 'Ordinal vector result invalid'
            call check_vector('ordinal vector cdf',item%cdf_mid,middle(i,:))
            call check_vector('ordinal vector residual',item%residual,residual(i,:))
            compare=prob_larger_2ordinal(p1(i,:),p2(i,:))
            if (compare%status/=0) error stop 'Ordinal comparison vector invalid'
            call check('probability 1',compare%prob1,superiority1(i))
            call check('probability 2',compare%prob2,superiority2(i))
            call check('sum of ordinal superiority',compare%prob1+compare%prob2,1.0_dp)
        end do
        broadcast=prob_larger_2ordinal(p1,p2(1,:))
        if (broadcast%status/=0) error stop 'Ordinal broadcast case invalid'
        do i=1,n
            compare=prob_larger_2ordinal(p1(i,:),p2(1,:))
            call check('broadcast second',broadcast%prob1(i),compare%prob1)
        end do
        broadcast=prob_larger_2ordinal(p1(1,:),p2)
        if (broadcast%status/=0) error stop 'Ordinal broadcast reverse invalid'
        do i=1,n
            compare=prob_larger_2ordinal(p1(1,:),p2(i,:))
            call check('broadcast first',broadcast%prob2(i),compare%prob2)
        end do
        deallocate(p1,p2,middle,residual,superiority1,superiority2,variance,cov,calc_cov)
    end do
    close(u)

    badprob=[-0.2_dp,0.4_dp,0.8_dp]
    item=prob_larger_ordinal_choice(badprob)
    if (item%status==0) error stop 'Accepted negative probability'
    checks=checks+1
    badprob=[0.2_dp,0.3_dp,0.4_dp]
    compare=prob_larger_2ordinal(badprob,[0.2_dp,0.3_dp,0.5_dp])
    if (compare%status==0) error stop 'Accepted probabilities not summing to one'
    checks=checks+1
    badprob=[0.2_dp,0.3_dp,0.5_dp]
    badprob(2)=ieee_value(0.0_dp,ieee_quiet_nan)
    item=prob_larger_ordinal_choice(badprob)
    if (item%status==0) error stop 'Accepted nonfinite probability'
    checks=checks+1
    badmatrix=0.5_dp
    binned=test_chisquare_binning(badmatrix,badmatrix,bins=3)
    if (binned%status==0) error stop 'Accepted bins exceeding number of observations'
    checks=checks+1
    binned=test_chisquare_binning(reshape([2.0_dp,1.0_dp,0.0_dp,3.0_dp,1.0_dp,3.0_dp, &
        2.0_dp,2.0_dp],[4,2]),reshape([2.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp, &
        2.0_dp,3.0_dp],[4,2]),bins=3,df=0)
    if (binned%status==0) error stop 'Accepted invalid degrees of freedom'
    checks=checks+1
    print '(A,I0,A,ES12.4)', 'DIAGNOSTIC_GEN PASSED: ',checks, &
        ' numerical and validation checks; max scaled discrepancy ',maxdiff
contains
    subroutine check(name,got,reference)
        character(len=*), intent(in) :: name       !! Name of statistic
        real(dp), intent(in) :: got                !! Fortran result
        real(dp), intent(in) :: reference          !! Python statsmodels reference
        real(dp) :: delta
        delta=abs(got-reference)/max(1.0_dp,abs(reference))
        maxdiff=max(maxdiff,delta)
        if (delta>2.0e-10_dp .or. .not.(delta>=0.0_dp)) then
            print *, 'FAILED ',trim(name),': ',got,reference,delta
            error stop 'Unexpected numerical discrepancy'
        end if
        checks=checks+1
    end subroutine check
    subroutine check_vector(name,got,reference)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: reference(:)
        integer :: jj
        if (size(got)/=size(reference)) error stop 'Vector shape'
        do jj=1,size(got)
            call check(name,got(jj),reference(jj))
        end do
    end subroutine check_vector
    subroutine check_matrix(name,got,reference)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: got(:,:)
        real(dp), intent(in) :: reference(:,:)
        integer :: ii
        if (any(shape(got)/=shape(reference))) error stop 'Matrix shape'
        do ii=1,size(got,1)
            call check_vector(name,got(ii,:),reference(ii,:))
        end do
    end subroutine check_matrix
end program test_diagnostic_gen
