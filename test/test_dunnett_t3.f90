! SPDX-License-Identifier: MIT
program test_dunnett_t3
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_multicomp, only: tukey_hsd_results, dunnett_t3, pairwise_dunnett_t3, pairwise_tukeyhsd, &
        studentized_maximum_modulus_cdf, studentized_maximum_modulus_sf, &
        studentized_maximum_modulus_ppf, studentized_maximum_modulus_isf
    implicit none
    type(tukey_hsd_results) :: r,s,c
    real(dp), allocatable :: y(:),means(:),vars(:)
    integer, allocatable :: groups(:),counts(:),labs(:)
    character(len=8), allocatable :: names(:)
    integer :: u,nd,nq,ncases,i,j,h,k,t,n,g,ii,jj,reject,nt,invalid
    real(dp) :: q,df,pr,sf,a,crit,got,diff,se,stat,p,lo,hi,scale,errmax,relmax,nan
    errmax=0.0_dp
    relmax=0.0_dp
    nt=0
    invalid=0
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=u,file='test/fixtures/dunnett_t3_reference.dat',status='old',action='read')
    read(u,*) nd
    do t=1,nd
        read(u,*) q,k,df,pr,sf
        call prob_check(studentized_maximum_modulus_cdf(q,k,df),pr,'SMM CDF')
        call prob_check(studentized_maximum_modulus_sf(q,k,df),sf,'SMM SF')
        call check(studentized_maximum_modulus_cdf(q,k,df)+studentized_maximum_modulus_sf(q,k,df), &
                   1.0_dp,'CDF+SF')
    end do
    read(u,*) nq
    do t=1,nq
        read(u,*) a,k,df,crit
        got=studentized_maximum_modulus_isf(a,k,df)
        call check(got,crit,'SMM ISF')
        call prob_check(studentized_maximum_modulus_sf(got,k,df),a,'ISF inversion')
        if (a>1.0e-6_dp .and. a<1.0_dp-1.0e-6_dp) then
            call check(studentized_maximum_modulus_ppf(1.0_dp-a,k,df),crit,'SMM PPF')
        end if
    end do
    read(u,*) ncases
    do t=1,ncases
        read(u,*) n,g,a
        allocate(y(n),groups(n),counts(g),labs(g),means(g),vars(g),names(n))
        do i=1,n
            read(u,*) groups(i),y(i)
            write(names(i),'(i8.8)') groups(i)+1000
        end do
        scale=maxval(abs(y))
        if (scale==0.0_dp) scale=1.0_dp
        do i=1,g
            read(u,*) labs(i),counts(i),means(i),vars(i)
        end do
        r=pairwise_dunnett_t3(y,groups,alpha=a)
        s=dunnett_t3(means,counts,vars,alpha=a)
        c=dunnett_t3(y,names,alpha=a)
        if (r%status/=0 .or. s%status/=0 .or. c%status/=0) error stop 'T3 fit failed'
        if (r%method/='dunnett-t3' .or. any(r%group_counts/=counts) .or. &
            any(r%group_labels/=labs) .or. r%ngroups/=g .or. r%nobs/=n) error stop 'T3 group metadata'
        do i=1,g
            call check(r%group_means(i)/scale,means(i)/scale,'group means')
            if (ieee_is_nan(vars(i))) then
                if (.not. ieee_is_nan(r%group_variances(i))) error stop 'singleton variance'
                nt=nt+1
            else
                call check((r%group_variances(i)/scale)/scale,(vars(i)/scale)/scale,'group variances')
            end if
        end do
        h=0
        do i=1,g-1
            do j=i+1,g
                h=h+1
                read(u,*) ii,jj,diff,se,df,stat,crit,p,lo,hi,reject
                if (r%group1(h)/=ii .or. r%group2(h)/=jj) error stop 'T3 pair indices'
                call check(r%meandiffs(h)/scale,diff/scale,'mean diff')
                if (r%reject(h) .neqv. (reject==1)) error stop 'T3 reject decision'
                if (ieee_is_nan(p)) then
                    if (.not. all(ieee_is_nan([r%std_pairs(h),r%df_pairs(h),r%q_statistics(h), &
                        r%q_critical(h),r%pvalues(h),r%conf_low(h),r%conf_high(h), &
                        s%pvalues(h),c%pvalues(h)]))) error stop 'Undefined pair did not stay undefined'
                    nt=nt+9
                    invalid=invalid+1
                    cycle
                end if
                call check(r%std_pairs(h)/scale,se/scale,'Welch SE')
                call check(r%df_pairs(h),df,'Welch df')
                call check(r%q_statistics(h),stat,'Welch statistic')
                call check(r%q_critical(h),crit,'T3 critical')
                call prob_check(r%pvalues(h),p,'T3 adjusted p')
                call check(r%conf_low(h)/scale,lo/scale,'CI low')
                call check(r%conf_high(h)/scale,hi/scale,'CI high')
                call prob_check(s%pvalues(h),p,'summary p')
                call prob_check(c%pvalues(h),p,'character p')
                call check(s%q_critical(h),crit,'summary critical')
                call check(c%q_critical(h),crit,'character critical')
            end do
        end do
        deallocate(y,groups,counts,labs,means,vars,names)
    end do
    close(u)
    r=dunnett_t3([0.0_dp,1.0_dp],[1,2])
    if (r%status/=0 .or. .not. ieee_is_nan(r%pvalues(1))) error stop 'all singleton case'
    r=dunnett_t3([0.0_dp,1.0_dp],[2,2],[-1.0_dp,1.0_dp])
    if (r%status==0) error stop 'negative variance'
    r=dunnett_t3([0.0_dp,1.0_dp],[2,2],[1.0_dp,1.0_dp],alpha=0.0_dp)
    if (r%status==0) error stop 'invalid alpha'
    r=dunnett_t3([0.0_dp,nan],[1,2])
    if (r%status==0) error stop 'invalid observation'
    if (studentized_maximum_modulus_sf(-1.0_dp,1,1.0_dp)>=0.0_dp) error stop 'negative SMM argument'
    if (studentized_maximum_modulus_cdf(1.0_dp,0,1.0_dp)>=0.0_dp) error stop 'zero comparisons'
    if (studentized_maximum_modulus_isf(0.0_dp,1,1.0_dp)>=0.0_dp) error stop 'invalid probability'
    if (studentized_maximum_modulus_cdf(1.0_dp,1,0.5_dp)>=0.0_dp) error stop 'df below supported range'
    call check(studentized_maximum_modulus_sf(0.0_dp,2,1.0_dp),1.0_dp,'zero SMM survival')
    call check(studentized_maximum_modulus_cdf(0.0_dp,2,1.0_dp),0.0_dp,'zero SMM CDF')
    r=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp,8.0_dp],['a','a','b','b'],use_var='unequal')
    s=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp,8.0_dp],[1,1,2,2],use_var='unequal')
    if (r%method/='games-howell') error stop 'character Games-Howell dispatch'
    call check(r%pvalues(1),s%pvalues(1),'character Games-Howell')
    nt=nt+9
    print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'Dunnett T3: ',nd,' distribution cases, ',nq, &
        ' quantiles, ',ncases,' datasets, ',invalid,' undefined pairs, ',nt,' checks'
    print '(a,es13.5,a,es13.5)', 'Maximum scaled error: ',errmax,', probability relative error: ',relmax
contains
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        character(len=*), intent(in) :: what
        real(dp) :: e
        e=abs(actual-expected)/(1.0_dp+abs(expected))
        if (.not. ieee_is_finite(e) .or. e>2.0e-8_dp) then
            print *, 'Mismatch ',what, ' case ',t,actual,expected,e
            error stop 'T3 mismatch'
        end if
        errmax=max(errmax,e)
        nt=nt+1
    end subroutine
    subroutine prob_check(actual,expected,what)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        character(len=*), intent(in) :: what
        real(dp) :: e
        call check(actual,expected,what)
        if (expected>1.0e-280_dp .and. expected<0.999_dp) then
            e=abs(actual-expected)/expected
            if (.not. ieee_is_finite(e) .or. e>2.0e-7_dp) then
                print *, 'Tail mismatch ',what,' case ',t,actual,expected,e
                error stop 'T3 probability mismatch'
            end if
            relmax=max(relmax,e)
        end if
    end subroutine
end program
