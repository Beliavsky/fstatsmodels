! SPDX-License-Identifier: MIT
program test_knockoff
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_knockoff, only : knockoff_equi_design, regression_fdr_fit, &
        regression_fdr_from_stats, knockoff_design_results, regression_fdr_results
    implicit none
    integer, parameter :: dp=real64
    integer :: iu,ios,nt,ic,n,p,j,k,number,well,well_cases,negative,positive
    real(dp), allocatable :: x(:,:),y(:),noise(:,:),x1(:,:),x2(:,:),w1(:),w2(:)
    real(dp), allocatable :: fdr1(:),fdrp1(:),fdr2(:),fdrp2(:),g(:,:),h(:,:),sg(:,:)
    real(dp) :: old_threshold1(4),old_threshold2(4),diff,maxdiff,levels(4)
    logical :: cor_ties, ols_ties
    type(knockoff_design_results) :: design
    type(regression_fdr_results) :: cor,ols,raw,invalid
    levels=[.05_dp,.1_dp,.2_dp,.4_dp]
    maxdiff=0.0_dp
    number=0
    well_cases=0
    open(newunit=iu,file='test/fixtures/knockoff_statsmodels_reference.dat', &
         status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Knockoff statsmodels fixtures missing'
    read(iu,*) nt
    if (nt<1) error stop 'Invalid knockoff fixture count'
    do ic=1,nt
        read(iu,*) n,p,well
        well_cases=well_cases+well
        allocate(x(n,p),y(n),noise(n,p),x1(n,p),x2(n,p),w1(p),w2(p))
        allocate(fdr1(p),fdrp1(p),fdr2(p),fdrp2(p),g(p,p),h(p,p),sg(p,p))
        read(iu,*) x
        read(iu,*) y
        read(iu,*) noise
        read(iu,*) x1
        read(iu,*) x2
        read(iu,*) w1
        read(iu,*) w2
        read(iu,*) fdr1
        read(iu,*) fdrp1
        read(iu,*) fdr2
        read(iu,*) fdrp2
        read(iu,*) old_threshold1
        read(iu,*) old_threshold2
        design=knockoff_equi_design(x,noise=noise)
        if (design%status/=0) then
            print *, 'Design error',ic,trim(design%message)
            error stop 'Knockoff construction failed'
        end if
        diff=maxval(abs(design%exog1-x1))
        diff=max(diff,maxval(abs(design%exog2-x2)))
        maxdiff=max(maxdiff,diff)
        if (diff>2.0e-8_dp) then
            print *, 'Knockoff design mismatch',ic,diff
            error stop 'Knockoff matrices differ from reference'
        end if
        g=matmul(transpose(design%exog1),design%exog1)
        h=matmul(transpose(design%exog2),design%exog2)
        sg=matmul(transpose(design%exog1),design%exog2)
        diff=maxval(abs(g-h))
        do j=1,p
            sg(j,j)=sg(j,j)+design%s(j)
        end do
        diff=max(diff,maxval(abs(sg-g)))
        if (diff>5.0e-9_dp) then
            print *, 'Gram invariants violated',ic,diff
            error stop 'Knockoff moment constraint failed'
        end if
        cor=regression_fdr_fit(y,x,effect='correlation',noise=noise)
        ols=regression_fdr_fit(y,x,effect='ols',noise=noise)
        if (cor%status/=0 .or. ols%status/=0) then
            print *, 'Effects failed',ic,cor%status,ols%status
            print *, trim(cor%message),trim(ols%message)
            error stop 'Knockoff regression effects failed'
        end if
        diff=maxval(abs(cor%stats-w1)/(1.0_dp+abs(w1)))
        diff=max(diff,maxval(abs(ols%stats-w2)/(1.0_dp+abs(w2))))
        call check_fdr(cor,w1,fdr1,fdrp1,cor_ties)
        call check_fdr(ols,w2,fdr2,fdrp2,ols_ties)
        maxdiff=max(maxdiff,diff)
        if (diff>3.0e-7_dp) then
            print *, 'Knockoff effects mismatch',ic,diff
            print *, 'OLS',ols%stats,w2
            error stop 'Knockoff effects/FDR differ from statsmodels'
        end if
        ! Independent FDR count check for the OLS scores, including cases
        ! where near-opposite signed values make Python FDR tie-sensitive.
        do j=1,p
            negative=count(ols%stats<=-ols%stats(j))
            positive=count(ols%stats>=ols%stats(j))
            if (abs(ols%fdr(j)-real(negative,dp)/real(positive,dp))>1.0e-14_dp) &
                error stop 'OLS FDR count identity violated'
            if (abs(ols%fdr_plus(j)-real(negative+1,dp)/real(positive,dp))>1.0e-14_dp) &
                error stop 'OLS knockoff+ FDR count identity violated'
        end do
        do k=1,4
            if (.not.cor_ties) then
            if (old_threshold1(k)<1.0e90_dp) then
                if (abs(cor%statsmodels_threshold(levels(k))-old_threshold1(k))>3.0e-7_dp) then
                    print *, 'Legacy corr threshold mismatch case',ic,'k',k
                    print *, 'stats',cor%stats,'FDR',cor%fdr
                    print *, 'reference',old_threshold1(k),'got',cor%statsmodels_threshold(levels(k))
                    error stop 'Correlation legacy threshold mismatch'
                end if
            else
                if (ieee_is_finite(cor%statsmodels_threshold(levels(k)))) &
                    error stop 'Correlation legacy threshold should be infinity'
            end if
            end if
            if (.not.ols_ties) then
            if (old_threshold2(k)<1.0e90_dp) then
                if (abs(ols%statsmodels_threshold(levels(k))-old_threshold2(k))>3.0e-7_dp) &
                    error stop 'OLS legacy threshold mismatch'
            else
                if (ieee_is_finite(ols%statsmodels_threshold(levels(k)))) &
                    error stop 'OLS legacy threshold should be infinity'
            end if
            end if
            if (any(ols%selected(levels(k)))) then
                if (ols%threshold(levels(k))<=0.0_dp) &
                    error stop 'OLS knockoff+ threshold must be positive'
                if (count(ols%stats<=-ols%threshold(levels(k)))+1 > &
                    levels(k)*count(ols%selected(levels(k)))+1.0e-10_dp) &
                    error stop 'OLS knockoff+ target is violated'
            end if
            if (any(cor%selected(levels(k)))) then
                if (cor%threshold(levels(k))<=0.0_dp) &
                    error stop 'Knockoff+ threshold must be positive'
                if (count(cor%stats<=-cor%threshold(levels(k)))+1 > &
                    levels(k)*count(cor%selected(levels(k)))+1.0e-10_dp) &
                    error stop 'Knockoff+ FDR target is violated'
            end if
        end do
        raw=regression_fdr_from_stats(w1)
        if (raw%status/=0) error stop 'Precomputed knockoff stats failed'
        if (maxval(abs(raw%fdr-fdr1))>1.0e-14_dp) error stop 'Precomputed FDR differs'
        if (maxval(abs(raw%fdr_plus-fdrp1))>1.0e-14_dp) error stop 'Precomputed FDR+ differs'
        number=number+p
        deallocate(x,y,noise,x1,x2,w1,w2,fdr1,fdrp1,fdr2,fdrp2,g,h,sg)
    end do
    close(iu)
    print *, 'Knockoff statsmodels correlation cases',nt,'OLS stable cases',nt
    print *, 'Well-conditioned direct statsmodels OLS comparisons',well_cases
    print *, 'Effect dimensions',number
    print *, 'Max absolute/scaled comparison error',maxdiff
    if (maxdiff>3.0e-7_dp) error stop 'Incorrect knockoff numerical results'
    block
        real(dp) :: data(8,3),response(8),bad(8,2),noise(8,3)
        real(dp) :: badnan
        integer :: i
        data=0.0_dp
        do i=1,8
            data(i,1)=sin(real(i,dp))
            data(i,2)=cos(real(i,dp))
            data(i,3)=real(i,dp)
        end do
        response=[(real(i,dp),i=1,8)]
        design=knockoff_equi_design(data,seed=987)
        if (design%status/=0) error stop 'Seeded knockoff design failed'
        raw=regression_fdr_fit(response,data,seed=987)
        if (raw%status/=0) error stop 'Seeded regression FDR failed'
        cor=regression_fdr_fit(response,data,seed=987)
        if (maxval(abs(raw%stats-cor%stats))>1.0e-14_dp) &
            error stop 'Seeded knockoffs are not reproducible'
        invalid=regression_fdr_fit(response,data,effect='unsupported')
        if (invalid%status==0) error stop 'Unknown effects method accepted'
        bad=data(:,1:2)
        bad(:,2)=bad(:,1)
        design=knockoff_equi_design(bad)
        if (design%status==0) error stop 'Collinear inputs accepted'
        design=knockoff_equi_design(data(:,1:3),noise=noise(:,1:2))
        if (design%status==0) error stop 'Invalid noise shape accepted'
        badnan=ieee_value(0.0_dp,ieee_quiet_nan)
        data(1,1)=badnan
        design=knockoff_equi_design(data)
        if (design%status==0) error stop 'NaN design accepted'
        invalid=regression_fdr_from_stats([0.0_dp,badnan])
        if (invalid%status==0) error stop 'NaN statistics accepted'
        design=knockoff_equi_design(data(1:5,1:3))
        if (design%status==0) error stop 'n<2p accepted'
    end block
    block
        logical, allocatable :: selection(:)
        raw=regression_fdr_from_stats([5.0_dp,4.0_dp,3.0_dp,2.0_dp,-0.5_dp,0.2_dp])
        if (raw%status/=0) error stop 'Deterministic feature FDR failed'
        if (abs(raw%threshold(0.30_dp)-2.0_dp)>1.0e-14_dp) &
            error stop 'Incorrect knockoff+ example threshold'
        selection=raw%selected(0.30_dp)
        if (count(selection)/=4 .or. any(selection(5:))) &
            error stop 'Incorrect knockoff+ selected features'
        raw=regression_fdr_from_stats([2.0_dp,2.0_dp,-2.0_dp,-1.0_dp])
        if (any(abs(raw%fdr(:2)-0.5_dp)>1.0e-14_dp)) &
            error stop 'Knockoff FDR tie treatment is incorrect'
        if (any(abs(raw%fdr_plus(:2)-1.0_dp)>1.0e-14_dp)) &
            error stop 'Knockoff+ FDR tie treatment is incorrect'
        if (any(raw%selected(0.1_dp))) error stop 'Incorrect selection below achievable FDR'
    end block
    print *, 'Knockoff invalid-input, seeded RNG, and FDR+ checks passed'
contains
    subroutine check_fdr(fit,reference,expected,expected_plus,ties)
        type(regression_fdr_results), intent(in) :: fit
        real(dp), intent(in) :: reference(:),expected(:),expected_plus(:)
        logical, intent(out) :: ties
        real(dp) :: uncertainty,lower,upper,threshold
        integer :: j,nn,dd,nmin,nmax,dmin,dmax
        ! FDR counts are discontinuous at equal/opposite scores. Bound the
        ! Python counts using the measured score error, and check the Fortran
        ! counts exactly. This retains coverage for rank-deficient designs.
        uncertainty=2.0_dp*maxval(abs(fit%stats-reference)) &
            +64.0_dp*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(reference)))
        ties=.false.
        do j=1,size(reference)
            nn=count(fit%stats<=-fit%stats(j))
            dd=count(fit%stats>=fit%stats(j))
            if (abs(fit%fdr(j)-real(nn,dp)/real(dd,dp))>1.0e-14_dp) &
                error stop 'FDR count identity violated'
            if (abs(fit%fdr_plus(j)-real(nn+1,dp)/real(dd,dp))>1.0e-14_dp) &
                error stop 'FDR+ count identity violated'
            nmin=count(reference < -reference(j)-uncertainty)
            nmax=count(reference <= -reference(j)+uncertainty)
            dmin=count(reference > reference(j)+uncertainty)+1
            dmax=count(reference >= reference(j)-uncertainty)
            ! Self comparison always contributes one to the denominator.
            if (nmin/=nmax .or. dmin/=dmax) ties=.true.
            lower=real(nmin,dp)/real(dmax,dp)
            upper=real(nmax,dp)/real(dmin,dp)
            if (fit%fdr(j)<lower-1.0e-14_dp .or. fit%fdr(j)>upper+1.0e-14_dp) &
                error stop 'FDR outside reference rounding bounds'
            lower=real(nmin+1,dp)/real(dmax,dp)
            upper=real(nmax+1,dp)/real(dmin,dp)
            if (fit%fdr_plus(j)<lower-1.0e-14_dp .or. fit%fdr_plus(j)>upper+1.0e-14_dp) &
                error stop 'FDR+ outside reference rounding bounds'
            if (nmin==nmax .and. dmin==dmax) then
                if (abs(fit%fdr(j)-expected(j))>1.0e-14_dp .or. &
                    abs(fit%fdr_plus(j)-expected_plus(j))>1.0e-14_dp) &
                    error stop 'Stable FDR differs from statsmodels'
            end if
        end do
        do j=1,size(levels)
            threshold=huge(1.0_dp)
            do dd=1,size(reference)
                if (fit%fdr(dd)<=levels(j)) threshold=min(threshold,fit%stats(dd))
            end do
            if (threshold==huge(1.0_dp)) then
                if (ieee_is_finite(fit%statsmodels_threshold(levels(j)))) &
                    error stop 'Legacy threshold should be infinite'
            else
                if (fit%statsmodels_threshold(levels(j))/=threshold) &
                    error stop 'Legacy threshold count identity violated'
            end if
        end do
    end subroutine check_fdr
end program test_knockoff
