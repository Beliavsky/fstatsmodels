! SPDX-License-Identifier: MIT
! Check Hotelling T2 and confidence intervals against statsmodels 0.14.6.
program test_multivariate_mean
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_multivariate_mean, only : hotelling_t2_results, mvmean_confint_results, &
        test_mvmean, test_mvmean_2indep, test_mvmean_fromstats, &
        test_mvmean_2indep_fromstats, confint_mvmean, &
        confint_mvmean_fromstats, hotelling_region_contains
    implicit none
    integer, parameter :: dp=real64
    integer :: u,k,ncase,kind,n1,n2,p,m,j,checks
    real(dp) :: alpha,max_error
    real(dp) :: expected(6)
    real(dp), allocatable :: x(:,:),y(:,:),h0(:),c(:,:),lp(:),up(:),vp(:),ls(:),us(:),vs(:)
    real(dp), allocatable :: mean1(:),mean2(:),cov1(:,:),cov2(:,:)
    type(hotelling_t2_results) :: fit,summary,invalid
    type(mvmean_confint_results) :: pointwise,simult,fromstats
    character(len=1024) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) &
        filename='test/fixtures/multivariate_mean_statsmodels_reference.dat'
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncase
    checks=0
    max_error=0.0_dp
    do k=1,ncase
        read(u,*) kind,n1,n2,p,m,alpha
        if (allocated(x)) deallocate(x,y,h0,c,lp,up,vp,ls,us,vs)
        allocate(x(n1,p),y(n2,p),h0(p),c(m,p),lp(m),up(m),vp(m),ls(m),us(m),vs(m))
        do j=1,n1
            read(u,*) x(j,:)
        end do
        do j=1,n2
            read(u,*) y(j,:)
        end do
        read(u,*) h0
        do j=1,m
            read(u,*) c(j,:)
        end do
        read(u,*) expected
        read(u,*) lp
        read(u,*) up
        read(u,*) vp
        read(u,*) ls
        read(u,*) us
        read(u,*) vs
        if (kind==1) then
            fit=test_mvmean(x,h0,alpha)
            call sample_statistics(x,mean1,cov1,.true.)
            summary=test_mvmean_fromstats(mean1,cov1,n1,h0,alpha)
        else
            fit=test_mvmean_2indep(x,y,alpha)
            call sample_statistics(x,mean1,cov1,.true.)
            call sample_statistics(y,mean2,cov2,.true.)
            summary=test_mvmean_2indep_fromstats(mean1,cov1,n1,mean2,cov2,n2,alpha)
        end if
        if (fit%status/=0 .or. summary%status/=0) then
            print *, 'Hotelling status',k,trim(fit%message),trim(summary%message)
            error stop 1
        end if
        call assert_close(fit%statistic,expected(1),'F',k,max_error,checks)
        call assert_close(fit%pvalue,expected(2),'pvalue',k,max_error,checks)
        call assert_close(fit%t2,expected(3),'T2',k,max_error,checks)
        call assert_close(fit%df(1),expected(4),'df1',k,max_error,checks)
        call assert_close(fit%df(2),expected(5),'df2',k,max_error,checks)
        call assert_close(fit%critical_t2,expected(6),'critical',k,max_error,checks)
        call assert_close(summary%statistic,expected(1),'summary-F',k,max_error,checks)
        call assert_close(summary%pvalue,expected(2),'summary-p',k,max_error,checks)
        call assert_close(summary%critical_t2,expected(6),'summary-critical',k,max_error,checks)
        if (.not. hotelling_region_contains(fit,fit%mean)) error stop 'Center outside confidence region'
        if (hotelling_region_contains(fit,fit%mean+1.0e6_dp)) error stop 'Far candidate inside confidence region'
        if (kind==1) then
            if (hotelling_region_contains(fit,h0) .eqv. (fit%pvalue<alpha)) &
                error stop 'Ellipsoid/one-sample test inconsistency'
        else
            if (hotelling_region_contains(fit,0.0_dp*fit%mean) .eqv. (fit%pvalue<alpha)) &
                error stop 'Ellipsoid/two-sample test inconsistency'
        end if
        checks=checks+3
        pointwise=confint_mvmean(x,c,alpha,.false.)
        simult=confint_mvmean(x,c,alpha,.true.)
        call sample_statistics(x,mean1,cov1,.false.)
        fromstats=confint_mvmean_fromstats(mean1,cov1,n1,c,alpha,.true.)
        if (pointwise%status/=0 .or. simult%status/=0 .or. fromstats%status/=0) then
            print *, 'Confidence interval status',k,pointwise%status,simult%status,fromstats%status
            error stop 1
        end if
        do j=1,m
            call assert_close(pointwise%lower(j),lp(j),'point-low',k,max_error,checks)
            call assert_close(pointwise%upper(j),up(j),'point-high',k,max_error,checks)
            call assert_close(pointwise%values(j),vp(j),'point-center',k,max_error,checks)
            call assert_close(simult%lower(j),ls(j),'simult-low',k,max_error,checks)
            call assert_close(simult%upper(j),us(j),'simult-high',k,max_error,checks)
            call assert_close(simult%values(j),vs(j),'simult-center',k,max_error,checks)
            call assert_close(fromstats%lower(j),ls(j),'summCI-low',k,max_error,checks)
            call assert_close(fromstats%upper(j),us(j),'summCI-high',k,max_error,checks)
        end do
    end do
    close(u)
    ! Special cases: univariate, null=zero, zero-width contrast, invalid shapes and singular data.
    block
        real(dp) :: x1(5,1),x2(6,1),a(6,2),nanvar(5,2)
        x1(:,1)=[1.0_dp,3.0_dp,-2.0_dp,4.0_dp,0.0_dp]
        x2(:,1)=[2.0_dp,-1.0_dp,3.0_dp,4.0_dp,0.0_dp,5.0_dp]
        fit=test_mvmean(x1)
        if (fit%status/=0) error stop 'Univariate one-sample failed'
        fit=test_mvmean_2indep(x1,x2)
        if (fit%status/=0) error stop 'Univariate two-sample failed'
        a(:,1)=[1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp]
        a(:,2)=2.0_dp*a(:,1)
        fit=test_mvmean(a)
        if (fit%status==0) error stop 'Perfect-collinear covariance accepted'
        fit=test_mvmean_fromstats([1.0_dp,2.0_dp],reshape([1.0_dp,0.0_dp,0.0_dp,-1.0_dp],[2,2]),10)
        if (fit%status==0) error stop 'Non-SPD covariance accepted'
        fit=test_mvmean(x1,alpha=1.5_dp)
        if (fit%status==0) error stop 'Invalid alpha accepted'
        fit=test_mvmean(x1,mean_null=[1.0_dp,2.0_dp])
        if (fit%status==0) error stop 'Mismatched null mean accepted'
        fit=test_mvmean_2indep(x1,reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[2,2]))
        if (fit%status==0) error stop 'Mismatched number of columns accepted'
        fit=test_mvmean_2indep(a,a)
        if (fit%status==0) error stop 'Singular pooled covariance accepted'
        pointwise=confint_mvmean(x1,alpha=0.05_dp,simult=.true.)
        if (pointwise%status/=0) error stop 'Univariate simultaneous confidence interval failed'
        pointwise=confint_mvmean(a,lin_transf=reshape([1.0_dp,2.0_dp,3.0_dp],[1,3]))
        if (pointwise%status==0) error stop 'Wrong-sized contrasts accepted'
        pointwise=confint_mvmean_fromstats([0.0_dp,0.0_dp],reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),2, &
            alpha=0.05_dp,simult=.true.)
        if (pointwise%status==0) error stop 'Insufficient df for simultaneous confidence intervals accepted'
        nanvar=a(1:5,:)
        nanvar(1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
        fit=test_mvmean(nanvar)
        if (fit%status==0) error stop 'NaN input accepted'
    end block
    print *, 'Passed',ncase,'Python statsmodels cases and',checks, &
        'numeric and invariance checks; maximum scaled error =',max_error
contains
    subroutine assert_close(actual,target,name,index,worst,nchecked)
        real(dp), intent(in) :: actual,target
        character(len=*), intent(in) :: name
        integer, intent(in) :: index
        real(dp), intent(inout) :: worst
        integer, intent(inout) :: nchecked
        real(dp) :: err
        err=abs(actual-target)/max(1.0_dp,abs(target))
        if (.not.(err<=4.0e-9_dp)) then
            print *, 'Difference:',trim(name),index,actual,target,err
            error stop 1
        end if
        worst=max(worst,err)
        nchecked=nchecked+1
    end subroutine assert_close
    subroutine sample_statistics(a,mu,s,unbiased)
        real(dp), intent(in) :: a(:,:)
        real(dp), allocatable, intent(out) :: mu(:),s(:,:)
        logical, intent(in) :: unbiased
        real(dp), allocatable :: centered(:,:)
        mu=sum(a,dim=1)/real(size(a,1),dp)
        centered=a-spread(mu,1,size(a,1))
        if (unbiased) then
            s=matmul(transpose(centered),centered)/real(size(a,1)-1,dp)
        else
            s=matmul(transpose(centered),centered)/real(size(a,1),dp)
        end if
    end subroutine sample_statistics
end program test_multivariate_mean
