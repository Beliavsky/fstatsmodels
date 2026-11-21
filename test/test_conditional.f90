! SPDX-License-Identifier: MIT
! Frozen Python statsmodels 0.14.6 ConditionalLogit/Poisson reference comparison.
program test_conditional
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels_conditional, only : conditional_logit_fit, conditional_poisson_fit, conditional_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,n,i,ios,g,n_used,ng
    integer, allocatable :: yl(:),yp(:),groups(:)
    real(dp), allocatable :: x(:,:),off(:),xconst(:,:)
    real(dp) :: tol
    type(conditional_results) :: fitl,fitp,bad,fitl_no_offset
    open(newunit=u,file='test/data/conditional_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing frozen conditional reference data'
    read(u,*) n
    allocate(yl(n),yp(n),groups(n),x(n,2),off(n))
    do i=1,n
        read(u,*) yl(i),yp(i),groups(i),x(i,1),x(i,2),off(i)
    end do
    close(u)
    fitl=conditional_logit_fit(yl,x,groups,offset=off)
    fitp=conditional_poisson_fit(yp,x,groups,offset=off)
    if (fitl%status/=0) then
        print *,trim(fitl%message),fitl%score_norm
        error stop 'ConditionalLogit failed'
    end if
    if (fitp%status/=0) then
        print *,trim(fitp%message),fitp%score_norm
        error stop 'ConditionalPoisson failed'
    end if
    call close_enough('logit params',fitl%params,[1.08821976_dp,-0.43942238_dp],1.5e-4_dp)
    call close_enough('logit bse',fitl%bse,[0.175717_dp,0.14197814_dp],7.0e-4_dp)
    call close_scalar('logit likelihood',fitl%llf,-105.25253893227675_dp,1.0e-5_dp)
    call close_enough('poisson params',fitp%params,[0.51794534_dp,-0.34614359_dp],1.5e-4_dp)
    call close_enough('poisson bse',fitp%bse,[0.04757694_dp,0.04521083_dp],7.0e-4_dp)
    call close_scalar('poisson likelihood',fitp%llf,-931.0554644580034_dp,1.0e-5_dp)
    if (fitl%n_groups/=70 .or. fitl%n_groups_used/=61 .or. fitl%nobs_used/=322) then
        print *, fitl%n_groups,fitl%n_groups_used,fitl%nobs_used
        error stop 'ConditionalLogit dropped groups differ from statsmodels'
    end if
    if (fitp%n_groups/=70 .or. fitp%n_groups_used/=68 .or. fitp%nobs_used/=351) then
        print *, fitp%n_groups,fitp%n_groups_used,fitp%nobs_used
        error stop 'ConditionalPoisson dropped groups differ from statsmodels'
    end if
    if (fitl%score_norm>1.0e-5_dp .or. fitp%score_norm>1.0e-5_dp) then
        error stop 'Conditional gradient did not converge'
    end if
    if (any(fitl%pvalues<0.0_dp) .or. any(fitl%pvalues>1.0_dp)) error stop 'Invalid p-value'
    if (.not. all(fitl%bse>0.0_dp) .or. .not. all(fitp%bse>0.0_dp)) error stop 'Invalid standard error'
    do g=1,70
        n_used=0
        ng=0
        do i=1,n
            if (groups(i)/=-371+7*(g-1)) cycle
            if (.not. ieee_is_nan(fitl%fittedvalues(i))) n_used=n_used+1
            if (.not. ieee_is_nan(fitp%fittedvalues(i))) ng=ng+1
        end do
        if (n_used>0) then
            tol=abs(sum(fitl%fittedvalues,mask=(groups==-371+7*(g-1)).and. &
                (.not.ieee_is_nan(fitl%fittedvalues)))-real(sum(yl,mask=groups==-371+7*(g-1)),dp))
            if (tol>1.0e-9_dp) error stop 'Conditional logit expected totals wrong'
        end if
        if (ng>0) then
            tol=abs(sum(fitp%fittedvalues,mask=(groups==-371+7*(g-1)).and. &
                (.not.ieee_is_nan(fitp%fittedvalues)))-real(sum(yp,mask=groups==-371+7*(g-1)),dp))
            if (tol>1.0e-9_dp) error stop 'Conditional Poisson expected totals wrong'
        end if
    end do
    fitl_no_offset=conditional_logit_fit(yl,x,groups)
    if (fitl_no_offset%status/=0) error stop 'No-offset logit failed'
    if (maxval(abs(fitl_no_offset%params-fitl%params))<1.0e-6_dp) error stop 'Offset ignored'
    bad=conditional_logit_fit(yl,x,groups,offset=off(:n-1))
    if (bad%status==0) error stop 'Bad offset accepted'
    allocate(xconst(n,2))
    xconst(:,1)=x(:,1)
    xconst(:,2)=1.0_dp
    bad=conditional_logit_fit(yl,xconst,groups)
    if (bad%status==0) error stop 'Unidentifiable intercept accepted'
    print '(a,2f14.8)', 'ConditionalLogit params: ',fitl%params
    print '(a,2f14.8)', 'ConditionalLogit SE: ',fitl%bse
    print '(a,2f14.8)', 'ConditionalPoisson params: ',fitp%params
    print '(a,2f14.8)', 'ConditionalPoisson SE: ',fitp%bse
    print *, 'ConditionalLogit/Poisson statsmodels reference tests PASSED'
contains
    subroutine close_enough(name,actual,expected,atol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual(:),expected(:),atol
        if (size(actual)/=size(expected)) error stop 'Reference shape mismatch'
        if (maxval(abs(actual-expected))>atol) then
            print *,name,actual,expected
            error stop 'Conditional reference mismatch'
        end if
    end subroutine
    subroutine close_scalar(name,actual,expected,atol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual,expected,atol
        if (abs(actual-expected)>atol) then
            print *,name,actual,expected
            error stop 'Conditional scalar reference mismatch'
        end if
    end subroutine
end program test_conditional
