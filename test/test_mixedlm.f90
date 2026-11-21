! SPDX-License-Identifier: MIT
! Frozen Python statsmodels 0.14.6 random-intercept MixedLM reference.
program test_mixedlm
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_mixedlm, only : mixedlm_fit, mixedlm_results
    implicit none
    integer, parameter :: dp=real64
    integer :: n,u,ios,i,g
    integer, allocatable :: groups(:)
    real(dp), allocatable :: y(:),x(:,:),mu(:)
    type(mixedlm_results) :: ml,reml,bad
    open(newunit=u,file='test/data/mixedlm_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing MixedLM frozen reference data'
    read(u,*) n
    allocate(y(n),x(n,3),groups(n))
    do i=1,n
        read(u,*) y(i),x(i,1),x(i,2),x(i,3),groups(i)
    end do
    close(u)
    ml=mixedlm_fit(y,x,groups,reml=.false.)
    reml=mixedlm_fit(y,x,groups)
    if (ml%status/=0) then
        print *,trim(ml%message),ml%iterations
        error stop 'MixedLM ML failed'
    end if
    if (reml%status/=0) then
        print *,trim(reml%message),reml%iterations
        error stop 'MixedLM REML failed'
    end if
    call eqvec('ML fixed effects',ml%fe_params,[1.18350956_dp,0.63163186_dp,-0.36712903_dp],1e-4_dp)
    call eqvec('REML fixed effects',reml%fe_params,[1.18351963_dp,0.63160719_dp,-0.36717031_dp],1e-4_dp)
    call eqvec('ML bse',ml%bse_fe,[0.13604863_dp,0.03016270_dp,0.02933153_dp],1e-3_dp)
    call eqvec('REML bse',reml%bse_fe,[0.13767465_dp,0.03030269_dp,0.02946726_dp],1e-3_dp)
    call eqscalar('ML log likelihood',ml%llf,-229.7076405729572_dp,2e-4_dp)
    call eqscalar('REML log likelihood',reml%llf,-235.96612801634228_dp,2e-4_dp)
    call eqscalar('ML residual variance',ml%scale,0.2030450654210888_dp,2e-4_dp)
    call eqscalar('REML residual variance',reml%scale,0.20491560133160958_dp,2e-4_dp)
    call eqscalar('ML random intercept variance',ml%random_var,0.7597233310901421_dp,5e-4_dp)
    call eqscalar('REML random intercept variance',reml%random_var,0.7785269411125812_dp,5e-4_dp)
    if (ml%n_groups/=43 .or. reml%n_groups/=43) error stop 'Unexpected group count'
    if (any(ml%pvalues_fe<0.0_dp) .or. any(ml%pvalues_fe>1.0_dp)) error stop 'Bad MixedLM p-values'
    if (maxval(abs(ml%pvalues_fe-erfc(abs(ml%zvalues_fe)/sqrt(2.0_dp))))>1e-12_dp) &
        error stop 'Inconsistent MixedLM Wald p-values' 
    mu=reml%predict(x,groups,conditional=.true.)
    if (maxval(abs(mu-reml%conditional_fittedvalues))>1e-10_dp) error stop 'MixedLM BLUP predictions incorrect'
    mu=reml%predict(x)
    if (maxval(abs(mu-reml%fittedvalues))>1e-10_dp) error stop 'MixedLM population predictions incorrect'
    ! Ensure nuisance group BLUP is constant within each original group.
    do i=1,n
        do g=1,n
            if (groups(i)/=groups(g)) cycle
            if (abs((reml%conditional_fittedvalues(i)-reml%fittedvalues(i))- &
                (reml%conditional_fittedvalues(g)-reml%fittedvalues(g)))>1e-10_dp) &
                error stop 'MixedLM BLUP varies within group'
        end do
    end do
    bad=mixedlm_fit(y,x(:n-1,:),groups)
    if (bad%status==0) error stop 'MixedLM invalid dimension accepted'
    bad=mixedlm_fit(y,x,groups,max_iter=0)
    if (bad%status==0) error stop 'MixedLM invalid max_iter accepted'
    print '(a,3f12.7)', 'MixedLM ML coefficients: ',ml%fe_params
    print '(a,3f12.7)', 'MixedLM REML coefficients: ',reml%fe_params
    print '(a,2f12.7)', 'MixedLM ML/REML random variance: ',ml%random_var,reml%random_var
    print *, 'MixedLM random-intercept statsmodels reference tests PASSED'
contains
    subroutine eqvec(name,actual,expected,atol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual(:),expected(:),atol
        if (size(actual)/=size(expected)) error stop 'MixedLM reference size mismatch'
        if (maxval(abs(actual-expected))>atol) then
            print *,name,actual,expected
            error stop 'MixedLM reference mismatch'
        end if
    end subroutine
    subroutine eqscalar(name,actual,expected,atol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: actual,expected,atol
        if (abs(actual-expected)>atol) then
            print *,name,actual,expected
            error stop 'MixedLM scalar reference mismatch'
        end if
    end subroutine
end program test_mixedlm
