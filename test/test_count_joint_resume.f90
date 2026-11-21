! SPDX-License-Identifier: MIT
! Cross-process restart and studentized joint bootstrap tests on frozen ZIP counts.
program test_count_joint_resume
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_joint_wild_results, &
        count_joint_region_results, count_restricted_wild_results
    implicit none
    integer, parameter :: dp=real64,nzi=240
    integer, parameter :: count_zip(nzi)=[ &
        1, 1, 3, 1, 0, 2, 0, 0, 0, 0, 4, 3, 0, 1, &
        1, 2, 0, 1, 2, 0, 2, 2, 0, 0, 3, 0, 3, 0, &
        0, 0, 1, 4, 1, 4, 5, 3, 0, 0, 0, 0, 0, 0, &
        0, 2, 0, 4, 1, 0, 0, 0, 4, 3, 5, 1, 0, 0, &
        1, 1, 0, 0, 1, 2, 0, 1, 0, 1, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 0, 2, 0, &
        0, 1, 1, 0, 1, 0, 1, 0, 2, 0, 0, 0, 0, 0, &
        0, 1, 0, 1, 0, 1, 2, 1, 1, 1, 0, 0, 0, 5, &
        4, 2, 3, 0, 2, 0, 6, 2, 0, 0, 0, 1, 5, 0, &
        4, 0, 0, 7, 0, 0, 0, 2, 3, 0, 0, 0, 0, 3, &
        0, 0, 4, 1, 2, 0, 1, 1, 0, 2, 4, 0, 0, 0, &
        0, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, &
        0, 1, 0, 1, 0, 0, 1, 2, 0, 2, 0, 1, 3, 0, &
        0, 1, 0, 0, 0, 0, 1, 2, 0, 0, 2, 0, 0, 1, &
        0, 2, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 3, &
        1, 4, 0, 4, 3, 0, 4, 0, 0, 3, 0, 0, 0, 2, &
        0, 2, 0, 2, 4, 2, 0, 0, 0, 2, 0, 0, 0, 0, &
        0, 0     ]
    real(dp) :: x(nzi,3), z(nzi,2), r(2,5),r1(1,5),target(2),grid(2,2),t
    integer :: i,grp(nzi)
    type(zero_inflated_results) :: fit
    type(count_joint_wild_results) :: test,direct,scalar_joint
    type(count_joint_region_results) :: region,reference
    type(count_restricted_wild_results) :: scalar
    character(len=40) :: phase
    phase='single'
    if (command_argument_count()>0) call get_command_argument(1,phase)
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        grp(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=grp)
    if (fit%status/=0) error stop 'ZIP model fitting failed'
    r=0.0_dp
    r(1,2)=1.0_dp
    r(1,4)=0.35_dp
    r(2,4)=1.0_dp
    target=matmul(r,fit%params)+[0.10_dp,-0.10_dp]
    select case(trim(phase))
    case('single')
        test=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
            n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
        print *, 'studentized q=2: ',test%status,test%n_success,test%n_failed,trim(test%message)
        if (test%status/=0) error stop 'Joint studentized test invalid'
        if (test%statistic/='studentized' .or. .not.all(ieee_is_finite(test%bootstrap_wald))) &
            error stop 'Studentized test lost its draws'
        ! The q=1 Wald quadratic must match the existing scalar bootstrap-t squared.
        r1=0.0_dp
        r1(1,4)=1.0_dp
        scalar_joint=fit%joint_restricted_wild_bootstrap(r1,[fit%params(4)+0.10_dp], &
            statistic='studentized',n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
        scalar=fit%restricted_wild_bootstrap(4,null_value=fit%params(4)+0.10_dp, &
            statistic='studentized',n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
        print *, 'studentized q=1: ',scalar_joint%status,scalar%status, &
            scalar_joint%n_success,scalar%n_success
        if (scalar_joint%status/=0 .or. scalar%status/=0) error stop 'Scalar bootstrap-t check failed'
        if (scalar_joint%n_success/=scalar%n_success) error stop 'q=1 studentized draws inconsistent'
        if (maxval(abs(scalar_joint%bootstrap_wald-scalar%bootstrap_t**2))>0.005_dp) &
            error stop 'Refitted covariance disagrees with scalar bootstrap-t'
        print *, 'Studentized joint and scalar covariance cross-check PASS'
    case('init')
        test=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
            n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp, &
            checkpoint_file='joint_test',checkpoint_every=10)
        if (test%status/=0 .or. .not.test%checkpoint_written) then
            print *,trim(test%message)
            error stop 'Initial studentized checkpoint failed'
        end if
        print *, 'Initial joint checkpoint: ',test%n_success
    case('resume','recover')
        test=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
            n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp, &
            checkpoint_file='joint_test',resume_checkpoint=.true.,checkpoint_every=10)
        direct=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
            n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp)
        print *, 'Joint resume: ',test%status,test%n_reused_reps,test%n_success,test%n_failed
        if (test%status/=0 .or. direct%status/=0 .or. .not.test%checkpoint_loaded) then
            print *,trim(test%message)
            error stop 'Joint checkpoint resume failed'
        end if
        if (trim(phase)=='resume' .and. test%n_reused_reps/=19) error stop 'Did not reuse 19 draws'
        if (trim(phase)=='recover' .and. test%n_reused_reps/=30) error stop 'Damage recovery did not reuse 30'
        if (test%n_success/=direct%n_success .or. test%n_failed/=direct%n_failed .or. &
            test%pvalue/=direct%pvalue) error stop 'Joint restart changed inference'
        if (any(test%bootstrap_wald/=direct%bootstrap_wald)) error stop 'Joint restart changed draws'
        test=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
            n_reps=39,seed=2474,max_iter=250,tol=1.0e-4_dp, &
            checkpoint_file='joint_test',resume_checkpoint=.true.)
        if (test%status==0) error stop 'Modified seed checkpoint was accepted'
        print *, 'Exact joint studentized restart and mismatch rejection PASS'
    case('region-init','region-resume')
        grid(:,1)=target
        grid(:,2)=target+[0.1_dp,0.1_dp]
        if (trim(phase)=='region-init') then
            region=fit%joint_wild_confidence_region(r,grid,statistic='fixed', &
                n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='joint_region',checkpoint_every=10)
            if (region%status/=0) then
                print *,trim(region%message)
                error stop 'Region checkpoint initialization failed'
            end if
        else
            region=fit%joint_wild_confidence_region(r,grid,statistic='fixed', &
                n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='joint_region',resume_checkpoint=.true.,checkpoint_every=10)
            reference=fit%joint_wild_confidence_region(r,grid,statistic='fixed', &
                n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp)
            if (region%status/=0 .or. reference%status/=0 .or. region%n_reused_total/=38) then
                print *,trim(region%message),region%n_reused_total
                error stop 'Joint confidence-region restart failed'
            end if
            if (any(region%pvalues/=reference%pvalues) .or. &
                any(region%accepted.neqv.reference%accepted)) error stop 'Region pvalues changed on restart'
            grid(1,2)=grid(1,2)+0.001_dp
            region=fit%joint_wild_confidence_region(r,grid,statistic='fixed', &
                n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='joint_region',resume_checkpoint=.true.)
            if (region%status==0) error stop 'Changed confidence-region grid was accepted'
            print *, 'Exact restarted 2D joint region and changed-grid rejection PASS'
        end if
    case default
        error stop 'Unknown test phase'
    end select
end program test_count_joint_resume
