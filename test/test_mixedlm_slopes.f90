! SPDX-License-Identifier: MIT
program test_mixedlm_slopes
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_mixedlm, only: mixedlm_results, mixedlm_fit, mixedlm_random_slope_fit
    implicit none
    integer, parameter :: dp=real64
    type(mixedlm_results) :: fit,fit2,invalid
    integer :: n,p,q,i,k,unit,ios
    real(dp), allocatable :: y(:),x(:,:),z(:,:),beta(:,:),cov(:,:,:),scale(:),llf(:),pred(:)
    integer, allocatable :: group(:)
    open(newunit=unit,file='test/data/mixedlm_slopes_reference.dat',status='old',iostat=ios)
    if (ios/=0) error stop 'Missing random slopes reference data'
    read(unit,*) n,p,q
    allocate(y(n),x(n,p),z(n,q),group(n),beta(p,2),cov(q,q,2),scale(2),llf(2))
    do i=1,n
        read(unit,*) group(i),y(i),x(i,:),z(i,:)
    end do
    do k=1,2
        read(unit,*) beta(:,k)
        read(unit,*) cov(1,:,k),cov(2,:,k)
        read(unit,*) scale(k),llf(k)
    end do
    close(unit)
    do k=1,2
        fit=mixedlm_random_slope_fit(y,x,group,z,reml=(k==2))
        print *, 'Random-slope MixedLM, REML=',k==2,'status',fit%status,trim(fit%message)
        if (fit%status/=0) error stop 'MixedLM random-slope convergence failure'
        print *, 'fitted beta',fit%fe_params
        print *, 'Python beta',beta(:,k)
        print *, 'fitted random covariance', fit%cov_re
        print *, 'Python random covariance',cov(:,:,k)
        print *, 'residual variance / llf',fit%scale,fit%llf
        print *, 'Python residual variance / llf',scale(k),llf(k)
        if (maxval(abs(fit%fe_params-beta(:,k)))>0.003_dp) error stop 'MixedLM random-slope beta mismatch'
        if (maxval(abs(fit%cov_re-cov(:,:,k)))>0.008_dp) error stop 'MixedLM random-slope covariance mismatch'
        if (abs(fit%scale-scale(k))>0.005_dp) error stop 'MixedLM random-slope residual variance mismatch'
        if (abs(fit%llf-llf(k))>0.01_dp) error stop 'MixedLM random-slope likelihood mismatch'
        if (size(fit%random_effects_matrix,1)/=2) error stop 'Random effects matrix shape wrong'
        pred=fit%predict(x,group,conditional=.true.,new_exog_re=z)
        if (maxval(abs(pred-fit%conditional_fittedvalues))>1.0e-10_dp) &
            error stop 'Random slope conditional prediction mismatch'
        fit2=mixedlm_fit(y,x,group,reml=(k==2),exog_re=z)
        if (fit2%status/=0) error stop 'Unified MixedLM exog_re interface failed'
        if (abs(fit2%llf-fit%llf)>1.0e-9_dp) error stop 'Unified MixedLM likelihood mismatch'
    end do
    invalid=mixedlm_random_slope_fit(y,x,group,z,max_iter=1)
    if (invalid%status==0) error stop 'Nonconvergent random-slope run reported success'
    invalid=mixedlm_random_slope_fit(y,x,group,z(:,1:1))
    if (invalid%status==0) error stop 'Incorrect random slope design accepted'
    print *, 'Random-intercept/slope ML and REML reference PASSED'
end program test_mixedlm_slopes
