! SPDX-License-Identifier: MIT
program test_gp_exact
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_gp_exact, only: gp_exact_fit,gp_exact_results,gp_rbf_covariance
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ncase,icase,ndim,n,nq,i,j,info,checks,failures
    real(dp) :: amplitude,ref_ll,max_err
    real(dp), allocatable :: length(:),x(:,:),z(:,:),y(:),noise(:,:),newnoise(:,:), &
        ref_mean(:),ref_latent(:,:),ref_observation(:,:),mean(:),latent(:,:),observation(:,:), &
        k(:,:)
    integer, allocatable :: tx(:),tz(:)
    type(gp_exact_results) :: fit
    character(len=512) :: file
    checks=0;failures=0;max_err=0.0_dp
    file='test/fixtures/gp_exact_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,file)
    open(newunit=unit,file=trim(file),status='old',action='read')
    read(unit,*) ncase
    do icase=1,ncase
        read(unit,*) ndim,n,nq
        allocate(length(ndim),x(ndim,n),z(ndim,nq),y(n),tx(n),tz(nq),noise(n,n), &
            newnoise(nq,nq),ref_mean(nq),ref_latent(nq,nq),ref_observation(nq,nq))
        read(unit,*) amplitude
        read(unit,*) length
        do i=1,n
            read(unit,*) y(i),tx(i),x(:,i)
        end do
        do i=1,nq
            read(unit,*) tz(i),z(:,i)
        end do
        do i=1,n
            read(unit,*) noise(i,:)
        end do
        do i=1,nq
            read(unit,*) newnoise(i,:)
        end do
        read(unit,*) ref_ll
        read(unit,*) ref_mean
        do i=1,nq
            read(unit,*) ref_latent(i,:)
        end do
        do i=1,nq
            read(unit,*) ref_observation(i,:)
        end do
        fit=gp_exact_fit(x,y,noise,amplitude,length,tx)
        if (fit%status/=0) then
            print *, 'Fit failure on case=',icase,trim(fit%message)
            error stop 1
        end if
        call check('log marginal likelihood',fit%llf,ref_ll,1.0e-10_dp)
        call fit%predict(z,mean,latent,info,query_obs_type=tz, &
            future_noise_cov=newnoise,observation_cov=observation)
        if (info/=0) then
            print *, 'Prediction failure on case=',icase
            error stop 1
        end if
        do i=1,nq
            call check('posterior mean',mean(i),ref_mean(i),1.0e-10_dp)
            do j=1,nq
                call check('latent posterior covariance',latent(i,j),ref_latent(i,j),1.0e-10_dp)
                call check('observation posterior covariance',observation(i,j), &
                    ref_observation(i,j),1.0e-10_dp)
            end do
        end do
        k=gp_rbf_covariance(x,z,amplitude,length,info,tx,tz)
        if (info/=0) error stop 'Unexpected kernel error'
        deallocate(length,x,z,y,tx,tz,noise,newnoise,ref_mean,ref_latent,ref_observation,mean,latent,observation,k)
    end do
    close(unit)
    if (failures/=0) error stop 'Gaussian-process numerical mismatches'
    block
        real(dp) :: x(1,1),y(1),noise(1,1),bad(1),z(1,1)
        x=0.0_dp;y=3.0_dp;noise=1.0_dp;bad=[-1.0_dp]
        fit=gp_exact_fit(x,y,noise,2.0_dp,bad)
        if (fit%status==0) error stop 'Negative length accepted'
        noise=-0.01_dp
        fit=gp_exact_fit(x,y,noise,2.0_dp,[0.7_dp])
        if (fit%status==0) error stop 'Indefinite observation-noise covariance accepted'
        noise=1.0_dp
        fit=gp_exact_fit(x,y,noise,2.0_dp,[0.7_dp])
        if (fit%status/=0) error stop 'Known-answer refit failed'
        call fit%predict(x,mean,latent,info)
        if (info/=0) error stop 'Known-answer prediction failed'
        call check('scalar posterior',mean(1),2.4_dp,1.0e-13_dp)
        call check('scalar variance',latent(1,1),0.8_dp,1.0e-13_dp)
        z=0.0_dp
        k=gp_rbf_covariance(x,z,2.0_dp,[0.7_dp],info,[1],[0])
        if (info/=0) error stop 'Derivative covariance invalid'
        call check('zero derivative at coincident points',k(1,1),0.0_dp,1.0e-13_dp)
        k=gp_rbf_covariance(x,z,2.0_dp,[0.7_dp],info,[1],[1])
        call check('mixed derivative at coincident points',k(1,1),4.0_dp/0.7_dp**2,1.0e-13_dp)
    end block
    if (failures/=0) error stop 'Gaussian-process known-answer failures'
    write(*,'(a,i0,a,es12.4)') 'PASS GP cases=',ncase, &
        ', maximum scaled discrepancy=',max_err
    write(*,'(a,i0)') 'PASS GP numerical comparisons=',checks
contains
    subroutine check(label,actual,expected,tol)
        character(len=*),intent(in) :: label !! feature
        real(dp),intent(in) :: actual !! Fortran value
        real(dp),intent(in) :: expected !! Python reference
        real(dp),intent(in) :: tol !! scaled tolerance
        real(dp) :: difference
        checks=checks+1
        if (.not.ieee_is_finite(actual)) then
            failures=failures+1
            print *, 'Nonfinite',label
            return
        end if
        difference=abs(actual-expected)/max(1.0_dp,abs(expected))
        max_err=max(max_err,difference)
        if (difference>tol) then
            failures=failures+1
            if (failures<10) print *, 'Mismatch',label,actual,expected,difference
        end if
    end subroutine check
end program test_gp_exact
