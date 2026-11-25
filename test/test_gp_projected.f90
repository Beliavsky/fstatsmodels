! SPDX-License-Identifier: MIT
program test_gp_projected
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_gp_projected, only: gp_projected_fit, gp_projected_results
    use statsmodels_gp_exact, only: gp_exact_fit, gp_exact_results
    implicit none
    integer, parameter :: dp=real64
    integer :: file_unit,ncase,icase,ndim,n,m,nq,i,j,info,checks,failures
    real(dp) :: amplitude,ref_ll,max_err
    real(dp), allocatable :: length(:),x(:,:),z(:,:),inducing(:,:),y(:),noise(:),future(:), &
        ref_mean(:),ref_latent(:,:),ref_observation(:,:),ref_correction(:), &
        mean(:),latent(:,:),observation(:,:),full_noise(:,:)
    integer, allocatable :: tx(:),tu(:),tz(:)
    type(gp_projected_results) :: fit,fit_bad
    type(gp_exact_results) :: exact
    character(len=512) :: file
    character(len=4) :: method
    checks=0
    failures=0
    max_err=0.0_dp
    file='test/fixtures/gp_projected_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,file)
    open(newunit=file_unit,file=trim(file),status='old',action='read')
    read(file_unit,*) ncase
    do icase=1,ncase
        read(file_unit,*) ndim,n,m,nq
        read(file_unit,*) method
        allocate(length(ndim),x(ndim,n),z(ndim,nq),inducing(ndim,m),y(n),noise(n), &
            future(nq),tx(n),tu(m),tz(nq),ref_mean(nq),ref_latent(nq,nq), &
            ref_observation(nq,nq),ref_correction(n))
        read(file_unit,*) amplitude
        read(file_unit,*) length
        do i=1,n
            read(file_unit,*) y(i),noise(i),tx(i),x(:,i)
        end do
        do i=1,m
            read(file_unit,*) tu(i),inducing(:,i)
        end do
        do i=1,nq
            read(file_unit,*) tz(i),future(i),z(:,i)
        end do
        read(file_unit,*) ref_ll
        read(file_unit,*) ref_correction
        read(file_unit,*) ref_mean
        do i=1,nq
            read(file_unit,*) ref_latent(i,:)
        end do
        do i=1,nq
            read(file_unit,*) ref_observation(i,:)
        end do
        fit=gp_projected_fit(x,y,noise,inducing,amplitude,length,tx,tu,method)
        if (fit%status/=0) then
            print *, 'Fit failure: case',icase, 'method=',method, trim(fit%message)
            error stop 1
        end if
        if (fit%nobs/=n .or. fit%ninducing/=m) error stop 'Size metadata incorrect'
        if (fit%method/=method) error stop 'Method metadata incorrect'
        call check('log marginal likelihood',fit%llf,ref_ll,3.0e-9_dp)
        do i=1,n
            call check('FITC diagonal correction',fit%diagonal_correction(i),ref_correction(i),3.0e-9_dp)
        end do
        call fit%predict(z,mean,latent,info,query_obs_type=tz, &
            future_noise_var=future,observation_cov=observation)
        if (info/=0) then
            print *, 'Prediction failure: case',icase
            error stop 1
        end if
        do i=1,nq
            call check('posterior mean',mean(i),ref_mean(i),3.0e-9_dp)
            do j=1,nq
                call check('latent posterior covariance',latent(i,j),ref_latent(i,j),3.0e-9_dp)
                call check('noisy posterior covariance',observation(i,j),ref_observation(i,j),3.0e-9_dp)
            end do
        end do
        ! With all data used as inducing points and matching derivative types,
        ! both sparse methods reduce to the independently tested exact GP.
        if (m==n) then
            if (all(abs(inducing-x)<1.0e-14_dp) .and. all(tu==tx)) then
            allocate(full_noise(n,n))
            full_noise=0.0_dp
            do i=1,n
                full_noise(i,i)=noise(i)
            end do
            exact=gp_exact_fit(x,y,full_noise,amplitude,length,tx)
            if (exact%status/=0) error stop 'Exact-GP comparison fit failed'
            call check('full-inducing exact likelihood',fit%llf,exact%llf,2.0e-8_dp)
            deallocate(full_noise)
            end if
        end if
        deallocate(length,x,z,inducing,y,noise,future,tx,tu,tz,ref_mean, &
            ref_latent,ref_observation,ref_correction,mean,latent,observation)
    end do
    close(file_unit)
    if (failures/=0) error stop 'Projected GP reference comparison mismatch'
    block
        real(dp) :: x(1,2),y(2),noise(2),inducing(1,1),query(1,1),bad(1), &
            repeated(1,2)
        x(1,:)=[0.0_dp,1.0_dp]
        inducing=0.0_dp
        y=[1.0_dp,2.0_dp]
        noise=0.2_dp
        bad=[0.5_dp]
        fit=gp_projected_fit(x,y,noise,inducing,1.0_dp,bad)
        if (fit%status/=0) error stop 'Ordinary valid GP not fitted'
        fit_bad=gp_projected_fit(x,y,[-0.1_dp,0.2_dp],inducing,1.0_dp,bad)
        if (fit_bad%status==0) error stop 'Negative training noise accepted'
        fit_bad=gp_projected_fit(x,y,[0.0_dp,0.2_dp],inducing,1.0_dp,bad)
        if (fit_bad%status==0) error stop 'Zero training noise accepted'
        fit_bad=gp_projected_fit(x,y,noise,inducing,1.0_dp,[-1.0_dp])
        if (fit_bad%status==0) error stop 'Negative length accepted'
        fit_bad=gp_projected_fit(x,y,noise,inducing,1.0_dp,bad,method='bad')
        if (fit_bad%status==0) error stop 'Invalid method accepted'
        fit_bad=gp_projected_fit(x,y,noise,inducing,1.0_dp,bad,obs_type=[0,2])
        if (fit_bad%status==0) error stop 'Invalid derivative type accepted'
        fit_bad=gp_projected_fit(x,y,noise,inducing,1.0_dp,bad,inducing_obs_type=[1,0])
        if (fit_bad%status==0) error stop 'Incorrect inducing derivative shape accepted'
        repeated=0.0_dp
        fit_bad=gp_projected_fit(x,y,noise,repeated,1.0_dp,bad)
        if (fit_bad%status/=2) error stop 'Singular inducing set accepted'
        query=0.0_dp
        call fit%predict(query,mean,latent,info,future_noise_var=[-0.01_dp])
        if (info==0) error stop 'Negative future noise accepted'
        call fit%predict(query,mean,latent,info,query_obs_type=[2])
        if (info==0) error stop 'Invalid prediction derivative accepted'
        call fit%predict(query,mean,latent,info)
        if (info/=0 .or. .not.ieee_is_finite(mean(1))) error stop 'Valid prediction failed'
        ! Default mode and explicit uppercase mode must be equivalent.
        fit_bad=gp_projected_fit(x,y,noise,inducing,1.0_dp,bad,method='DTC')
        call check('uppercase mode',fit%llf,fit_bad%llf,1.0e-14_dp)
    end block
    block
        ! Test a substantially larger training set without forming the
        ! full n x n covariance. Both approximations must remain finite.
        integer, parameter :: nlarge=1200, mlarge=12
        real(dp) :: large_x(2,nlarge),large_y(nlarge),large_noise(nlarge), &
            large_inducing(2,mlarge),large_query(2,3)
        integer :: k
        do k=1,nlarge
            large_x(1,k)=-3.0_dp+6.0_dp*real(k-1,dp)/real(nlarge-1,dp)
            large_x(2,k)=sin(2.3_dp*large_x(1,k))
            large_y(k)=sin(large_x(1,k))+0.2_dp*cos(large_x(2,k))
            large_noise(k)=0.05_dp+0.01_dp*real(mod(k,4),dp)
        end do
        do k=1,mlarge
            large_inducing(:,k)=large_x(:,1+(k-1)*(nlarge-1)/(mlarge-1))
        end do
        large_query(:,1)=[-1.2_dp,0.3_dp]
        large_query(:,2)=[0.0_dp,-0.2_dp]
        large_query(:,3)=[1.4_dp,0.8_dp]
        do k=1,2
            if (k==1) then
                fit=gp_projected_fit(large_x,large_y,large_noise,large_inducing, &
                    1.0_dp,[0.8_dp,0.7_dp],method='dtc')
            else
                fit=gp_projected_fit(large_x,large_y,large_noise,large_inducing, &
                    1.0_dp,[0.8_dp,0.7_dp],method='fitc')
            end if
            if (fit%status/=0) error stop 'Large sparse-GP fit failed'
            if (.not.ieee_is_finite(fit%llf)) error stop 'Large sparse-GP likelihood not finite'
            call fit%predict(large_query,mean,latent,info)
            if (info/=0) error stop 'Large sparse-GP prediction failed'
            if (.not.all(ieee_is_finite(mean))) error stop 'Large sparse-GP mean not finite'
            if (.not.all(ieee_is_finite(latent))) error stop 'Large sparse-GP variance not finite'
        end do
    end block
    if (failures/=0) error stop 'Projected GP known-answer failures'
    write(*,'(a,i0,a,es12.4)') 'PASS projected GP cases=',ncase, &
        ', maximum scaled discrepancy=',max_err
    write(*,'(a,i0)') 'PASS projected GP numerical comparisons=',checks
contains
    subroutine check(label,actual,expected,tol)
        character(len=*), intent(in) :: label !! quantity tested
        real(dp), intent(in) :: actual !! Fortran result
        real(dp), intent(in) :: expected !! independent NumPy result
        real(dp), intent(in) :: tol !! scaled tolerance
        real(dp) :: err
        checks=checks+1
        if (.not.ieee_is_finite(actual)) then
            failures=failures+1
            if (failures<10) print *, 'Nonfinite: ',label
            return
        end if
        err=abs(actual-expected)/max(1.0_dp,abs(expected))
        max_err=max(max_err,err)
        if (err>tol) then
            failures=failures+1
            if (failures<10) print *, 'Mismatch: ',label,actual,expected,err
        end if
    end subroutine check
end program test_gp_projected
