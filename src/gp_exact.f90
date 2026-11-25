! SPDX-License-Identifier: Apache-2.0
! This file includes a modified adaptation of the squared-exponential
! covariance value and input-derivative formulas from ots22/gpf,
!   https://github.com/ots22/gpf/blob/master/src/cov_sqexp.f90
! licensed under Apache-2.0; see licenses/gpf-Apache-2.0.txt.
! Modifications: make the kernel dependency-free, add input/shape checks,
! derivative-observation covariance assembly, and an independent dense exact
! Gaussian-process conditioning implementation. The exact GP design also
! references Christopher Albert's MIT-licensed lazy-fortran/fortgp project,
! but none of fortgp's source code is copied or linked.
module statsmodels_gp_exact
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: log_2pi=log(2.0_dp*acos(-1.0_dp))
    public :: gp_rbf_covariance, gp_exact_fit, gp_exact_results

    type :: gp_exact_results
        !! Exact GP posterior with fixed RBF hyperparameters.
        real(dp), allocatable :: train_x(:,:)       !! x(ndim,ntrain)
        real(dp), allocatable :: train_y(:)         !! ntrain target values
        real(dp), allocatable :: train_noise(:,:)   !! ntrain x ntrain covariance
        real(dp), allocatable :: length(:)         !! positive lengthscale for each dimension
        integer, allocatable :: obs_type(:)        !! 0=value, 1..ndim=partial derivative
        real(dp), allocatable :: chol(:,:)         !! Cholesky of noisy training covariance
        real(dp), allocatable :: alpha(:)          !! Sigma^-1 * y
        real(dp) :: amplitude=0.0_dp               !! positive prior standard deviation
        real(dp) :: llf=0.0_dp                     !! normalized log marginal likelihood
        integer :: status=1                       !! 0 success; 1 invalid input; 2 covariance not positive definite
        character(len=160) :: message='Not fitted' !! descriptive fit result
    contains
        procedure :: predict => gp_exact_predict
    end type gp_exact_results

contains
    function gp_rbf_covariance(x,z,amplitude,length,status,obs_type_x,obs_type_z) result(k)
        !! RBF covariance and cross-covariance for function or derivative data.
        !! Derivative formulas adapted from gpf/src/cov_sqexp.f90 (Apache-2.0).
        real(dp), intent(in) :: x(:,:)  !! first coordinates, (ndim,nx)
        real(dp), intent(in) :: z(:,:)  !! second coordinates, (ndim,nz)
        real(dp), intent(in) :: amplitude !! positive prior standard deviation
        real(dp), intent(in) :: length(:) !! positive length for each dimension
        integer, intent(out), optional :: status !! 0 success, 1 invalid shapes/data
        integer, intent(in), optional :: obs_type_x(:) !! 0 value or 1..ndim derivative, nx
        integer, intent(in), optional :: obs_type_z(:) !! 0 value or 1..ndim derivative, nz
        real(dp), allocatable :: k(:,:) !! covariance, (nx,nz)
        integer, allocatable :: tx(:),tz(:)
        integer :: nx,nz,ndim,i,j,a,b
        real(dp) :: dist,delta(size(x,1)),v,t
        ndim=size(x,1);nx=size(x,2);nz=size(z,2)
        allocate(k(nx,nz))
        k=0.0_dp
        if (present(status)) status=1
        if (ndim<1 .or. nx<1 .or. nz<1) return
        if (size(z,1)/=ndim .or. size(length)/=ndim) return
        if (.not.ieee_is_finite(amplitude)) return
        if (amplitude<=0.0_dp .or. .not.all(ieee_is_finite(length))) return
        if (any(length<=0.0_dp)) return
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(z))) return
        allocate(tx(nx),tz(nz))
        tx=0;tz=0
        if (present(obs_type_x)) then
            if (size(obs_type_x)/=nx) return
            tx=obs_type_x
        end if
        if (present(obs_type_z)) then
            if (size(obs_type_z)/=nz) return
            tz=obs_type_z
        end if
        if (any(tx<0) .or. any(tx>ndim) .or. any(tz<0) .or. any(tz>ndim)) return
        do j=1,nz
            b=tz(j)
            do i=1,nx
                a=tx(i)
                delta=x(:,i)-z(:,j)
                dist=sum((delta/length)**2)
                v=amplitude**2*exp(-0.5_dp*dist)
                if (a>0 .and. b>0) then
                    t=-delta(a)*delta(b)/(length(a)**2*length(b)**2)
                    if (a==b) t=t+1.0_dp/length(a)**2
                    k(i,j)=t*v
                else if (a>0) then
                    k(i,j)=-delta(a)*v/length(a)**2
                else if (b>0) then
                    k(i,j)=delta(b)*v/length(b)**2
                else
                    k(i,j)=v
                end if
            end do
        end do
        if (.not.all(ieee_is_finite(k))) return
        if (present(status)) status=0
    end function gp_rbf_covariance

    function gp_exact_fit(x,y,noise_cov,amplitude,length,obs_type) result(fit)
        !! Exact Gaussian-process likelihood and precomputed conditioning data.
        !! No parameter estimation is performed (fixed kernel hyperparameters).
        real(dp), intent(in) :: x(:,:)        !! training coordinates (ndim,n)
        real(dp), intent(in) :: y(:)          !! training observations (n)
        real(dp), intent(in) :: noise_cov(:,:) !! independent observation-noise covariance (n,n)
        real(dp), intent(in) :: amplitude      !! prior standard deviation >0
        real(dp), intent(in) :: length(:)      !! lengthscales (ndim), positive
        integer, intent(in), optional :: obs_type(:) !! observed derivative index, n; default 0
        type(gp_exact_results) :: fit
        real(dp), allocatable :: sigma(:,:),kernel(:,:),chol(:,:),alpha(:)
        integer :: n,info
        n=size(x,2)
        fit%message='Invalid GP input dimensions or values'
        if (n<1 .or. size(y)/=n .or. size(noise_cov,1)/=n .or. &
            size(noise_cov,2)/=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(noise_cov))) return
        if (present(obs_type)) then
            if (size(obs_type)/=n) return
            kernel=gp_rbf_covariance(x,x,amplitude,length,info,obs_type,obs_type)
        else
            kernel=gp_rbf_covariance(x,x,amplitude,length,info)
        end if
        if (info/=0) return
        if (maxval(abs(noise_cov-transpose(noise_cov)))> &
            1.0e-12_dp*max(1.0_dp,maxval(abs(noise_cov)))) then
            fit%message='Observation-noise covariance must be symmetric'
            return
        end if
        if (.not.noise_is_psd(noise_cov)) then
            fit%message='Observation-noise covariance is not positive semidefinite'
            return
        end if
        sigma=kernel+0.5_dp*(noise_cov+transpose(noise_cov))
        if (.not.all(ieee_is_finite(sigma))) return
        if (minval(diag(sigma))<=0.0_dp) then
            fit%message='Nonpositive covariance diagonal'
            return
        end if
        allocate(chol(n,n),alpha(n))
        call chol_factor(sigma,chol,info)
        if (info/=0) then
            fit%status=2
            fit%message='Training covariance not positive definite'
            return
        end if
        call chol_solve(chol,y,alpha)
        fit%llf=-0.5_dp*(dot_product(y,alpha)+2.0_dp*sum(log(diag(chol)))+real(n,dp)*log_2pi)
        if (.not.ieee_is_finite(fit%llf)) return
        fit%train_x=x
        fit%train_y=y
        fit%train_noise=noise_cov
        fit%length=length
        fit%amplitude=amplitude
        allocate(fit%obs_type(n))
        fit%obs_type=0
        if (present(obs_type)) fit%obs_type=obs_type
        fit%chol=chol
        fit%alpha=alpha
        fit%status=0
        fit%message='ok'
    end function gp_exact_fit

    subroutine gp_exact_predict(fit,query,mean,latent_cov,status,query_obs_type, &
                                 future_noise_cov,observation_cov)
        !! Posterior conditional mean and full covariance for latent GP queries.
        !! future_noise_cov, if supplied, is independent of training noise.
        class(gp_exact_results), intent(in) :: fit !! completed GP fit
        real(dp), intent(in) :: query(:,:)    !! query coordinates (ndim,nquery)
        real(dp), allocatable, intent(out) :: mean(:) !! posterior mean, nquery
        real(dp), allocatable, intent(out) :: latent_cov(:,:) !! posterior latent covariance
        integer, intent(out) :: status       !! 0 success, 1 invalid shapes or values
        integer, intent(in), optional :: query_obs_type(:) !! 0 value or derivative, nquery
        real(dp), intent(in), optional :: future_noise_cov(:,:) !! new independent measurement noise
        real(dp), allocatable, intent(out), optional :: observation_cov(:,:) !! latent+future noise
        real(dp), allocatable :: cross(:,:),prior(:,:),solved(:,:)
        integer, allocatable :: types(:)
        integer :: i,nq,ntrain,info
        status=1
        if (fit%status/=0) return
        nq=size(query,2)
        ntrain=size(fit%train_y)
        if (nq<1 .or. size(query,1)/=size(fit%train_x,1)) return
        allocate(types(nq))
        types=0
        if (present(query_obs_type)) then
            if (size(query_obs_type)/=nq) return
            types=query_obs_type
        end if
        cross=gp_rbf_covariance(fit%train_x,query,fit%amplitude,fit%length, &
            info,fit%obs_type,types)
        if (info/=0) return
        prior=gp_rbf_covariance(query,query,fit%amplitude,fit%length,info,types,types)
        if (info/=0) return
        allocate(mean(nq),latent_cov(nq,nq),solved(ntrain,nq))
        mean=matmul(transpose(cross),fit%alpha)
        do i=1,nq
            call chol_solve(fit%chol,cross(:,i),solved(:,i))
        end do
        latent_cov=prior-matmul(transpose(cross),solved)
        latent_cov=0.5_dp*(latent_cov+transpose(latent_cov))
        if (.not.all(ieee_is_finite(mean)) .or. .not.all(ieee_is_finite(latent_cov))) then
            deallocate(mean,latent_cov)
            return
        end if
        if (present(observation_cov)) then
            observation_cov=latent_cov
        end if
        if (present(future_noise_cov)) then
            if (size(future_noise_cov,1)/=nq .or. size(future_noise_cov,2)/=nq) then
                deallocate(mean,latent_cov)
                if (present(observation_cov)) deallocate(observation_cov)
                return
            end if
            if (.not.all(ieee_is_finite(future_noise_cov))) then
                deallocate(mean,latent_cov)
                if (present(observation_cov)) deallocate(observation_cov)
                return
            end if
            if (maxval(abs(future_noise_cov-transpose(future_noise_cov)))> &
                1.0e-12_dp*max(1.0_dp,maxval(abs(future_noise_cov)))) then
                deallocate(mean,latent_cov)
                if (present(observation_cov)) deallocate(observation_cov)
                return
            end if
            if (present(observation_cov)) observation_cov=observation_cov+future_noise_cov
        end if
        status=0
    end subroutine gp_exact_predict

    function noise_is_psd(noise) result(ok)
        !! Accept zero or positive-semidefinite observation noise, not negative variance.
        !! LDL-like Cholesky with explicit zero-pivot handling and scale tolerance.
        real(dp), intent(in) :: noise(:,:) !! symmetric covariance (n,n)
        logical :: ok
        real(dp), allocatable :: a(:,:),l(:,:)
        real(dp) :: s,tol
        integer :: n,i,j
        n=size(noise,1)
        allocate(a(n,n),l(n,n))
        a=0.5_dp*(noise+transpose(noise))
        l=0.0_dp
        ok=.false.
        tol=1.0e-12_dp*max(maxval(abs(a)),tiny(1.0_dp))
        do j=1,n
            s=a(j,j)-dot_product(l(j,1:j-1),l(j,1:j-1))
            if (s< -tol) return
            if (s<=tol) then
                do i=j+1,n
                    s=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                    if (abs(s)>tol) return
                end do
                cycle
            end if
            l(j,j)=sqrt(s)
            do i=j+1,n
                s=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                l(i,j)=s/l(j,j)
            end do
        end do
        ok=.true.
    end function noise_is_psd

    subroutine chol_factor(sigma,l,info)
        real(dp), intent(in) :: sigma(:,:) !! SPD covariance matrix
        real(dp), intent(out) :: l(:,:) !! lower triangular factor
        integer, intent(out) :: info !! 0 success, 2 singular
        integer :: i,j,n
        real(dp) :: s
        n=size(sigma,1)
        l=0.0_dp
        info=2
        do j=1,n
            s=sigma(j,j)-dot_product(l(j,1:j-1),l(j,1:j-1))
            if (.not.ieee_is_finite(s)) return
            if (s<=1.0e-14_dp*abs(sigma(j,j))) return
            l(j,j)=sqrt(s)
            do i=j+1,n
                s=sigma(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                l(i,j)=s/l(j,j)
            end do
        end do
        info=0
    end subroutine chol_factor

    subroutine chol_solve(l,b,x)
        real(dp), intent(in) :: l(:,:) !! Cholesky factor (n,n)
        real(dp), intent(in) :: b(:) !! right side (n)
        real(dp), intent(out) :: x(:) !! solution (n)
        integer :: i,j,n
        n=size(b)
        x=b
        do i=1,n
            do j=1,i-1
                x(i)=x(i)-l(i,j)*x(j)
            end do
            x(i)=x(i)/l(i,i)
        end do
        do i=n,1,-1
            do j=i+1,n
                x(i)=x(i)-l(j,i)*x(j)
            end do
            x(i)=x(i)/l(i,i)
        end do
    end subroutine chol_solve

    function diag(a) result(d)
        real(dp), intent(in) :: a(:,:) !! square matrix
        real(dp), allocatable :: d(:) !! diagonal
        integer :: i
        allocate(d(size(a,1)))
        do i=1,size(d)
            d(i)=a(i,i)
        end do
    end function diag
end module statsmodels_gp_exact
