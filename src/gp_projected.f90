! SPDX-License-Identifier: Apache-2.0
! Projected-process (DTC) Gaussian-process regression, adapted and extended
! from the covariance reduction and likelihood in ots22/gpf/src/gp_sparse.f90:
!   https://github.com/ots22/gpf/blob/master/src/gp_sparse.f90
! Original project: ots22/gpf, Apache License 2.0.
! License retained at licenses/gpf-Apache-2.0.txt.
! Modifications: independently implemented inducing-point coordinates and
! derivatives, stable Cholesky/Woodbury evaluation without explicit inverses,
! arbitrary strictly positive diagonal measurement noise, normalized marginal
! likelihood, full joint predictive covariance, and the FITC correction.
! This module does not require LAPACK, NLopt, or the original GPF library.
module statsmodels_gp_projected
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_gp_exact, only: gp_rbf_covariance
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: log_2pi = log(2.0_dp * acos(-1.0_dp))
    public :: gp_projected_fit, gp_projected_results

    type :: gp_projected_results
        !! Reduced-rank GP likelihood and predictor (DTC or FITC).
        !! Covariance prior: anisotropic squared exponential with optional
        !! first-derivative observations. The mean is fixed at zero.
        real(dp), allocatable :: inducing_x(:,:)      !! coordinates (ndim,m)
        integer, allocatable :: inducing_obs_type(:)  !! derivative type, (m)
        real(dp), allocatable :: length(:)            !! positive lengthscale per dimension
        real(dp), allocatable :: chol_kmm(:,:)        !! Cholesky of inducing-point kernel, (m,m)
        real(dp), allocatable :: chol_a(:,:)          !! Cholesky of Kmm+Kmn D^-1 Knm, (m,m)
        real(dp), allocatable :: alpha(:)             !! A^-1 Kmn D^-1 y, (m)
        real(dp), allocatable :: diagonal_correction(:) !! FITC Kii-Qii (DTC: zero), (n)
        real(dp) :: amplitude = 0.0_dp                !! prior standard deviation
        real(dp) :: llf = 0.0_dp                      !! normalized log marginal likelihood
        integer :: nobs = 0                         !! number of observations
        integer :: ninducing = 0                     !! number of inducing observations
        character(len=4) :: method = 'dtc'          !! 'dtc' or 'fitc'
        integer :: status = 1                       !! 0 success; 1 invalid input; 2 singular covariance
        character(len=160) :: message = 'Not fitted' !! descriptive diagnostic
    contains
        procedure :: predict => gp_projected_predict
    end type gp_projected_results
contains
    function gp_projected_fit(x,y,noise_var,inducing_x,amplitude,length, &
                              obs_type,inducing_obs_type,method) result(fit)
        !! Fit deterministic training conditional (DTC) or FITC sparse GP.
        !! This uses m x m matrix factorization and an m x n cross-kernel;
        !! no n x n training covariance is formed.
        real(dp), intent(in) :: x(:,:)             !! observed coordinates (ndim,n)
        real(dp), intent(in) :: y(:)               !! observed values, n
        real(dp), intent(in) :: noise_var(:)       !! strictly positive independent noise variances, n
        real(dp), intent(in) :: inducing_x(:,:)    !! inducing coordinates (ndim,m), m<=n
        real(dp), intent(in) :: amplitude          !! prior standard deviation >0
        real(dp), intent(in) :: length(:)          !! positive lengthscales (ndim)
        integer, intent(in), optional :: obs_type(:) !! observed derivative type (n), 0..ndim
        integer, intent(in), optional :: inducing_obs_type(:) !! inducing derivative type (m)
        character(len=*), intent(in), optional :: method !! 'dtc' (default), 'fitc'
        type(gp_projected_results) :: fit
        real(dp), allocatable :: kmm(:,:),kmn(:,:),lk(:,:),la(:,:), &
            a(:,:),beta(:),weight(:),b(:),diag_correction(:),rhs(:)
        integer, allocatable :: tx(:),tu(:)
        real(dp) :: prior_diag,qdiag,likelihood_quadratic,logdet
        integer :: n,m,ndim,i,j,info
        character(len=4) :: which

        fit%message='Invalid projected-GP dimensions or values'
        ndim=size(x,1)
        n=size(x,2)
        m=size(inducing_x,2)
        if (ndim<1 .or. n<1 .or. m<1 .or. m>n) return
        if (size(inducing_x,1)/=ndim .or. size(length)/=ndim) return
        if (size(y)/=n .or. size(noise_var)/=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(noise_var))) return
        if (any(noise_var<=0.0_dp)) then
            fit%message='All observation-noise variances must be positive'
            return
        end if
        if (.not.ieee_is_finite(amplitude)) return
        if (amplitude<=0.0_dp) return
        if (.not.all(ieee_is_finite(length)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(inducing_x))) return
        if (any(length<=0.0_dp)) return
        which='dtc'
        if (present(method)) then
            select case(trim(adjustl(method)))
            case('dtc','DTC')
                which='dtc'
            case('fitc','FITC')
                which='fitc'
            case default
                fit%message='Unknown sparse-GP approximation; expected dtc or fitc'
                return
            end select
        end if
        allocate(tx(n),tu(m))
        tx=0
        tu=0
        if (present(obs_type)) then
            if (size(obs_type)/=n) return
            tx=obs_type
        end if
        if (present(inducing_obs_type)) then
            if (size(inducing_obs_type)/=m) return
            tu=inducing_obs_type
        end if
        if (any(tx<0) .or. any(tx>ndim) .or. any(tu<0) .or. any(tu>ndim)) return
        kmm=gp_rbf_covariance(inducing_x,inducing_x,amplitude,length,info,tu,tu)
        if (info/=0) return
        kmn=gp_rbf_covariance(inducing_x,x,amplitude,length,info,tu,tx)
        if (info/=0) return
        if (.not.all(ieee_is_finite(kmm)) .or. .not.all(ieee_is_finite(kmn))) return
        allocate(lk(m,m),la(m,m),a(m,m),beta(m),b(m),rhs(m),weight(n),diag_correction(n))
        call projected_cholesky(kmm,lk,info)
        if (info/=0) then
            fit%status=2
            fit%message='Inducing-point covariance not positive definite'
            return
        end if
        diag_correction=0.0_dp
        if (which=='fitc') then
            ! The FITC training diagonal is exactly Kii + measurement noise,
            ! while DTC uses Qii + measurement noise.
            do j=1,n
                if (tx(j)==0) then
                    prior_diag=amplitude**2
                else
                    prior_diag=(amplitude/length(tx(j)))**2
                end if
                call projected_solve(lk,kmn(:,j),rhs)
                qdiag=dot_product(kmn(:,j),rhs)
                if (.not.ieee_is_finite(qdiag)) return
                if (qdiag>prior_diag+1.0e-9_dp*max(1.0_dp,prior_diag)) then
                    fit%status=2
                    fit%message='Invalid FITC conditional variance'
                    return
                end if
                diag_correction(j)=max(0.0_dp,prior_diag-qdiag)
            end do
        end if
        weight=noise_var+diag_correction
        if (.not.all(ieee_is_finite(weight))) return
        if (any(weight<=0.0_dp)) return
        ! A = Kmm + Kmn D^{-1} Knm, b = Kmn D^{-1} y.
        a=kmm
        do j=1,n
            do i=1,m
                a(:,i)=a(:,i)+kmn(:,j)*(kmn(i,j)/weight(j))
            end do
        end do
        a=0.5_dp*(a+transpose(a))
        if (.not.all(ieee_is_finite(a))) return
        call projected_cholesky(a,la,info)
        if (info/=0) then
            fit%status=2
            fit%message='Reduced covariance not positive definite'
            return
        end if
        b=matmul(kmn,y/weight)
        call projected_solve(la,b,beta)
        likelihood_quadratic=sum((y/weight)*y)-dot_product(b,beta)
        logdet=sum(log(weight))+2.0_dp*sum(log(projected_diagonal(la))) &
               -2.0_dp*sum(log(projected_diagonal(lk)))
        fit%llf=-0.5_dp*(real(n,dp)*log_2pi+logdet+likelihood_quadratic)
        if (.not.ieee_is_finite(fit%llf)) then
            fit%message='Non-finite sparse-GP log marginal likelihood'
            return
        end if
        fit%inducing_x=inducing_x
        fit%inducing_obs_type=tu
        fit%length=length
        fit%amplitude=amplitude
        fit%chol_kmm=lk
        fit%chol_a=la
        fit%alpha=beta
        fit%diagonal_correction=diag_correction
        fit%nobs=n
        fit%ninducing=m
        fit%method=which
        fit%status=0
        fit%message='ok'
    end function gp_projected_fit

    subroutine gp_projected_predict(fit,query,mean,latent_cov,status,query_obs_type, &
                                    future_noise_var,observation_cov)
        !! Return the projected-process conditional mean and full latent covariance.
        !! FITC uses the same test-time conditional process with its own
        !! FITC-corrected training covariance. Future noise is independent.
        class(gp_projected_results), intent(in) :: fit !! completed projected GP
        real(dp), intent(in) :: query(:,:)         !! coordinates (ndim,nquery)
        real(dp), allocatable, intent(out) :: mean(:) !! predictive mean, (nquery)
        real(dp), allocatable, intent(out) :: latent_cov(:,:) !! covariance (nquery,nquery)
        integer, intent(out) :: status            !! 0 success, 1 invalid input
        integer, intent(in), optional :: query_obs_type(:) !! 0=value, 1..ndim derivative
        real(dp), intent(in), optional :: future_noise_var(:) !! diagonal new noise >=0
        real(dp), allocatable, intent(out), optional :: observation_cov(:,:) !! latent+noise
        real(dp), allocatable :: kmq(:,:),kqq(:,:),sol_k(:,:),sol_a(:,:)
        integer, allocatable :: tq(:)
        integer :: nquery,m,i,j,info
        status=1
        if (fit%status/=0) return
        nquery=size(query,2)
        m=fit%ninducing
        if (nquery<1 .or. size(query,1)/=size(fit%inducing_x,1)) return
        if (.not.all(ieee_is_finite(query))) return
        if (present(future_noise_var)) then
            if (size(future_noise_var)/=nquery) return
            if (.not.all(ieee_is_finite(future_noise_var))) return
            if (any(future_noise_var<0.0_dp)) return
        end if
        allocate(tq(nquery))
        tq=0
        if (present(query_obs_type)) then
            if (size(query_obs_type)/=nquery) return
            tq=query_obs_type
        end if
        if (any(tq<0) .or. any(tq>size(query,1))) return
        kmq=gp_rbf_covariance(fit%inducing_x,query,fit%amplitude,fit%length,info, &
                              fit%inducing_obs_type,tq)
        if (info/=0) return
        kqq=gp_rbf_covariance(query,query,fit%amplitude,fit%length,info,tq,tq)
        if (info/=0) return
        allocate(mean(nquery),latent_cov(nquery,nquery),sol_k(m,nquery),sol_a(m,nquery))
        mean=matmul(transpose(kmq),fit%alpha)
        do j=1,nquery
            call projected_solve(fit%chol_kmm,kmq(:,j),sol_k(:,j))
            call projected_solve(fit%chol_a,kmq(:,j),sol_a(:,j))
        end do
        latent_cov=kqq-matmul(transpose(kmq),sol_k-sol_a)
        latent_cov=0.5_dp*(latent_cov+transpose(latent_cov))
        if (.not.all(ieee_is_finite(mean)) .or. .not.all(ieee_is_finite(latent_cov))) then
            deallocate(mean,latent_cov)
            return
        end if
        if (present(observation_cov)) then
            observation_cov=latent_cov
            if (present(future_noise_var)) then
                do i=1,nquery
                    observation_cov(i,i)=observation_cov(i,i)+future_noise_var(i)
                end do
            end if
        end if
        status=0
    end subroutine gp_projected_predict

    subroutine projected_cholesky(sigma,l,info)
        !! Cholesky factorization of a symmetric positive-definite matrix.
        real(dp), intent(in) :: sigma(:,:) !! covariance matrix (m,m)
        real(dp), intent(out) :: l(:,:) !! lower triangular Cholesky factor
        integer, intent(out) :: info !! 0 success, 2 nonpositive pivot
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
    end subroutine projected_cholesky

    subroutine projected_solve(l,b,x)
        !! Solve L L^T x=b for an SPD Cholesky factor L.
        real(dp), intent(in) :: l(:,:) !! lower triangular factor (m,m)
        real(dp), intent(in) :: b(:) !! right-hand side, (m)
        real(dp), intent(out) :: x(:) !! solution, (m)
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
    end subroutine projected_solve

    function projected_diagonal(a) result(d)
        !! Return matrix diagonal for the log determinant.
        real(dp), intent(in) :: a(:,:) !! square matrix
        real(dp), allocatable :: d(:) !! diagonal
        integer :: i
        allocate(d(size(a,1)))
        do i=1,size(d)
            d(i)=a(i,i)
        end do
    end function projected_diagonal
end module statsmodels_gp_projected
