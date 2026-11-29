! SPDX-License-Identifier: MIT
program general_gmm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gmm_results, gmm_fit, gmm_cue_fit
    implicit none
    integer, parameter :: dp=real64, n=200
    real(dp) :: data(n,1), start(2), u1,u2,pi
    type(gmm_results) :: fit,cue
    integer :: i
    ! Deterministic approximately Gaussian sample, using Box-Muller.
    pi=acos(-1.0_dp)
    do i=1,n
        u1=(real(mod(i*73,211),dp)+0.5_dp)/211.0_dp
        u2=(real(mod(i*109,223),dp)+0.5_dp)/223.0_dp
        data(i,1)=0.7_dp+0.8_dp*sqrt(-2.0_dp*log(u1))*cos(2.0_dp*pi*u2)
    end do
    start=[0.6_dp,-0.5_dp]
    fit=gmm_fit(data,start,4,normal_moments,nstep=2,centered=.true.,jacobian=normal_jacobian)
    if (fit%status/=0) error stop fit%message
    cue=gmm_cue_fit(data,fit%params,4,normal_moments,centered=.true.,jacobian=normal_jacobian)
    if (cue%status/=0) error stop cue%message
    print '(a,2f12.6)', 'Two-step mean, log variance:',fit%params
    print '(a,2f12.6)', 'Standard errors:            ',fit%bse
    print '(a,f12.6)', 'Hansen J p-value:           ',fit%j_pvalue
    print '(a,2f12.6)', 'CUE mean, log variance:     ',cue%params
    print '(a,2f12.6)', 'Standard errors:            ',cue%bse
    print '(a,f12.6)', 'Hansen J p-value:           ',cue%j_pvalue
contains
    subroutine normal_moments(beta,x,m)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: m(:,:)
        real(dp) :: z(size(x,1)),v
        z=x(:,1)-beta(1)
        v=exp(beta(2))
        m(:,1)=z
        m(:,2)=z*z-v
        m(:,3)=z**3
        m(:,4)=(z**4-3.0_dp*v*v)/4.0_dp
    end subroutine normal_moments
    subroutine normal_jacobian(beta,x,j)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: j(:,:,:)
        real(dp) :: z(size(x,1)),v
        z=x(:,1)-beta(1)
        v=exp(beta(2))
        j=0.0_dp
        j(:,1,1)=-1.0_dp
        j(:,2,1)=-2.0_dp*z
        j(:,2,2)=-v
        j(:,3,1)=-3.0_dp*z*z
        j(:,4,1)=-z**3
        j(:,4,2)=-1.5_dp*v*v
    end subroutine normal_jacobian
end program general_gmm_example
