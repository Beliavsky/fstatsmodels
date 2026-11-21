! SPDX-License-Identifier: MIT
! v0.27.0: stable Johansen eigenvalues under changes of variable units.
program vecm_cholesky_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: coint_johansen, johansen_results
    implicit none
    integer, parameter :: dp=real64,n=180
    real(dp) :: data(n,3), scaled(n,3), t,u,v,noise
    type(johansen_results) :: original, changed
    integer :: i
    data=0.0_dp
    u=0.0_dp
    v=0.0_dp
    noise=0.0_dp
    do i=1,n
        t=real(i,dp)
        u=u+0.05_dp+0.2_dp*sin(0.31_dp*t*t)+0.1_dp*cos(0.24_dp*t)
        v=v+0.02_dp+0.19_dp*cos(0.43_dp*t*t)
        noise=0.55_dp*noise+0.13_dp*sin(0.41_dp*t*t)
        data(i,:)=[u,0.8_dp*u+noise,v]
    end do
    scaled=data
    scaled(:,1)=scaled(:,1)*1.0e8_dp
    scaled(:,2)=scaled(:,2)*1.0e-8_dp
    original=coint_johansen(data,det_order=-1,k_ar_diff=1)
    changed=coint_johansen(scaled,det_order=-1,k_ar_diff=1)
    if (original%status/=0 .or. changed%status/=0) &
        error stop 'Johansen fit failed'
    print '(a,3f12.7)', 'Johansen canonical roots: ',original%eig
    print '(a,es13.5)', 'Maximum change after rescaling: ', &
        maxval(abs(original%eig-changed%eig))
end program vecm_cholesky_stability
