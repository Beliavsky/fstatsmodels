! SPDX-License-Identifier: MIT
program ivgmm_cue_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: linear_ivgmm_cue_fit, linear_ivgmm_fit, iv_gmm_results
    implicit none
    integer, parameter :: dp=real64,n=240
    real(dp) :: y(n),x(n,2),z(n,3),a,b,u,t
    type(iv_gmm_results) :: cue,two_step
    integer :: i
    ! Deterministic illustrative dataset: the second regressor depends on the error.
    do i=1,n
        t=real(i,dp)
        a=sin(0.37_dp*t)
        b=cos(0.71_dp*t)
        u=0.25_dp*sin(1.39_dp*t)*(1.0_dp+0.5_dp*abs(a))
        z(i,:)=[1.0_dp,a,b]
        x(i,:)=[1.0_dp,a+0.4_dp*b+u]
        y(i)=0.8_dp+0.6_dp*x(i,2)+u
    end do
    two_step=linear_ivgmm_fit(y,x,z,nstep=2)
    if (two_step%status/=0) error stop two_step%message
    cue=linear_ivgmm_cue_fit(y,x,z,weight_method='HC0')
    if (cue%status/=0) error stop cue%message
    print '(a,2f13.8)', 'Two-step estimates: ',two_step%params
    print '(a,2f13.8)', 'CUE estimates:      ',cue%params
    print '(a,2f13.8)', 'CUE standard errors:',cue%bse
    print '(a,2f13.8)', 'Hansen J, p-value:  ',cue%j_stat,cue%j_pvalue
    print '(a,es13.5)', 'Scaled CUE score:   ',cue%cue_grad_norm
end program ivgmm_cue_example
