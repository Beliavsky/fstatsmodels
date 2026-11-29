program ivgmm_cluster_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: iv_gmm_results, iv2sls_fit, linear_ivgmm_fit, linear_ivgmm_cue_fit
    implicit none
    integer, parameter :: dp=real64,n=300,ng=50
    real(dp) :: y(n),x(n,2),z(n,3),u,shock,t
    integer :: groups(n),i,g
    type(iv_gmm_results) :: two_stage,two_step,cue
    do i=1,n
        g=mod(i-1,ng)+1
        groups(i)=17*g-900
        t=real(i,dp)
        z(i,:)=[1.0_dp,sin(0.41_dp*t),cos(0.73_dp*t)]
        shock=sin(1.71_dp*real(g,dp))
        u=0.25_dp*(shock+cos(1.17_dp*t))
        x(i,:)=[1.0_dp,0.8_dp*z(i,2)+0.3_dp*z(i,3)+0.5_dp*u]
        y(i)=0.4_dp+0.9_dp*x(i,2)+u
    end do
    two_stage=iv2sls_fit(y,x,z,cov_type='cluster',groups=groups,cluster_correction=.true.)
    two_step=linear_ivgmm_fit(y,x,z,weight_method='cluster',groups=groups,cluster_correction=.true.)
    cue=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups,cluster_correction=.true.)
    call show('2SLS',two_stage)
    call show('Two-step GMM',two_step)
    call show('Continuously updated GMM',cue)
contains
    subroutine show(name,fit)
        character(len=*), intent(in) :: name
        type(iv_gmm_results), intent(in) :: fit
        if (fit%status/=0) error stop fit%message
        print '(a,1x,i0,a)', name,fit%n_clusters,' clusters'
        print '(a,2f12.6)', ' Coefficients:',fit%params
        print '(a,2f12.6)', ' Standard errors:',fit%bse
        if (fit%j_test_valid) print '(a,2f12.6)', ' Hansen J, p-value:',fit%j_stat,fit%j_pvalue
    end subroutine show
end program ivgmm_cluster_example
