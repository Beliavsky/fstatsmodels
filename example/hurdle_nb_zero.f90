! SPDX-License-Identifier: MIT
! Reproducible censored-NB2 zero hurdle with zero-truncated NB2 counts.
program hurdle_nb_zero
    use, intrinsic :: iso_fortran_env, only: real64,int64
    use statsmodels, only: hurdle_negative_binomial_fit,hurdle_results,count_marginal_effects
    implicit none
    integer,parameter :: dp=real64,n=960
    real(dp) :: x(n,3),y(n),t,mu,lambda,alpha_zero,alpha_count,p0,main_p0, &
        mass,cumulative,target
    integer(int64) :: state
    integer :: i,k
    type(hurdle_results) :: fit
    type(count_marginal_effects) :: effect
    alpha_zero=1.2_dp
    alpha_count=0.7_dp
    state=918273_int64
    do i=1,n
        t=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(t/49.0_dp)+t/2200.0_dp
        x(i,3)=cos(t/39.0_dp)-t/2350.0_dp
        lambda=exp(-0.35_dp+1.75_dp*x(i,2)-1.2_dp*x(i,3))
        mu=exp(0.4_dp+0.6_dp*x(i,2)-0.3_dp*x(i,3))
        p0=(1.0_dp+alpha_zero*lambda)**(-1.0_dp/alpha_zero)
        if (uniform()<p0) then
            y(i)=0.0_dp
        else
            ! Inverse CDF sampling of an NB2 conditional on Y>0.
            main_p0=(1.0_dp+alpha_count*mu)**(-1.0_dp/alpha_count)
            target=main_p0+uniform()*(1.0_dp-main_p0)
            mass=main_p0
            cumulative=mass
            k=0
            do
                k=k+1
                mass=mass*(real(k-1,dp)+1.0_dp/alpha_count)*alpha_count*mu/ &
                    (real(k,dp)*(1.0_dp+alpha_count*mu))
                cumulative=cumulative+mass
                if (cumulative>=target .or. k>=10000) exit
            end do
            y(i)=real(k,dp)
        end if
    end do
    fit=hurdle_negative_binomial_fit(y,x,zero_dist='negbin')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Censored-NB2 hurdle fit failed'
    end if
    effect=fit%marginal_effects(x(1:5,:),confidence_level=0.95_dp)
    print '(a,i0)', 'Observations: ',fit%nobs
    print '(a,f12.5)', 'Log likelihood: ',fit%llf
    print '(a,f10.5)', 'Zero-model NB2 dispersion: ',fit%alpha_zero
    print '(a,f10.5)', 'Count-model NB2 dispersion: ',fit%alpha
    print '(a,f10.5)', 'Average zero-gate effect, X2: ',effect%ame_gate(2)
    print '(a,f10.5)', 'Its delta-method standard error: ',effect%ame_se_gate(2)
    print '(a,2f10.5)', 'Its 95% CI: ',effect%ame_ci_lower_gate(2),effect%ame_ci_upper_gate(2)
    ! The same predictors X2 and X3 appear in both the NB2 zero gate and NB2 count model.
    effect=fit%joint_marginal_effects(x(1:5,:),count_columns=[2,3],gate_columns=[2,3])
    print '(a,2f10.5)', 'Joint AMEs for X2 and X3: ',effect%ame_joint
    print '(a,2f10.5)', 'Joint AME delta-method SEs: ',effect%ame_se_joint
    print '(a,2f10.5)', 'Joint X2 95% CI: ',effect%ame_ci_lower_joint(1),effect%ame_ci_upper_joint(1)
contains
    real(dp) function uniform() result(u)
        !! Small deterministic LCG for a self-contained reproducible example.
        state=mod(1664525_int64*state+1013904223_int64,4294967296_int64)
        u=(real(state,dp)+0.5_dp)/4294967296.0_dp
    end function uniform
end program hurdle_nb_zero
