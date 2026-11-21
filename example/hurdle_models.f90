! Demonstration of hurdle-Poisson and hurdle-NB2 regression and mean marginal effects.
program hurdle_models
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, &
        hurdle_results, count_marginal_effects, compare_count_models, count_model_comparison_results
    implicit none
    integer, parameter :: dp=real64,n=400
    real(dp), parameter :: dispersion=0.8_dp
    real(dp) :: x(n,3),y(n),t,lambda,mu,pzero,p1,r,cumulative,u,prob,psucc
    integer :: i,j,k,ns
    integer, allocatable :: seeds(:)
    type(hurdle_results) :: hp,hn
    type(count_marginal_effects) :: me
    type(count_model_comparison_results) :: comparison
    call random_seed(size=ns)
    allocate(seeds(ns))
    seeds=20261114
    call random_seed(put=seeds)
    r=1.0_dp/dispersion
    do i=1,n
        t=real(i,dp)
        x(i,1)=1.0_dp
        x(i,2)=sin(t/24.0_dp)+t/850.0_dp
        x(i,3)=cos(t/31.0_dp)-t/1100.0_dp
        lambda=exp(-0.15_dp+0.40_dp*x(i,2)-0.10_dp*x(i,3))
        mu=exp(0.55_dp+0.55_dp*x(i,2)-0.25_dp*x(i,3))
        y(i)=0.0_dp
        call random_number(u)
        if (u>1.0_dp-exp(-lambda)) cycle
        pzero=(1.0_dp+dispersion*mu)**(-r)
        psucc=dispersion*mu/(1.0_dp+dispersion*mu)
        p1=pzero*r*psucc
        call random_number(u)
        prob=p1/(1.0_dp-pzero)
        cumulative=0.0_dp
        do k=1,1000
            cumulative=cumulative+prob
            if (u<=cumulative) exit
            prob=prob*(real(k,dp)+r)*psucc/real(k+1,dp)
        end do
        y(i)=real(k,dp)
    end do
    hp=hurdle_poisson_fit(y,x)
    hn=hurdle_negative_binomial_fit(y,x)
    if (hp%status/=0) then
        print *, 'Hurdle Poisson fit error: ', trim(hp%message)
        error stop 1
    end if
    if (hn%status/=0) then
        print *, 'Hurdle NB2 fit error: ', trim(hn%message)
        error stop 1
    end if
    comparison=compare_count_models(hurdle_poisson=hp,hurdle_nb2=hn)
    if (comparison%status/=0) error stop 'Hurdle model comparison failed'
    print '(a, i0)', 'Observations: ', n
    print '(a, f10.5)', 'Zero fraction: ',real(count(y==0.0_dp),dp)/real(n,dp)
    print '(a)', 'Model           Log-likelihood       AIC           BIC'
    do j=1,comparison%nmodels
        print '(a12,3f15.4)', comparison%names(j),comparison%llf(j),comparison%aic(j),comparison%bic(j)
    end do
    print '(a,f10.5)', 'Estimated NB2 alpha: ', hn%alpha
    me=hn%marginal_effects(x(1:3,:))
    print '(a,3f12.6)', 'Predicted means: ',me%mean
    print '(a,2f12.6)', 'Average main model slope effects: ',me%ame_count(2:3)
    print '(a,2f12.6)', 'Average hurdle slope effects: ',me%ame_gate(2:3)
end program hurdle_models
