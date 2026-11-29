program count_specification_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson, glm_results, test_chisquare_prob, &
        test_poisson_dispersion_generic, count_probability_test_result, poisson_variance_test_result
    implicit none
    real(dp) :: y(80),x(80,2),mu(80),probs(80,6),score(80,2),z(80,2)
    type(glm_results) :: fit
    type(count_probability_test_result) :: gof
    type(poisson_variance_test_result) :: disp
    integer :: i,j
    do i=1,size(y)
        x(i,1)=1.0_dp
        x(i,2)=sin(real(i,dp)*0.31_dp)
        y(i)=real(mod(i*i+3*i,11)/2,dp)
        if (mod(i,7)==0) y(i)=y(i)+5.0_dp
    end do
    fit=glm_poisson(y,x)
    if (fit%status/=0) error stop 'Poisson fit failed'
    mu=fit%fittedvalues
    probs(:,1)=exp(-mu)
    do j=2,size(probs,2)
        probs(:,j)=probs(:,j-1)*mu/real(j-1,dp)
    end do
    do j=1,size(x,2)
        score(:,j)=x(:,j)*(y-mu)
    end do
    ! Separate 0, 1, 2--5, and all counts >=6 into four bins.
    gof=test_chisquare_prob(y,probs,score,bin_edges=[0,1,2,6],include_tail=.true.)
    z(:,1)=1.0_dp
    z(:,2)=mu
    disp=test_poisson_dispersion_generic(y,mu,z,score_obs=score,cov_type='HC3')
    if (gof%status/=0.or.disp%status/=0) error stop 'Specification test failed'
    print '(a,f12.6,a,i0,a,es12.4)', 'Probability GOF: chi2=',gof%statistic,' df=',gof%df,' p=',gof%pvalue
    print '(a,4f12.3)', 'Observed: ',gof%observed
    print '(a,4f12.3)', 'Expected: ',gof%expected
    print '(a,f12.6,a,i0,a,es12.4)', 'Variance test: chi2=',disp%statistic,' df=',disp%df,' p=',disp%pvalue
end program
