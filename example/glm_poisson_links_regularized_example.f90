! SPDX-License-Identifier: MIT
program glm_poisson_links_regularized_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_regularized_results, glm_poisson_fit_regularized
    implicit none
    type(glm_regularized_results) :: fit
    real(dp) :: x(8,2), y(8), freq(8)
    integer :: i
    character(len=8), parameter :: links(2)=[character(len=8) :: 'identity','sqrt']
    x(:,1)=[-1.0_dp,-.5_dp,0.0_dp,.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp]
    x(:,2)=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    y=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,1.5_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp]
    do i=1,size(links)
        fit=glm_poisson_fit_regularized(y,x,add_intercept=.true.,link=trim(links(i)), &
            alpha_vector=[0.0_dp,.08_dp,.2_dp],l1_wt=.8_dp,freq_weights=freq,refit=.true.)
        if (fit%status/=0) error stop trim(fit%message)
        print *, 'Link:',trim(links(i))
        print *, 'Penalized coefficients:',fit%regularization%penalized_params
        print *, 'Selected-model coefficients:',fit%params
        print *, 'Refit standard errors:',fit%bse
        print *, 'Penalized KKT error:',fit%regularization%kkt_inf_norm
    end do
end program glm_poisson_links_regularized_example
