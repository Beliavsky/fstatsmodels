! SPDX-License-Identifier: MIT
program gee_constrained_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_fit_constrained, gee_constrained_results, gee_qic_results
    implicit none
    integer, parameter :: dp=real64,n=60
    real(dp) :: x(n,3),y(n),r(1,3),q(1)
    integer :: group(n),i
    type(gee_constrained_results) :: fit
    type(gee_qic_results) :: criteria
    do i=1,n
        group(i)=(i-1)/5+1
        x(i,:)=[1.0_dp,sin(real(i,dp)),cos(real(2*i,dp))]
        y(i)=1.0_dp+0.5_dp*sum(x(i,2:))+0.2_dp*sin(real(group(i),dp))+0.1_dp*cos(real(7*i,dp))
    end do
    ! The two slopes are constrained to be equal.
    r(1,:)=[0.0_dp,1.0_dp,-1.0_dp]
    q=0.0_dp
    fit=gee_fit_constrained(y,x,group,r,q,cov_struct='exchangeable',cov_type='bias_reduced')
    if (fit%status/=0) error stop fit%message
    print *, 'Coefficients:',fit%params
    print *, 'Standard errors:',fit%bse
    print *, 'Restriction error:',fit%constraint_error
    if (fit%restriction_test%status==0) then
        print *, 'Score test:',fit%restriction_test%statistic,fit%restriction_test%pvalue
    end if
    criteria=fit%qic(y,x,scale=1.0_dp)
    if (criteria%status==0) print *, 'QIC, QICu:',criteria%qic,criteria%qicu
end program
