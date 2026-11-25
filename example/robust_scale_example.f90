! SPDX-License-Identifier: MIT
program robust_scale_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : robust_mad, robust_iqr, qn_scale, &
        huber_proposal2, huber_scale_fit, robust_scale_results
    implicit none
    real(dp), parameter :: data(*) = [2.2_dp,2.2_dp,2.4_dp,2.4_dp,2.5_dp,2.7_dp,2.8_dp,2.9_dp, &
        3.03_dp,3.03_dp,3.1_dp,3.37_dp,3.4_dp,3.4_dp,3.4_dp,3.5_dp,3.6_dp,3.7_dp, &
        3.7_dp,3.7_dp,3.7_dp,3.77_dp,5.28_dp,28.95_dp]
    type(robust_scale_results) :: huber, residual_scale
    huber=huber_proposal2(data)
    if (huber%status/=0) error stop 'Huber Proposal 2 failed'
    residual_scale=huber_scale_fit(data-real(sum(data),dp)/real(size(data),dp),size(data)-1)
    if (residual_scale%status/=0) error stop 'Huber residual scale failed'
    print '(a,es16.8)','MAD scale: ',robust_mad(data)
    print '(a,es16.8)','IQR scale: ',robust_iqr(data)
    print '(a,es16.8)','Qn scale: ',qn_scale(data)
    print '(a,2es16.8)','Huber location and scale: ',huber%location,huber%scale
    print '(a,es16.8)','Huber residual scale: ',residual_scale%scale
end program robust_scale_example
