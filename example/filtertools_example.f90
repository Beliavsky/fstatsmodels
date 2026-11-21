! SPDX-License-Identifier: MIT
program filtertools_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : recursive_filter, convolution_filter, miso_lfilter, miso_lfilter_result
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(5), inputs(5,2), ma(2,2), ar(2)
    real(dp), allocatable :: rec(:),conv(:),filtered(:),combined(:)
    integer :: status
    x=[1.0_dp,-0.5_dp,0.3_dp,1.2_dp,-0.7_dp]
    rec=recursive_filter(x,[0.5_dp,-0.1_dp],status=status)
    if (status/=0) error stop 'recursive_filter example failed'
    conv=convolution_filter(x,[0.3_dp,0.4_dp,0.3_dp],nsides=2,status=status)
    if (status/=0) error stop 'convolution_filter example failed'
    inputs(:,1)=x
    inputs(:,2)=2.0_dp*x
    ma(:,1)=[0.4_dp,0.2_dp]
    ma(:,2)=[0.3_dp,-0.1_dp]
    ar=[1.0_dp,-0.2_dp]
    filtered=miso_lfilter(ar,ma,inputs,inp=combined,status=status)
    if (status/=0) error stop 'miso_lfilter example failed'
    print '(a,5f11.5)','recursive: ',rec
    print '(a,5f11.5)','convolution: ',conv
    print '(a,5f11.5)','MISO input: ',combined
    print '(a,5f11.5)','MISO output: ',filtered
end program filtertools_example
