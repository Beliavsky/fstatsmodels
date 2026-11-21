! SPDX-License-Identifier: MIT
! Frozen CumIncidenceRight references from Python statsmodels 0.14.6.
program test_cumincidence
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels_duration, only : cumincidence_right, cumincidence_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: time(n), weights(n), x1, x2, offset, t,u,v,te,tc
    real(dp), allocatable :: p(:,:)
    integer :: cause(n), event, group, i
    type(cumincidence_results) :: fit, weighted, bad

    do i=1,n
        t=real(i,dp)
        x1=0.7_dp*sin(0.137_dp*t)+0.35_dp*cos(0.21_dp*t)
        x2=cos(0.087_dp*t)+0.2_dp*sin(0.27_dp*t)
        group=mod(i,2)
        offset=0.1_dp*sin(0.13_dp*t)
        u=modulo(0.6180339887498949_dp*t+0.171_dp,1.0_dp)
        v=modulo(0.4142135623730951_dp*t+0.293_dp,1.0_dp)
        te=-log(u)/exp(0.65_dp*x1-0.4_dp*x2+0.15_dp*real(group,dp))
        tc=-log(v)/0.48_dp
        event=0
        if (te<=tc) event=1
        time(i)=0.2_dp+real(nint(10.0_dp*min(te,tc)),dp)*0.1_dp
        cause(i)=event*(1+group)
        weights(i)=1.0_dp+real(mod(i-1,4),dp)/4.0_dp
    end do
    fit=cumincidence_right(time,cause)
    if (fit%status/=0) error stop 'Competing risks failed'
    if (fit%n_causes/=2 .or. size(fit%times)/=29) error stop 'Competing-risk shape'
    call check_vector('cause1',fit%cinc(1:8,1), &
        [0.025_dp,0.05924242424242424_dp,0.10880382775119618_dp,0.1421508751612674_dp, &
         0.18195560476820954_dp,0.21855571631357584_dp,0.2296403215244582_dp, &
         0.23544343837015544_dp],2.0e-12_dp)
    call check_vector('cause2',fit%cinc(1:8,2), &
        [0.03333333333333333_dp,0.08469696969696969_dp,0.1432695374800638_dp, &
         0.18614431272158394_dp,0.20107108632418724_dp,0.22721402314230602_dp, &
         0.27709474659127664_dp,0.29450409712836834_dp],2.0e-12_dp)
    call check_vector('SE cause1',fit%cinc_se(1:4,1), &
        [0.010077822185373187_dp,0.015361299353790677_dp,0.020572251622389168_dp, &
         0.023342107533524364_dp],1.0e-10_dp)
    call check_vector('SE cause2',fit%cinc_se(1:4,2), &
        [0.011587029785896784_dp,0.018125466747110908_dp,0.02312482113629032_dp, &
         0.026006905300307213_dp],1.0e-10_dp)
    if (.not. ieee_is_nan(fit%cinc_se(29,1))) error stop 'Expected terminal SE undefined'
    do i=1,size(fit%times)
        if (abs(sum(fit%cinc(i,:))+fit%survival(i)-1.0_dp)>1.0e-12_dp) &
            error stop 'Competing-risk probability mass conservation'
    end do
    p=fit%predict([0.0_dp,0.2_dp,0.25_dp,0.5_dp,100.0_dp])
    if (any(p(1,:)/=0.0_dp)) error stop 'Nonzero incidence before first event'
    call check_vector('CIF prediction',p(2,:),fit%cinc(1,:),1.0e-12_dp)
    call check_vector('CIF prediction last',p(5,:),fit%cinc(size(fit%times),:),1.0e-12_dp)
    weighted=cumincidence_right(time,cause,freq_weights=weights)
    if (weighted%status/=0 .or. allocated(weighted%cinc_se)) error stop 'Weighted CIF failed'
    call check_vector('weighted cause1',weighted%cinc(1:5,1), &
        [0.02878787878787879_dp,0.06611319809666917_dp,0.11605359090223452_dp, &
         0.15160373584070225_dp,0.1951101766317402_dp],2.0e-12_dp)
    call check_vector('weighted cause2',weighted%cinc(1:5,2), &
        [0.030303030303030304_dp,0.08162534435261709_dp,0.13565921197831077_dp, &
         0.16860812679932963_dp,0.1794847369970891_dp],2.0e-12_dp)
    bad=cumincidence_right(time, -1*abs(cause))
    if (bad%status==0) error stop 'Invalid cause accepted'
    bad=cumincidence_right(time,cause,freq_weights=weights(1:n-1))
    if (bad%status==0) error stop 'Invalid weight count accepted'
    bad=cumincidence_right(time,0*cause)
    if (bad%status/=0 .or. bad%n_causes/=0) error stop 'All censored competing risks'
    print *, 'test_cumincidence: PASS'
contains
    subroutine check_vector(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label !! field checked
        real(dp), intent(in) :: actual(:) !! Fortran result
        real(dp), intent(in) :: expected(:) !! frozen Python result
        real(dp), intent(in) :: tolerance !! absolute/relative tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'CIF vector size mismatch'
        do j=1,size(actual)
            if (.not. ieee_is_finite(actual(j))) error stop 'CIF nonfinite reference value'
            if (abs(actual(j)-expected(j))>tolerance*max(1.0_dp,abs(expected(j)))) then
                print *, label, j, actual(j),expected(j)
                error stop 'CIF reference mismatch'
            end if
        end do
    end subroutine check_vector
end program test_cumincidence
