program test_sarimax_extra
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: sarimax_mle, sarimax_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: y(n), e(n), u(n), z(n), t
    type(sarimax_results) :: res
    integer :: i
    e=0.0_dp; u=0.0_dp; y=0.0_dp
    do i=1,n
        t=real(i,dp)
        e(i)=sin(1.91_dp*t*t)+0.55_dp*cos(0.357_dp*t*t)+0.23_dp*sin(2.35_dp*t)
    end do
    u=0.0_dp
    do i=1,n
        u(i)=e(i)
        if (i>1) u(i)=u(i)+0.4_dp*u(i-1)+0.25_dp*e(i-1)
        if (i>4) u(i)=u(i)+0.3_dp*u(i-4)+0.3_dp*e(i-4)
        if (i>5) u(i)=u(i)-0.12_dp*u(i-5)+0.075_dp*e(i-5)
    end do
    res=sarimax_mle(u,[1,0,1],[1,0,1,4],include_intercept=.false.,max_iter=240)
    print '(a,i0,a,a)', 'combined status=',res%status,': ',trim(res%message)
    if (res%status/=0) error stop 'combined SARMA failed'
    call check_array(res%params,[0.47219252_dp,0.19192871_dp,0.44667636_dp,0.17336276_dp], &
                     2.0e-3_dp,'combined parameters')
    call check_scalar(res%llf,-289.6679201667_dp,2.0e-3_dp,'combined log likelihood')
    print '(a,*(f15.8,1x))','combined params: ',res%params
    print '(a,f15.8)', 'combined llf: ',res%llf
    print '(a,*(f13.7,1x))','combined forecast: ',res%forecast(5)
    print '(a,*(f13.7,1x))','combined variance: ',res%forecast_variance(5)
    call check_array(res%forecast(5),[-2.11645484_dp,-1.29072797_dp,-1.06835654_dp, &
        -1.45358393_dp,-1.11978186_dp],2.0e-3_dp,'combined forecast')
    call check_array(res%forecast_variance(5),[0.64863620_dp,0.93472174_dp,0.99850903_dp, &
        1.01273141_dp,1.32151098_dp],2.0e-3_dp,'combined forecast variance')
    u=0.0_dp; z=0.0_dp
    do i=1,n
        z(i)=e(i)
        if (i>1) z(i)=z(i)+0.55_dp*z(i-1)
        u(i)=z(i)
        if (i>1) u(i)=u(i)+u(i-1)
        if (i>4) u(i)=u(i)+u(i-4)
        if (i>5) u(i)=u(i)-u(i-5)
    end do
    res=sarimax_mle(u,[1,1,0],[0,1,0,4],include_intercept=.false.,max_iter=240)
    print '(a,i0,a,a)', 'double difference status=',res%status,': ',trim(res%message)
    if (res%status/=0) error stop 'combined differencing SARIMA failed'
    call check_array(res%params,[0.57603210_dp],2.0e-3_dp,'double difference AR parameter')
    call check_scalar(res%llf,-282.9460184121_dp,2.0e-3_dp,'double difference log likelihood')
    print '(a,*(f15.8,1x))','double difference params: ',res%params
    print '(a,f15.8)', 'double difference llf: ',res%llf
    print '(a,*(f13.7,1x))','double difference forecast: ',res%forecast(5)
    print '(a,*(f13.7,1x))','double difference variance: ',res%forecast_variance(5)
    call check_array(res%forecast(5),[-540.73473146_dp,-547.07730140_dp,-556.46545420_dp, &
        -565.11920914_dp,-574.38116319_dp],2.0e-3_dp,'double difference forecast')
    call check_array(res%forecast_variance(5),[0.64949629_dp,2.26276531_dp,4.62684924_dp, &
        7.48834617_dp,14.17698474_dp],3.0e-3_dp,'double difference variance')
    print '(a)','test_sarimax_extra PASSED'
contains
    subroutine check_scalar(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual       !! model result
        real(dp), intent(in) :: expected     !! reference statsmodels value
        real(dp), intent(in) :: tolerance    !! permitted absolute error
        character(len=*), intent(in) :: description !! test label
        if (abs(actual-expected)>tolerance) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference scalar mismatch'
        end if
    end subroutine check_scalar
    subroutine check_array(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual(:)     !! observed values
        real(dp), intent(in) :: expected(:)   !! reference values
        real(dp), intent(in) :: tolerance     !! absolute tolerance
        character(len=*), intent(in) :: description !! test label
        if (size(actual)/=size(expected)) error stop 'reference shape mismatch'
        if (any(abs(actual-expected)>tolerance)) then
            print *,trim(description),' expected ',expected,' got ',actual
            error stop 'reference array mismatch'
        end if
    end subroutine check_array
end program test_sarimax_extra
