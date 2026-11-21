! SPDX-License-Identifier: MIT
! Identification, structural impulses and forecast-error variance decomposition.
program svar_identification
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : svar_fit, svar_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(180,2),a(2,2),b(2,2), shock1,shock2
    real(dp), allocatable :: responses(:,:,:),shares(:,:,:),forecast(:,:)
    logical :: a_free(2,2),b_free(2,2)
    type(svar_results) :: fit
    integer :: t

    y=0.0_dp
    do t=2,size(y,1)
        shock1=sin(0.77_dp*real(t,dp))+0.45_dp*cos(1.23_dp*real(t,dp))
        shock2=cos(0.43_dp*real(t,dp))-0.35_dp*sin(1.67_dp*real(t,dp))
        y(t,1)=0.12_dp+0.42_dp*y(t-1,1)+0.10_dp*y(t-1,2)+shock1
        y(t,2)=-0.07_dp-0.16_dp*y(t-1,1)+0.36_dp*y(t-1,2)+0.55_dp*shock1+shock2
    end do
    a=0.0_dp
    b=0.0_dp
    a(1,1)=1.0_dp
    a(2,2)=1.0_dp
    b(1,1)=1.0_dp
    b(2,2)=1.0_dp
    a_free=.false.
    b_free=.false.
    a_free(2,1)=.true.
    b_free(1,1)=.true.
    b_free(2,2)=.true.
    fit=svar_fit(y,1,A=a,B=b,A_free=a_free,B_free=b_free)
    if (fit%status/=0) then
        print '(a,a)', 'SVAR identification failed: ',trim(fit%message)
        error stop 1
    end if
    responses=fit%irf(6)
    shares=fit%fevd(6)
    forecast=fit%forecast(3)
    print '(a,f10.5)','Structural Gaussian log-likelihood: ',fit%structural_llf
    print '(a,f10.5)','Contemporaneous A(2,1): ',fit%A(2,1)
    print '(a,2f10.5)','Structural shock standard deviations B(1,1), B(2,2): ', &
        fit%B(1,1),fit%B(2,2)
    print '(a,f10.5)','Effect on series 2 of shock 1 after one period: ',responses(2,1,2)
    print '(a,f10.5)','Series 2 variance share from shock 1 at horizon 6: ',shares(2,6,1)
    print '(a,2f10.5)','Forecast of both series at horizon 3: ',forecast(3,:)
end program svar_identification
