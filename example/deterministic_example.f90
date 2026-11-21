! SPDX-License-Identifier: MIT
program deterministic_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : deterministic_process, deterministic_process_model, &
        deterministic_terms_result, fourier_terms
    implicit none
    type(deterministic_process_model) :: process
    type(deterministic_terms_result) :: history, forecast, harmonics
    integer :: j

    ! Intercept + linear trend + 3 seasonal indicators for a period-4 cycle.
    process=deterministic_process(24,period=4.0_real64,constant=.true., &
                                  order=1,seasonal=.true.)
    if (process%status/=0) error stop 'Cannot construct seasonal process'
    history=process%in_sample()
    forecast=process%out_of_sample(4)
    if (history%status/=0 .or. forecast%status/=0) error stop 'Process failed'
    print '(a,i0,a,i0)', 'History: ',size(history%values,1),' observations, ',size(history%values,2)
    print '(a)', 'Future trend and seasonal indicators:'
    do j=1,size(forecast%values,1)
        print '(*(f9.3,1x))', forecast%values(j,:)
    end do

    ! A Fourier approximation for a fractional seasonal period.
    harmonics=fourier_terms(24,12.5_real64,3)
    if (harmonics%status/=0) error stop 'Fourier generation failed'
    print '(a,*(a,1x))', 'Fourier columns:',(trim(harmonics%names(j)),j=1,size(harmonics%names))
    print '(a,*(f9.4,1x))', 'First Fourier row:',harmonics%values(1,:)
end program deterministic_example
