! SPDX-License-Identifier: MIT
! Pool independent treatment-control event proportions via meta-analysis.
program meta_analysis_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : effectsize_2proportions, combine_effects, &
        meta_effects, meta_analysis_results
    implicit none
    integer, parameter :: dp=real64
    type(meta_effects) :: studies
    type(meta_analysis_results) :: fit
    integer :: i
    studies = effectsize_2proportions( &
        [12.0_dp,20.0_dp, 4.0_dp,25.0_dp, 6.0_dp], &
        [55.0_dp,60.0_dp,40.0_dp,80.0_dp,65.0_dp], &
        [22.0_dp,11.0_dp,10.0_dp,17.0_dp,19.0_dp], &
        [58.0_dp,59.0_dp,42.0_dp,82.0_dp,67.0_dp], &
        statistic='odds-ratio',zero_correction=0.5_dp)
    if (studies%status/=0) error stop 'Cannot compute log-odds effect sizes'
    fit = combine_effects(studies%effect,studies%variance,method_re='pm',use_t=.true.)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Cannot pool studies'
    end if
    print '(A,I0)', 'Studies: ', fit%k
    print '(A,F10.5,A,F10.5)', 'Fixed pooled log-OR: ',fit%mean_effect_fe, &
        '   Random pooled log-OR: ',fit%mean_effect_re
    print '(A,F12.6,A,F12.6)', 'Paule-Mandel tau^2: ', fit%tau2, &
        '   Cochran Q: ',fit%q
    print '(A,F10.5,A,F10.5)', 'Random 95% t CI: ',fit%ci_re(1),' to ',fit%ci_re(2)
    print '(A,F10.5,A,F10.5)', 'HKSJ-adjusted CI: ',fit%ci_hksj_re(1),' to ',fit%ci_hksj_re(2)
    print '(A)', 'Normalized random-effects study weights:'
    do i=1,fit%k
        print '(I3,A,F9.5)', i,': ',fit%weights_rel_re(i)
    end do
end program meta_analysis_example
