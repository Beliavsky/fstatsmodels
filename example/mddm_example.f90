program mddm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mddm_fit, mddm_results, mdd_statistics_fast, mdd_results, mdd_success
    use statsmodels_dist_dependence, only : mdd_screen, mdd_screen_results
    implicit none
    integer, parameter :: dp=real64, n=201
    real(dp) :: x(n,3), y(n,2), t, nonlinear(n)
    type(mddm_results) :: fit
    type(mdd_results) :: stat
    type(mdd_screen_results) :: screened
    integer :: i
    do i=1,n
        t=real(i-101,dp)/100.0_dp
        x(i,:)=[t,cos(20.0_dp*t),sin(17.0_dp*t)]
        nonlinear(i)=t*t
    end do
    y(:,1)=nonlinear
    y(:,2)=2.0_dp*nonlinear
    fit=mddm_fit(x(:,1),y,n_components=1)
    if (fit%status /= mdd_success) error stop 'MDDM failed'
    stat=mdd_statistics_fast(x(:,1),y(:,1))
    if (stat%status /= mdd_success) error stop 'Fast MDD failed'
    screened=mdd_screen(x,y(:,1),top=2)
    if (screened%status /= mdd_success) error stop 'Screening failed'
    print '(a,2f13.8)', 'MDDM eigenvalues: ',fit%eigenvalues
    print '(a,i0)', 'Numerical rank: ',fit%rank
    print '(a,2f13.8)', 'First response loading: ',fit%loadings(:,1)
    print '(a,f13.8)', 'Fast squared MDD: ',stat%mdd2
    print '(a,3f13.8)', 'Marginal squared MDC scores: ',screened%scores
    print '(a,2i4)', 'Top predictor indices: ',screened%selected
    if (fit%rank /= 1 .or. screened%selected(1) /= 1) error stop 'Unexpected example result'
end program mddm_example
