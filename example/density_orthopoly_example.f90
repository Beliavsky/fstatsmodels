program density_orthopoly_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : density_orthopoly_results, density_orthopoly_selection, &
        density_orthopoly_fit, density_orthopoly_select
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(16), q(7)
    real(dp), allocatable :: pdf(:)
    type(density_orthopoly_results) :: fit
    type(density_orthopoly_selection) :: sel
    integer :: i,status

    x=[-1.1_dp,-1.0_dp,-0.9_dp,-0.8_dp,-0.75_dp,-0.6_dp,-0.5_dp,-0.3_dp, &
        0.5_dp,0.6_dp,0.75_dp,0.9_dp,1.0_dp,1.05_dp,1.2_dp,1.3_dp]
    q=[(real(i-4,dp)*0.5_dp,i=1,7)]
    fit=density_orthopoly_fit(x,order=9,basis='legendre',limits=[-2.0_dp,2.0_dp],nonnegative=.true.)
    if (fit%status/=0) error stop 'Fixed density fit failed'
    print '(a,f12.8)', 'Fixed-order density integral: ',fit%integral
    sel=density_orthopoly_select(x,max_order=20,basis='fourier', &
        limits=[-2.0_dp,2.0_dp],nonnegative=.true.)
    if (sel%status/=0) error stop 'Automatic selection failed'
    call sel%fit%evaluate(q,pdf,status)
    if (status/=0) error stop 'Evaluation failed'
    print '(a,i0)', 'Selected order: ',sel%best_order
    print '(a,f12.8)', 'Least-squares CV score: ',sel%fit%lscv
    print '(a)', '       x         density'
    do i=1,size(q)
        print '(2f14.7)',q(i),pdf(i)
    end do
end program density_orthopoly_example
