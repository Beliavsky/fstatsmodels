! SPDX-License-Identifier: MIT
! Example using the public statsmodels namespace.
program multitest_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : multipletests, fdrcorrection_twostage, multitest_results
    implicit none
    integer, parameter :: dp=real64
    type(multitest_results) :: fit
    real(dp) :: p(7)
    integer :: i

    p=[0.001_dp,0.030_dp,0.090_dp,0.004_dp,0.049_dp,0.800_dp,0.021_dp]
    fit=multipletests(p,alpha=0.05_dp,method='holm')
    if (fit%status/=0) error stop 'Holm multiple-testing adjustment failed'
    print '(A)', 'Holm adjusted p-values (original input order):'
    do i=1,size(p)
        print '(I2,A,F8.4,A,F8.4,A,L1)', i,': raw=',p(i),' adjusted=',fit%pvalues_corrected(i), &
            ' reject=',fit%reject(i)
    end do
    fit=multipletests(p,alpha=0.05_dp,method='fdr_bh')
    if (fit%status/=0) error stop 'Benjamini-Hochberg FDR adjustment failed'
    print '(A,I0)', 'BH rejected count: ',count(fit%reject)
    fit=fdrcorrection_twostage(p,alpha=0.05_dp,method='bky',maxiter=-1)
    if (fit%status/=0) error stop 'Two-stage BKY adjustment failed'
    print '(A,I0,A,I0)', 'BKY rejected count: ',count(fit%reject), ' estimated true-null count: ',fit%m0
end program multitest_example
