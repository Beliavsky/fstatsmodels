! SPDX-License-Identifier: MIT
! Factor analysis using synthetic correlated observations. No external data.
program factor_analysis
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: factor_fit, factor_results
    implicit none
    type(factor_results) :: pa,ml
    real(dp) :: x(360,6),f1,f2,t
    real(dp), allocatable :: scores(:,:),reconstructed(:,:)
    integer :: i,j
    do i=1,size(x,1)
        t=real(i,dp)
        f1=sin(0.075_dp*t)+0.6_dp*cos(0.014_dp*t)
        f2=cos(0.052_dp*t)-0.3_dp*sin(0.021_dp*t)
        x(i,1)=0.87_dp*f1+0.2_dp*sin(0.23_dp*t)
        x(i,2)=0.72_dp*f1+0.28_dp*cos(0.31_dp*t)
        x(i,3)=0.81_dp*f2+0.32_dp*sin(0.33_dp*t)
        x(i,4)=0.68_dp*f2+0.3_dp*cos(0.39_dp*t)
        x(i,5)=0.50_dp*f1+0.42_dp*f2+0.31_dp*sin(0.29_dp*t)
        x(i,6)=0.29_dp*f1+0.61_dp*f2+0.35_dp*cos(0.41_dp*t)
    end do
    pa=factor_fit(x,2,method='pa',tol=1.0e-9_dp,max_iter=700)
    ml=factor_fit(x,2,method='ml',tol=1.0e-8_dp,max_iter=1800)
    if (pa%status/=0 .or. ml%status/=0) then
        print *, 'Factor fit failed: ',trim(pa%message),' / ',trim(ml%message)
        error stop 1
    end if
    print *, 'Principal-axis uniquenesses:'
    print '(6f10.5)',pa%uniqueness
    print *, 'Maximum-likelihood uniquenesses:'
    print '(6f10.5)',ml%uniqueness
    print *, 'ML objective:',ml%objective
    call pa%rotate('varimax')
    print *, 'Varimax factor loadings (variables in rows):'
    do j=1,size(pa%loadings,1)
        print '(2f12.6)',pa%loadings(j,:)
    end do
    scores=pa%factor_scores(x,method='regression')
    reconstructed=pa%implied_corr()
    print *, 'Number of observations and factors:',size(scores,1),size(scores,2)
    print *, 'Maximum diagonal reconstruction error:',maxval(abs(diag(reconstructed)-1.0_dp))
contains
    function diag(a) result(d)
        real(dp), intent(in) :: a(:,:)    !! square matrix
        real(dp) :: d(size(a,1))
        integer :: j
        do j=1,size(d)
            d(j)=a(j,j)
        end do
    end function diag
end program factor_analysis
