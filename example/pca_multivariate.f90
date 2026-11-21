! SPDX-License-Identifier: MIT
program pca_multivariate
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : pca_fit, pca_results
    implicit none
    integer, parameter :: dp=real64, n=150, p=5
    real(dp) :: x(n,p), missing(n,p), w(p),t1,t2
    type(pca_results) :: ordinary, weighted, imputed
    integer :: i
    w=[0.7_dp,1.5_dp,0.5_dp,1.1_dp,2.0_dp]
    do i=1,n
        t1=sin(0.12_dp*real(i,dp))+0.2_dp*sin(0.47_dp*real(i,dp))
        t2=cos(0.09_dp*real(i,dp))+0.3_dp*cos(0.22_dp*real(i,dp))
        x(i,1)=1.2_dp+1.5_dp*t1+0.1_dp*t2
        x(i,2)=3.1_dp-0.3_dp*t1+1.7_dp*t2
        x(i,3)=-1.1_dp+0.8_dp*t1-0.6_dp*t2+0.05_dp*cos(0.66_dp*real(i,dp))
        x(i,4)=0.7_dp+1.2_dp*t1+0.5_dp*t2+0.1_dp*sin(0.71_dp*real(i,dp))
        x(i,5)=1.0_dp-0.6_dp*t1+0.9_dp*t2+0.11_dp*cos(0.3_dp*real(i,dp))
    end do
    ordinary=pca_fit(x,ncomp=2)
    if (ordinary%status/=0) error stop 'Unweighted PCA failed'
    weighted=pca_fit(x,ncomp=2,standardize=.false.,weights=w)
    if (weighted%status/=0) error stop 'Weighted PCA failed'
    missing=x
    missing(20,2)=ieee_value(0.0_dp,ieee_quiet_nan)
    missing(66,4)=ieee_value(0.0_dp,ieee_quiet_nan)
    imputed=pca_fit(missing,ncomp=2,missing='fill-em',max_em_iter=400,tol_em=1.0e-8_dp)
    if (imputed%status/=0) then
        print *, trim(imputed%message)
        error stop 'EM PCA failed'
    end if
    print *, 'Ordinary PCA eigenvalues: ',ordinary%eigenvalues
    print *, 'Explained variance fractions: ',ordinary%explained_variance_ratio
    print *, 'R-squared (0,1,2 components): ',ordinary%rsquare
    print *, 'Weighted PCA eigenvalues: ',weighted%eigenvalues
    print *, 'Imputed values: ',imputed%adjusted_data(20,2),imputed%adjusted_data(66,4)
    print *, 'EM iterations: ',imputed%em_iterations
    print *, 'Reconstruction first row: ',ordinary%projection(1,:)
end program pca_multivariate
