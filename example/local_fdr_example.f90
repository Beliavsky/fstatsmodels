! SPDX-License-Identifier: MIT
program local_fdr_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : local_fdr, local_fdr_results, &
        empirical_null_fit, empirical_null_pdf, empirical_null_results
    implicit none
    integer :: i
    real(dp) :: z(200)
    type(local_fdr_results) :: fit
    type(empirical_null_results) :: null_fit

    do i=1,size(z)
        z(i)=0.9_dp*sin(0.23_dp*real(i,dp))+0.55_dp*cos(0.51_dp*real(i,dp))
        if (mod(i,17)==0) z(i)=z(i)+2.5_dp
    end do
    fit=local_fdr(z,deg=5,nbins=32,alpha=0.02_dp)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'local_fdr fit failed'
    end if
    print '(a,3f12.6)', 'Standard-null local FDR (first three): ',fit%fdr(:3)
    null_fit=empirical_null_fit(z)
    if (null_fit%status/=0) then
        print *, trim(null_fit%message)
        error stop 'Empirical Gaussian null fit failed'
    end if
    fit=local_fdr(z,deg=5,nbins=32,alpha=0.02_dp, &
        null_proportion=null_fit%null_proportion,null_pdf=empirical_null_pdf(z,null_fit))
    if (fit%status/=0) error stop 'Empirical-null local FDR fit failed'
    print '(a,2f12.6)', 'Empirical null (mean, sd): ',null_fit%mean,null_fit%sd
    print '(a,3f12.6)', 'Empirical-null local FDR: ',fit%fdr(:3)
end program local_fdr_example
