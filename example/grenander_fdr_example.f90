! SPDX-License-Identifier: MIT
program grenander_fdr_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : local_fdr_correction, local_fdr_correction_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: pvals(*) = [0.40_dp,0.012_dp,0.09_dp,0.55_dp, &
        0.003_dp,0.09_dp,0.85_dp,0.021_dp,0.75_dp]
    type(local_fdr_correction_results) :: result
    integer :: i
    result=local_fdr_correction(pvals,null_proportion=0.8_dp)
    if (result%status/=0) then
        print *,trim(result%message)
        error stop 'Grenander local FDR failed'
    end if
    print '(a,i0)', 'Number of Grenander blocks: ',result%n_blocks
    print '(a)', 'Input p-value, estimated tail FDR, estimated local FDR:'
    do i=1,size(pvals)
        print '(3f13.7)',pvals(i),result%fdr(i),result%lfdr(i)
    end do
end program grenander_fdr_example
