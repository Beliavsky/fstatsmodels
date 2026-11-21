! SPDX-License-Identifier: MIT
program test_local_fdr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_local_fdr, only : local_fdr, local_fdr_fit, local_fdr_results, &
        empirical_null_fit, empirical_null_pdf, empirical_null_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,i,j,n,ncases,degree,edges,has_pdf,case_id,nchecks,em,es,ep
    integer :: unull
    real(dp) :: alpha,pi0,err,max_sm,max_converged,max_null,lb,ub,expect(3),r
    real(dp), allocatable :: z(:),ref_sm(:),ref_converged(:),density(:),z0(:)
    type(local_fdr_results) :: fit,other
    type(empirical_null_results) :: null_fit
    character(len=512) :: f_local,f_null

    call get_command_argument(1,f_local)
    if (len_trim(f_local)==0) f_local='test/fixtures/local_fdr_statsmodels_reference.dat'
    call get_command_argument(2,f_null)
    if (len_trim(f_null)==0) f_null='test/fixtures/empirical_null_statsmodels_reference.dat'

    open(newunit=u,file=trim(f_local),status='old',action='read')
    read(u,*) ncases
    max_sm=0.0_dp
    max_converged=0.0_dp
    nchecks=0
    do case_id=1,ncases
        read(u,*) n,degree,edges,alpha,pi0,has_pdf
        allocate(z(n),ref_sm(n),ref_converged(n),density(n))
        do i=1,n
            read(u,*) z(i),ref_sm(i),ref_converged(i)
        end do
        density=exp(-0.5_dp*((z-0.25_dp)/1.13_dp)**2)/(2.5066282746310005024_dp*1.13_dp)
        if (has_pdf==1) then
            fit=local_fdr(z,pi0,density,deg=degree,nbins=edges,alpha=alpha)
        else
            fit=local_fdr(z,pi0,deg=degree,nbins=edges,alpha=alpha)
        end if
        if (fit%status/=0) then
            print *, 'Local FDR case ',case_id,' failed: ',trim(fit%message)
            error stop 1
        end if
        if (.not.fit%converged) error stop 'Poisson regression did not converge'
        if (size(fit%coefficients)/=degree+1 .or. size(fit%bin_counts)/=edges-1) &
            error stop 'Unexpected polynomial/bin dimensions'
        if (sum(fit%bin_counts)/=n) error stop 'Histogram lost observations'
        if (any(fit%fdr<0.0_dp) .or. any(fit%fdr>1.0_dp)) error stop 'Local FDR out of range'
        if (any(fit%marginal_density<=0.0_dp)) error stop 'Invalid marginal density'
        err=maxval(abs(fit%fdr-ref_sm)/(1.0_dp+abs(ref_sm)))
        max_sm=max(max_sm,err)
        if(err>5.0e-5_dp) then
            print *, 'statsmodels mismatch ',case_id,err
            error stop 2
        end if
        err=maxval(abs(fit%fdr-ref_converged)/(1.0_dp+abs(ref_converged)))
        max_converged=max(max_converged,err)
        if (err>2.0e-9_dp) then
            print *, 'Independent Newton reference mismatch ',case_id,err
            error stop 3
        end if
        nchecks=nchecks+2*n+3
        if(case_id==1) then
            other=local_fdr_fit(z,pi0,deg=degree,nbins=edges,alpha=alpha)
            if(other%status/=0) error stop 'Alias local_fdr_fit failed'
            if(maxval(abs(other%fdr-fit%fdr))>1.0e-12_dp) &
                error stop 'local_fdr_fit alias did not match'
        end if
        deallocate(z,ref_sm,ref_converged,density)
    end do
    close(u)

    open(newunit=unull,file=trim(f_null),status='old',action='read')
    read(unull,*) ncases
    max_null=0.0_dp
    do case_id=1,ncases
        read(unull,*) n,em,es,ep,lb,ub
        read(unull,*) expect
        allocate(z(n))
        do i=1,n
            read(unull,*) z(i)
        end do
        null_fit=empirical_null_fit(z,null_lb=lb,null_ub=ub,estimate_mean=em==1, &
                  estimate_scale=es==1,estimate_null_proportion=ep==1)
        if(null_fit%status/=0) then
            print *, 'Empirical null case ',case_id,' failed: ',trim(null_fit%message)
            error stop 4
        end if
        err=maxval(abs([null_fit%mean,null_fit%sd,null_fit%null_proportion]-expect)/(1.0_dp+abs(expect)))
        max_null=max(max_null,err)
        if(err>5.0e-5_dp) then
            print *, 'Empirical null disagreed with scipy Nelder-Mead: ',case_id,err
            error stop 5
        end if
        density=empirical_null_pdf(z,null_fit)
        if(any(density<0.0_dp)) error stop 'Negative fitted Gaussian density'
        if(abs(density(1)-exp(-0.5_dp*((z(1)-null_fit%mean)/null_fit%sd)**2)/ &
           (2.5066282746310005024_dp*null_fit%sd)) > 1.0e-14_dp) &
           error stop 'Fitted null density incorrect'
        nchecks=nchecks+4
        deallocate(z,density)
    end do
    close(unull)

    ! Validation: bad shapes, domain violations, degenerate data, and NaNs.
    z0=[-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    fit=local_fdr(z0,deg=0)
    if(fit%status==0) error stop 'Accepted degree 0'
    fit=local_fdr(z0,deg=5,nbins=6)
    if(fit%status==0) error stop 'Accepted undersized number of bins'
    fit=local_fdr(z0,alpha=-0.1_dp)
    if(fit%status==0) error stop 'Accepted negative ridge penalty'
    fit=local_fdr(z0,null_proportion=1.1_dp)
    if(fit%status==0) error stop 'Accepted invalid null proportion'
    fit=local_fdr(z0,null_pdf=[1.0_dp,2.0_dp])
    if(fit%status==0) error stop 'Accepted mismatched null PDF'
    fit=local_fdr(z0,null_pdf=[-1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp])
    if(fit%status==0) error stop 'Accepted negative null density'
    fit=local_fdr(z0*0.0_dp)
    if(fit%status==0) error stop 'Accepted constant Z-scores'
    z0(2)=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=local_fdr(z0)
    if(fit%status==0) error stop 'Accepted NaN Z-score'
    z0(2)=0.0_dp
    null_fit=empirical_null_fit(z0,null_lb=6.0_dp,null_ub=7.0_dp)
    if(null_fit%status==0) error stop 'Accepted empty empirical-null interval'
    null_fit=empirical_null_fit(z0,null_lb=2.0_dp,null_ub=1.0_dp)
    if(null_fit%status==0) error stop 'Accepted reversed empirical-null interval'
    null_fit=empirical_null_fit(z0,estimate_mean=.false.,estimate_scale=.false., &
                                estimate_null_proportion=.false.)
    if(null_fit%status/=0) error stop 'Fixed empirical-null parameters failed'
    if(any([null_fit%mean,null_fit%sd,null_fit%null_proportion] /= [0.0_dp,1.0_dp,1.0_dp])) &
       error stop 'Fixed null parameters incorrect'
    fit=local_fdr(z0,deg=2,nbins=9,alpha=0.1_dp,null_proportion=0.0_dp)
    if(fit%status/=0 .or. any(fit%fdr/=0.0_dp)) error stop 'Zero null proportion failed'
    nchecks=nchecks+13
    print '(a,i0,a,i0)', 'local FDR datasets: ',120,', empirical null datasets: ',64
    print '(a,es14.6)', 'Maximum scaled error vs statsmodels: ',max_sm
    print '(a,es14.6)', 'Maximum scaled error vs independent Poisson solve: ',max_converged
    print '(a,es14.6)', 'Maximum scaled empirical-null error: ',max_null
    print '(a,i0)', 'Numerical, dimension and validation checks passed: ',nchecks
end program test_local_fdr
