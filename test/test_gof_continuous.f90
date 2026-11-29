program test_gof_continuous
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : continuous_gof, continuous_gof_uniform, continuous_gof_results, gof_bootstrap, &
        asquare, gof_ks_one_sf, gof_asymptotic_sf, gof_cont_success, gof_cont_invalid, gof_cont_bootstrap_failed, &
        gof_dplus, gof_dminus, gof_d, gof_kuiper, gof_cvm, gof_watson, gof_circular, gof_ad, gof_nstats
    use scifort_math, only : quiet_nan, negative_infinity, positive_infinity, expm1_safe
    use scifort_normal, only : normal_cdf, normal_logcdf, normal_logsf, normal_ppf
    implicit none
    type(continuous_gof_results) :: fit,fit2,observed,boot
    integer :: unit,i,j,k,n,b,seed,ncases,nseed,counts(gof_nstats),nchecks
    integer, allocatable :: seeds(:),after(:)
    real(dp), allocatable :: u(:),lc(:),ls(:),x(:)
    real(dp) :: ref(gof_nstats),v,p,got,err_stat,err_ks,err_asym,err_mc,mat(3,2),refad(2)
    character(512) :: path
    nchecks=0; err_stat=0.0_dp; err_ks=0.0_dp; err_asym=0.0_dp; err_mc=0.0_dp
    path='test/fixtures/gof_continuous_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) n
        allocate(u(n),lc(n),ls(n))
        do j=1,n
            read(unit,*) lc(j),ls(j)
        end do
        read(unit,*) ref
        where (lc<-log(2.0_dp))
            u=exp(lc)
        elsewhere
            u=-expm1_safe(ls)
        end where
        fit=continuous_gof_uniform(u,lc,ls)
        if (fit%status/=gof_cont_success.or.fit%nobs/=n) error stop 'invalid EDF fit'
        do k=1,gof_nstats
            call check(fit%statistic(k),ref(k),4.0e-12_dp,err_stat,'EDF statistic',i,k)
        end do
        if (.not.ieee_is_nan(fit%pvalue(gof_cvm)).or..not.ieee_is_nan(fit%pvalue(gof_ad))) &
            error stop 'unavailable calibration'
        fit2=continuous_gof_uniform(u(n:1:-1),lc(n:1:-1),ls(n:1:-1),calibrate=.false.)
        if (fit2%status/=0.or..not.all(ieee_is_nan(fit2%pvalue))) error stop 'statistic only'
        do k=1,gof_nstats
            call check(fit2%statistic(k),fit%statistic(k),0.0_dp,err_stat,'permutation',i,k)
        end do
        deallocate(u,lc,ls)
    end do
    print '(a,i0,a,es13.5)', 'PASS ',ncases,' EDF reference cases; maximum scaled error ',err_stat
    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) n,v,p
        got=gof_ks_one_sf(v,n)
        call check_probability(got,p,2.0e-10_dp,err_ks,'one-sided KS',i,n)
    end do
    print '(a,i0,a,es13.5)', 'PASS ',ncases,' exact one-sided KS cases; maximum relative error ',err_ks
    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) k,v,n,p
        got=gof_asymptotic_sf(v,k,n)
        call check_probability(got,p,2.0e-12_dp,err_asym,'asymptotic SF',i,k)
    end do
    print '(a,i0,a,es13.5)', 'PASS ',ncases,' asymptotic reference cases; maximum relative error ',err_asym
    call random_seed(size=nseed)
    allocate(seeds(nseed),after(nseed))
    call random_seed(get=seeds)
    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) n,b,seed
        allocate(u(n))
        read(unit,*) u
        read(unit,*) counts
        fit=continuous_gof_uniform(u,nrep=b,seed=seed)
        if (fit%status/=0.or.fit%nrep/=b.or.any(fit%exceedances/=counts)) then
            print *, 'MC count mismatch',i,fit%exceedances,counts
            error stop 'Monte Carlo counts'
        end if
        fit2=continuous_gof_uniform(u,nrep=b,seed=seed,calibrate=.false.)
        if (any(fit2%exceedances/=counts).or.any(fit2%mc_pvalue/=fit%mc_pvalue)) error stop 'seed reproducibility'
        do k=1,gof_nstats
            p=(real(counts(k),dp)+1.0_dp)/real(b+1,dp)
            call check(fit%mc_pvalue(k),p,0.0_dp,err_mc,'MC pvalue',i,k)
            call check(fit%mc_se(k),sqrt(p*(1.0_dp-p)/real(b+1,dp)),0.0_dp,err_mc,'MC SE',i,k)
        end do
        deallocate(u)
    end do
    close(unit)
    call random_seed(get=after)
    if (any(after/=seeds)) error stop 'local RNG affected global RNG'
    print '(a,i0,a)', 'PASS ',ncases,' Monte Carlo count comparisons and RNG isolation'

    ! Vector and matrix asquare aliases (both Fortran axes and log tails).
    mat=reshape([0.2_dp,0.9_dp,0.1_dp,0.9_dp,0.7_dp,0.6_dp],[3,2])
    do i=1,2
        fit=continuous_gof_uniform(mat(:,i))
        refad(i)=fit%statistic(gof_ad)
        call check(asquare(mat(:,i)),refad(i),0.0_dp,err_stat,'asquare vector',0,i)
    end do
    u=asquare(mat)
    do i=1,2
        call check(u(i),refad(i),0.0_dp,err_stat,'asquare column',0,i)
    end do
    u=asquare(transpose(mat),axis=2,logcdf=transpose(log(mat)),logsf=transpose(log(1.0_dp-mat)))
    do i=1,2
        call check(u(i),refad(i),2.0e-15_dp,err_stat,'asquare row',0,i)
    end do
    deallocate(u)
    fit=continuous_gof_uniform([0.3_dp],nrep=100)
    if (fit%mc_pvalue(gof_circular)/=1.0_dp.or.fit%mc_pvalue(gof_watson)/=1.0_dp) error stop 'constant null statistic'
    ! Known null callback, log-tail preservation, and correct tie detection.
    x=[-100.0_dp,100.0_dp,10.0_dp,-40.0_dp,0.0_dp,8.0_dp,-10.0_dp]
    fit=continuous_gof(x,logtails=normal_tails)
    fit2=continuous_gof(x,cdf=normal_probability,logtails=normal_tails)
    if (fit%status/=0.or.fit2%status/=0.or.fit%has_ties) error stop 'logtail callback'
    if (.not.ieee_is_finite(fit%statistic(gof_ad))) error stop 'lost finite log tail'
    if (any(fit%statistic/=fit2%statistic)) error stop 'callback mismatch'
    fit2=continuous_gof(x,cdf=normal_probability)
    if (ieee_is_finite(fit2%statistic(gof_ad))) error stop 'ordinary CDF lost tail but AD not infinite'
    fit=continuous_gof_uniform([0.5_dp,0.1_dp,0.5_dp])
    if (.not.fit%has_ties) error stop 'ties'
    fit=continuous_gof_uniform([0.0_dp,0.5_dp,1.0_dp],nrep=29)
    if (ieee_is_finite(fit%statistic(gof_ad)).or.fit%exceedances(gof_ad)/=0) error stop 'endpoint support'
    call check(fit%mc_pvalue(gof_ad),1.0_dp/30.0_dp,0.0_dp,err_mc,'MC lower resolution',0,0)
    ! Large exact evenly spaced sample: circular statistic zero, Watson minimal.
    n=100000
    allocate(u(n))
    do i=1,n
        u(i)=(real(i,dp)-0.5_dp)/real(n,dp)
    end do
    fit=continuous_gof_uniform(u,calibrate=.false.)
    call check(fit%statistic(gof_circular),0.0_dp,2.0e-14_dp,err_stat,'large circular',0,0)
    call check(fit%statistic(gof_watson),1.0_dp/(12.0_dp*n),2.0e-14_dp,err_stat,'large Watson',0,0)
    deallocate(u)
    ! Calibrate against known limiting law at a typical statistic with n=200.
    ! Fixed RNG, large enough replication count for a stable sanity check.
    allocate(u(200))
    do i=1,200
        u(i)=(real(i,dp)-0.5_dp)/200.0_dp
    end do
    u=u**1.15_dp
    fit=continuous_gof_uniform(u,nrep=4000,seed=5021)
    do k=1,gof_nstats
        if (.not.ieee_is_finite(fit%pvalue(k))) cycle
        if (abs(fit%mc_pvalue(k)-fit%pvalue(k))>0.06_dp) then
            print *, k,fit%mc_pvalue(k),fit%pvalue(k)
            error stop 'MC/asymptotic sanity check'
        end if
    end do
    deallocate(u)
    ! Fitted-null parametric bootstrap: callback re-fits location/scale for each
    ! generated normal sample before recomputing the eight statistics.
    x=[-1.8_dp,-0.7_dp,-0.1_dp,0.1_dp,0.7_dp,1.3_dp,1.5_dp,2.8_dp]
    observed=normal_fitted_stat(x)
    seeds=73191
    call random_seed(put=seeds)
    boot=gof_bootstrap(observed,500,simulate_normal)
    if (boot%status/=0.or.boot%nrep/=500.or..not.all(ieee_is_nan(boot%pvalue))) error stop 'bootstrap calibration'
    if (any(boot%mc_pvalue<=0.0_dp).or.any(boot%mc_pvalue>1.0_dp)) error stop 'bootstrap range'
    call random_seed(put=seeds)
    fit2=gof_bootstrap(observed,500,simulate_normal)
    if (any(fit2%exceedances/=boot%exceedances)) error stop 'bootstrap reproducibility'
    fit2=gof_bootstrap(observed,10,simulate_failure)
    if (fit2%status/=gof_cont_bootstrap_failed.or.fit2%nrep/=0) error stop 'bootstrap failure'
    ! Validate rejection of invalid inputs; no ambiguous partial results.
    fit=continuous_gof_uniform([real(dp)::])
    if (fit%status/=gof_cont_invalid) error stop 'empty input'
    fit=continuous_gof_uniform([quiet_nan(0.0_dp)])
    if (fit%status/=gof_cont_invalid) error stop 'NaN input'
    fit=continuous_gof_uniform([1.1_dp])
    if (fit%status/=gof_cont_invalid) error stop 'invalid probability'
    fit=continuous_gof_uniform([0.2_dp],logcdf=[log(0.2_dp)])
    if (fit%status/=gof_cont_invalid) error stop 'unpaired log tails'
    fit=continuous_gof_uniform([0.2_dp],logcdf=[log(0.2_dp)],logsf=[log(0.7_dp)])
    if (fit%status/=gof_cont_invalid) error stop 'inconsistent log tails'
    fit=continuous_gof_uniform([0.2_dp],nrep=-1)
    if (fit%status/=gof_cont_invalid) error stop 'negative replication count'
    fit=continuous_gof([0.0_dp])
    if (fit%status/=gof_cont_invalid) error stop 'no callback'
    if (.not.ieee_is_nan(gof_ks_one_sf(-0.1_dp,10))) error stop 'KS domain'
    if (.not.ieee_is_nan(gof_asymptotic_sf(0.1_dp,100,10))) error stop 'statistic domain'
    print '(a,i0,a)', 'PASS ',nchecks,' scalar numerical checks, large sample, callback and bootstrap tests'
contains
    subroutine check(a,b,tol,maximum,what,i,k)
        real(dp), intent(in) :: a,b,tol
        real(dp), intent(inout) :: maximum
        character(len=*), intent(in) :: what
        integer, intent(in) :: i,k
        real(dp) :: e
        nchecks=nchecks+1
        if (.not.ieee_is_finite(b)) then
            if (.not.ieee_is_nan(a).and.a==b) return
            print *, what,i,k,a,b
            error stop 'infinite reference'
        end if
        e=abs(a-b)/max(1.0_dp,abs(b))
        if (.not.ieee_is_finite(a).or.e>tol) then
            print *, what,i,k,a,b,e
            error stop 'scaled reference mismatch'
        end if
        maximum=max(maximum,e)
    end subroutine
    subroutine check_probability(a,b,tol,maximum,what,i,k)
        real(dp), intent(in) :: a,b,tol
        real(dp), intent(inout) :: maximum
        character(len=*), intent(in) :: what
        integer, intent(in) :: i,k
        real(dp) :: e
        nchecks=nchecks+1
        e=abs(a-b)/max(1.0e-290_dp,b)
        if (.not.ieee_is_finite(a).or.e>tol) then
            print *, what,i,k,a,b,e
            error stop 'probability reference mismatch'
        end if
        maximum=max(maximum,e)
    end subroutine
    function normal_probability(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p
        p=normal_cdf(x)
    end function
    subroutine normal_tails(x,lc,ls)
        real(dp), intent(in) :: x
        real(dp), intent(out) :: lc,ls
        lc=normal_logcdf(x); ls=normal_logsf(x)
    end subroutine
    function normal_fitted_stat(x) result(out)
        real(dp), intent(in) :: x(:)
        type(continuous_gof_results) :: out
        real(dp) :: mu,sd
        mu=sum(x)/size(x)
        sd=sqrt(sum((x-mu)**2)/size(x))
        out=continuous_gof((x-mu)/sd,logtails=normal_tails,calibrate=.false.)
    end function
    subroutine simulate_normal(rep,out)
        integer, intent(in) :: rep
        type(continuous_gof_results), intent(out) :: out
        real(dp) :: z(8)
        if (rep<1) error stop 'rep index'
        call random_number(z)
        z=normal_ppf(max(tiny(1.0_dp),z))
        out=normal_fitted_stat(z)
    end subroutine
    subroutine simulate_failure(rep,out)
        integer, intent(in) :: rep
        type(continuous_gof_results), intent(out) :: out
        out=observed
        if (rep==2) out%status=gof_cont_invalid
    end subroutine
end program
