program test_oneway_inference
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels_oneway
    implicit none
    type(oneway_effectsize_ci_results) :: ci
    type(oneway_effectsize_results) :: conv
    type(oneway_power_simulation_results) :: sim, again
    real(dp) :: fs, df(2), a, n, expect(14), actual(14), err, mx=0.0_dp
    real(dp) :: tr, margin, ref(6), got(6), ci0(2)
    real(dp), allocatable :: means(:), vars(:)
    integer, allocatable :: nobs(:)
    integer :: unit, nc, ns, i, j, k, b, seed, mode, m, checks=0, status
    character(len=20) :: mt
    open(newunit=unit,file='test/data/oneway_inference_reference.txt',status='old',action='read')
    read(unit,*) nc
    do i=1,nc
        read(unit,*) fs,df,a,n
        read(unit,*) expect
        ci=confint_effectsize_oneway(fs,df,alpha=a,nobs=n)
        if (ci%status/=0) error stop 'CI failed'
        actual=[ci%ci_nc,ci%f2,ci%eta2,ci%ci_omega2,ci%ci_f,ci%ci_eta,ci%ci_f_corrected]
        call compare(actual,expect)
        ci0=confint_noncentrality(fs,df,a,status)
        if(status/=0) error stop 'CI endpoint failure'
        call compare(ci0,expect(1:2))
        conv=convert_effectsize_fsqu(f2=ci%f2(2))
        if(conv%status/=0) error stop 'conversion failed'
        call compare([conv%eta2],[ci%eta2(2)])
        conv=convert_effectsize_fsqu(eta2=ci%eta2(2))
        call compare([conv%f2],[ci%f2(2)])
        call compare([wellek_to_f2(f2_to_wellek(ci%f2(2),4),4)],[ci%f2(2)])
    end do
    read(unit,*) ns
    do i=1,ns
        read(unit,*) k,b,seed,tr,a,margin,mode
        allocate(nobs(k),means(k),vars(k))
        read(unit,*) nobs
        read(unit,*) means
        read(unit,*) vars
        mt='f2'
        if(mode==1) mt='wellek'
        sim=simulate_power_equivalence_oneway(means,nobs,margin,vars,b,tr,margin_type=mt,seed=seed,alpha=a)
        if(sim%status/=0) then
            print *, 'Simulation',i,'failed',sim%status,sim%failed_draw
            error stop 'simulation failed'
        end if
        do j=1,b
            do m=1,3
                read(unit,*) ref
                got=[sim%pvalue(j,m),sim%f_stat(j,m),merge(1.0_dp,0.0_dp,sim%reject(j,m)), &
                     sim%other(j,3*m-2:3*m)]
                call compare(got,ref)
            end do
        end do
        do m=1,3
            err=real(count(sim%reject(:,m)),dp)/real(b,dp)
            call compare([sim%power(m),sim%mcse(m)],[err,sqrt(err*(1.0_dp-err)/real(b,dp))])
        end do
        again=simulate_power_equivalence_oneway(means,nobs,margin,vars,b,tr, &
             options_var=['equal'],margin_type=mt,seed=seed,alpha=a)
        if (again%status/=0) error stop 'single option failed'
        call compare(again%pvalue(:,1),sim%pvalue(:,2))
        deallocate(nobs,means,vars)
    end do
    close(unit)
    ci0=confint_noncentrality(-1.0_dp,[2.0_dp,20.0_dp],status=status)
    if(status==0.or..not.all(ieee_is_nan(ci0))) error stop 'invalid statistic accepted'
    conv=convert_effectsize_fsqu(eta2=1.0_dp)
    if(conv%status==0) error stop 'invalid effect size accepted'
    sim=simulate_power_equivalence_oneway([0.0_dp,0.0_dp],[2,2],0.2_dp,seed=0)
    if(sim%status==0) error stop 'invalid seed accepted'
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nc,' confidence cases, ',ns,' simulations, ',checks, &
         ' numerical checks; maximum scaled error ',mx
contains
    subroutine compare(x,y)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp) :: e
        if (.not.all(ieee_is_finite(x))) error stop 'nonfinite reference output'
        e=maxval(abs(x-y)/max(1.0_dp,abs(y)))
        mx=max(mx,e)
        checks=checks+size(x)
        if(e>3.0e-8_dp) then
            print *, 'case',i,'error',e
            print *, x
            print *, y
            error stop 'reference disagreement'
        end if
    end subroutine compare
end program test_oneway_inference
