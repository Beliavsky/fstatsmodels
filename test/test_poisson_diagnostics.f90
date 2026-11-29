program test_poisson_diagnostics
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only: test_poisson_dispersion, test_poisson_zeros, &
        test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh, &
        poisson_dispersion_results, poisson_zero_test_result, poisson_inflation_test_result
    implicit none
    type(poisson_dispersion_results) :: d,dc
    type(poisson_zero_test_result) :: zero,bro,b0
    type(poisson_inflation_test_result) :: j0,jz,jdup,jcompat
    real(dp), allocatable :: y(:),mu(:),x(:,:),z(:,:),xd(:,:),zd(:,:)
    real(dp) :: ds(7),ps(7),zs(7),bs(7),js0(2),jsz(2),err,maxerr,expected,smallmu
    integer :: u,i,case,ncases,n,k,m,balanced,checks
    character(len=512) :: path
    path='test/fixtures/poisson_diagnostics_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0; maxerr=0.0_dp
    do case=1,ncases
        read(u,*) n,k,m,balanced
        allocate(y(n),mu(n),x(n,k),z(n,m))
        do i=1,n
            read(u,*) y(i),mu(i),x(i,:),z(i,:)
        end do
        read(u,*) ds
        read(u,*) ps
        read(u,*) zs
        read(u,*) bs
        read(u,*) js0
        read(u,*) jsz
        d=test_poisson_dispersion(y,mu)
        if (d%status/=0) then
            print *, case, d%message, d%test_status
            error stop 'dispersion failed'
        end if
        do i=1,7
            call compare(d%statistic(i),ds(i),'dispersion statistic')
            call compare(d%pvalue(i),ps(i),'dispersion pvalue')
        end do
        dc=test_poisson_dispersion(y,mu,statsmodels_compat=.true.)
        if (dc%status/=0) error stop 'compatibility dispersion failed'
        call compare(dc%statistic(5),ds(4),'upstream NB1')
        call compare(dc%pvalue(5),ps(4),'upstream NB1 pvalue')
        zero=test_poisson_zeros(y,mu,x)
        call check_normal(zero,zs,'zeros')
        if (zero%rank_design/=k) error stop 'unexpected design rank'
        if (balanced==1) then
            bro=test_poisson_zeroinflation_broek(y,mu)
            call check_normal(bro,bs,'Broek')
        end if
        j0=test_poisson_zeroinflation_jh(y,mu,x)
        jz=test_poisson_zeroinflation_jh(y,mu,x,z)
        if (j0%status/=0 .or. jz%status/=0) then
            print *,case,j0%message,jz%message
            error stop 'JH failed'
        end if
        if (j0%rank_score/=1.or.j0%df/=1.or.jz%rank_score/=m.or.jz%df/=m) error stop 'JH rank/df'
        call compare(j0%statistic,js0(1),'constant JH statistic')
        call compare(j0%pvalue,js0(2),'constant JH pvalue')
        call compare(jz%statistic,jsz(1),'variable JH statistic')
        call compare(jz%pvalue,jsz(2),'variable JH pvalue')
        if (balanced==1) call compare(j0%statistic,bro%chi2,'Broek squared equals JH')
        ! Invariance to redundant columns, extreme column units and row order.
        if (mod(case,8)==1 .or. mod(case,8)==2) then
            allocate(xd(n,k+1),zd(n,m+1))
            xd(:,1:k)=x; xd(:,k+1)=2.0_dp*x(:,1)
            xd(:,1)=xd(:,1)*1.0e150_dp
            zd(:,1:m)=z; zd(:,m+1)=-3.0_dp*z(:,1)
            zd(:,1)=zd(:,1)*1.0e-150_dp
            b0=test_poisson_zeros(y(n:1:-1),mu(n:1:-1),xd(n:1:-1,:))
            if (b0%status/=0.or.b0%rank_design/=k) error stop 'redundant count design'
            call compare(b0%statistic,zero%statistic,'zeros invariance')
            jdup=test_poisson_zeroinflation_jh(y(n:1:-1),mu(n:1:-1),xd(n:1:-1,:),zd(n:1:-1,:))
            if (jdup%status/=0.or.jdup%rank_score/=m.or.jdup%df/=m) error stop 'redundant inflation design'
            call compare(jdup%statistic,jz%statistic,'JH invariant statistic')
            call compare(jdup%pvalue,jz%pvalue,'JH invariant pvalue')
            jcompat=test_poisson_zeroinflation_jh(y,mu,x,zd,statsmodels_compat=.true.)
            if (jcompat%status/=0.or.jcompat%df/=m+1.or.jcompat%rank_score/=m) error stop 'legacy JH df'
            call compare(jcompat%statistic,jz%statistic,'JH legacy statistic')
            deallocate(xd,zd)
        end if
        deallocate(y,mu,x,z)
    end do
    close(u)
    ! Small-mean arithmetic stress, not a fitted model. For a constant design
    ! and all zero responses the two zero tests have identical squared scores.
    case=ncases+1
    allocate(y(8),mu(8),x(8,1),z(8,1))
    y=0.0_dp; smallmu=1.0e-12_dp; mu=smallmu; x=1.0_dp; z=1.0_dp
    zero=test_poisson_zeros(y,mu,x)
    j0=test_poisson_zeroinflation_jh(y,mu,x)
    if (zero%status/=0.or.j0%status/=0) error stop 'small mean failed'
    expected=sqrt(16.0_dp) ! limiting statistic, relative error O(mu)
    call compare(zero%statistic,expected,'small mean z')
    call compare(j0%statistic,expected**2,'small mean JH')
    call compare(zero%variance/(4.0_dp*smallmu**2),1.0_dp,'small mean variance')
    ! Very large finite score under a balanced intercept-only null model.
    mu=600.0_dp; y=600.0_dp; y(1)=0.0_dp; y(2)=1200.0_dp
    zero=test_poisson_zeros(y,mu,x); bro=test_poisson_zeroinflation_broek(y,mu)
    j0=test_poisson_zeroinflation_jh(y,mu,x)
    if (zero%status/=0.or.bro%status/=0.or.j0%status/=0) error stop 'large mean failed'
    call compare(zero%chi2/(exp(600.0_dp)/8.0_dp),1.0_dp,'large mean zeros')
    call compare(bro%chi2/zero%chi2,1.0_dp,'large mean Broek')
    call compare(j0%statistic/zero%chi2,1.0_dp,'large mean JH')
    call compare(j0%pvalue,0.0_dp,'large mean pvalue')
    ! Degenerate auxiliary regression and invalid input behavior.
    y=1.0_dp; mu=1.0_dp
    d=test_poisson_dispersion(y,mu)
    if (d%status/=2.or.any(d%test_status(1:3)/=0).or.any(d%test_status(4:7)==0)) error stop 'degenerate dispersion'
    if (.not.all(ieee_is_nan(d%statistic(4:7)))) error stop 'undefined CT statistic is not NaN'
    d=test_poisson_dispersion(y,mu(1:7))
    if (d%status==0) error stop 'mismatched length accepted'
    y(1)=0.5_dp
    d=test_poisson_dispersion(y,mu)
    if (d%status==0) error stop 'fractional count accepted'
    y(1)=1.0_dp; mu(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    zero=test_poisson_zeros(y,mu,x)
    if (zero%status==0) error stop 'nonfinite mean accepted'
    mu=1.0_dp; x=0.0_dp
    zero=test_poisson_zeros(y,mu,x)
    if (zero%status==0) error stop 'zero rank design accepted'
    x=1.0_dp; z=0.0_dp
    j0=test_poisson_zeroinflation_jh(y,mu,x,z)
    if (j0%status==0) error stop 'zero rank inflation design accepted'
    mu=2.0_dp
    bro=test_poisson_zeroinflation_broek(y,mu)
    if (bro%status==0) error stop 'unbalanced mean accepted in Broek test'
    mu=601.0_dp
    j0=test_poisson_zeroinflation_jh(y,mu,x)
    if (j0%status==0) error stop 'out of range mean accepted'
    deallocate(y,mu,x,z)
    ! Large-n stress with independent predictors, no tall square matrices.
    n=30000
    allocate(y(n),mu(n),x(n,2),z(n,2))
    do i=1,n
        x(i,:)=[1.0_dp,real(mod(i,127),dp)/127.0_dp]
        z(i,:)=[1.0_dp,real(mod(i,53),dp)/53.0_dp]
        y(i)=real(mod(i,5),dp)
    end do
    mu=2.0_dp
    d=test_poisson_dispersion(y,mu)
    zero=test_poisson_zeros(y,mu,x)
    bro=test_poisson_zeroinflation_broek(y,mu)
    j0=test_poisson_zeroinflation_jh(y,mu,x)
    jz=test_poisson_zeroinflation_jh(y,mu,x,z)
    if (d%status/=0.or.zero%status/=0.or.bro%status/=0.or.j0%status/=0.or.jz%status/=0) error stop 'large n failed'
    call compare(zero%chi2,bro%chi2,'large n zeros/Broek')
    call compare(j0%statistic,bro%chi2,'large n JH/Broek')
    if (jz%statistic<j0%statistic-1.0e-8_dp) error stop 'expanded score test decreased'
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' reference datasets, ',checks,' scalar comparisons; max scaled error ',maxerr
contains
    subroutine compare(actual,ref,label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        if (.not.ieee_is_finite(actual)) then
            print *,case,label,actual,ref
            error stop 'nonfinite comparison'
        end if
        err=abs(actual-ref)/max(1.0_dp,abs(ref))
        maxerr=max(maxerr,err); checks=checks+1
        if (err>3.0e-9_dp) then
            print *,case,label,actual,ref,err
            error stop 'numerical mismatch'
        end if
    end subroutine
    subroutine check_normal(res,ref,label)
        type(poisson_zero_test_result), intent(in) :: res
        real(dp), intent(in) :: ref(7)
        character(len=*), intent(in) :: label
        if (res%status/=0) then
            print *,case,label,res%message
            error stop 'zero test failed'
        end if
        call compare(res%statistic,ref(1),label//' z')
        call compare(res%pvalue,ref(2),label//' p')
        call compare(res%pvalue_smaller,ref(3),label//' upper tail')
        call compare(res%pvalue_larger,ref(4),label//' lower tail')
        call compare(res%chi2,ref(5),label//' chi2')
        call compare(res%score,ref(6),label//' score')
        call compare(res%variance,ref(7),label//' variance')
        call compare(res%pvalue_chi2,ref(2),label//' chi2 p')
        call compare(res%pvalue_excess,ref(3),label//' excess p')
        call compare(res%pvalue_deficit,ref(4),label//' deficit p')
    end subroutine
end program
