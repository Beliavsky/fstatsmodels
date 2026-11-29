program test_multivariate_probability
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_is_nan, ieee_quiet_nan
    use statsmodels, only : mv_probability_result, mv_rectangle_probability, mvstdnormcdf, mvstdtprob, &
        mvnormcdf, multivariate_t_rvs, mv_prob_success, mv_prob_budget, mv_prob_invalid
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: inf,df,ref,err,max_exact,max_error,max_ratio,max_estimated,ratio,p,q,atol
    real(dp), allocatable :: a(:),b(:),r(:,:),draws(:,:)
    real(dp) :: a2(2),b2(2),r2(2,2),mu(2),s(2),cov(2,2),sample_mean(2),sample_cov(2,2), &
        centered(2),expected_cov(2,2),fraction,rare
    integer, allocatable :: seed1(:),seed2(:)
    integer :: unit,ncase,k,n,exact,i,j,m,ns,istat,nexact,nbudget,nconverged,nunder
    type(mv_probability_result) :: out,other
    character(len=1024) :: path

    inf = ieee_value(0.0_dp,ieee_positive_inf)
    path = 'test/fixtures/multivariate_probability_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    max_exact = 0.0_dp
    max_error = 0.0_dp
    max_ratio = 0.0_dp
    max_estimated = 0.0_dp
    nexact = 0
    nbudget = 0
    nconverged = 0
    nunder = 0
    do k = 1,ncase
        read(unit,*) n,df,ref,exact
        allocate(a(n),b(n),r(n,n))
        read(unit,*) a
        read(unit,*) b
        do i = 1,n
            read(unit,*) r(i,:)
        end do
        where (a < -1.0e299_dp) a = -inf
        where (b > 1.0e299_dp) b = inf
        if (df > 1.0e299_dp) df = inf
        out = mv_rectangle_probability(a,b,r,df,maxpts=65536,abseps=2.0e-6_dp,releps=5.0e-5_dp,seed=936)
        call check(out%status /= mv_prob_invalid,'valid reference case')
        call check(out%probability >= 0.0_dp .and. out%probability <= 1.0_dp,'probability range')
        call check(out%error >= 0.0_dp .and. out%evaluations <= 65536,'budget and error')
        err = abs(out%probability-ref)
        if (exact == 1) then
            nexact = nexact+1
            max_exact = max(max_exact,err)
            call check(err <= 3.0e-12_dp,'exact reference')
            call check(out%evaluations == 0 .and. out%converged,'exact path')
        else
            max_error = max(max_error,err)
            max_estimated = max(max_estimated,out%error)
            ratio = err/max(out%error,1.0e-16_dp)
            max_ratio = max(max_ratio,ratio)
            if (err > out%error) nunder = nunder+1
            if (out%converged) then
                nconverged = nconverged+1
                call check(out%status == mv_prob_success,'converged status')
            else
                nbudget = nbudget+1
                call check(out%status == mv_prob_budget,'budget status')
            end if
            ! Empirical threshold independent of the integrator's own error estimate.
            atol = max(8.0e-5_dp,8.0e-4_dp*ref)
            if (err > atol) then
                write(*,'(a,i0,a,i0,5es15.6)') 'case ',k,' dimension ',n,df,ref,out%probability,err,out%error
                error stop 'numerical reference discrepancy'
            end if
        end if
        deallocate(a,b,r)
    end do
    close(unit)
    write(*,'(a,i0,a,i0,a,i0)') 'PASS: ',ncase,' reference cases; exact ',nexact,' numerical ',ncase-nexact
    write(*,'(a,es13.5,a,es13.5)') 'Maximum absolute exact error ',max_exact,' numerical error ',max_error
    write(*,'(a,i0,a,i0,a,i0)') 'Converged numerical ',nconverged,' budget exhausted ',nbudget, &
        ' actual error exceeds estimated error ',nunder
    write(*,'(a,es13.5,a,es13.5)') 'Maximum actual/estimated error ',max_ratio,' max estimated error ',max_estimated

    a2 = [-1.3_dp,-0.5_dp]
    b2 = [0.7_dp,1.6_dp]
    r2 = reshape([1.0_dp,0.65_dp,0.65_dp,1.0_dp],[2,2])
    call random_seed(size=ns)
    allocate(seed1(ns),seed2(ns))
    seed1 = 89123
    call random_seed(put=seed1)
    call random_seed(get=seed1)
    p = mvstdnormcdf(a2,b2,r2,maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=-1,info=out)
    q = mvstdnormcdf(a2,b2,0.65_dp,maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=-1,info=other)
    call check(p == q .and. out%error == other%error,'scalar correlation overload')
    q = mvstdnormcdf(a2,b2,[0.65_dp],maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=-1)
    call check(p == q,'packed correlation overload')
    call random_seed(get=seed2)
    call check(all(seed1 == seed2),'integration does not change random state')
    call check(out%evaluations == 8192 .and. .not. out%converged,'hard budget')
    q = mvstdnormcdf(a2,b2,r2,maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=71)
    call check(p /= q,'different shifts')
    q = mvstdtprob(a2,b2,r2,inf,maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=-1)
    call check(p == q,'infinite t df')
    mu = [1.5_dp,-2.0_dp]
    s = [0.5_dp,3.0_dp]
    do i=1,2
        cov(:,i) = r2(:,i)*s*s(i)
    end do
    q = mvnormcdf(mu+s*b2,mu,cov,lower=mu+s*a2,maxpts=8192,abseps=0.0_dp,releps=0.0_dp,seed=-1)
    call check(abs(p-q) < 5.0e-15_dp,'location-scale standardization')
    p = mvstdtprob(a2,b2,0.65_dp,4.5_dp,maxpts=32768,seed=71,info=out)
    q = mvstdtprob(a2,b2,[0.65_dp],4.5_dp,maxpts=32768,seed=71)
    call check(p == q,'t packed/scalar overloads')
    q = mvstdtprob(a2,b2,r2,4.5_dp,maxpts=32768,seed=71)
    call check(p == q,'t matrix overload')
    other = mv_rectangle_probability(a2(2:1:-1),b2(2:1:-1),r2(2:1:-1,2:1:-1),4.5_dp,maxpts=32768,seed=71)
    call check(abs(other%probability-p) < 2.0e-14_dp,'ordered permutation invariance')
    other = mv_rectangle_probability(-b2,-a2,r2,4.5_dp,maxpts=65536,seed=71)
    call check(abs(other%probability-p) < 2.0e-4_dp,'reflection')
    other = mv_rectangle_probability(a2,b2,r2,maxpts=8,abseps=1.0_dp)
    call check(other%status == mv_prob_budget .and. other%evaluations == 8,'minimum budget')
    other = mv_rectangle_probability([-inf,-inf],[inf,inf],r2)
    call check(other%probability == 1.0_dp .and. other%converged,'all free')
    other = mv_rectangle_probability(a2,a2,r2)
    call check(other%probability == 0.0_dp .and. other%converged,'zero width')
    other = mv_rectangle_probability([30.0_dp],[31.0_dp],reshape([1.0_dp],[1,1]))
    rare = 4.906713927147638e-198_dp ! scipy.special.ndtr(-30)-ndtr(-31)
    call check(abs(other%probability/rare-1.0_dp) < 1.0e-11_dp,'extreme normal tail')
    other = mv_rectangle_probability([-1.0e-18_dp],[2.0e-18_dp],reshape([1.0_dp],[1,1]))
    call check(abs(other%probability/(3.0e-18_dp/sqrt(2.0_dp*acos(-1.0_dp)))-1.0_dp) < 1.0e-14_dp,'narrow normal')
    other = mv_rectangle_probability([-1.0e-18_dp],[2.0e-18_dp],reshape([1.0_dp],[1,1]),df=1.0_dp)
    call check(abs(other%probability/(3.0e-18_dp/acos(-1.0_dp))-1.0_dp) < 1.0e-13_dp,'narrow Cauchy')
    other = mv_rectangle_probability(a2,b2,r2,df=-1.0_dp)
    call check(other%status == mv_prob_invalid .and. ieee_is_nan(other%probability),'invalid df')
    other = mv_rectangle_probability(b2,a2,r2)
    call check(other%status == mv_prob_invalid,'reversed bounds')
    other = mv_rectangle_probability(a2,b2,r2,maxpts=7)
    call check(other%status == mv_prob_invalid,'invalid budget')
    other = mv_rectangle_probability(a2,b2,r2,abseps=-1.0_dp)
    call check(other%status == mv_prob_invalid,'invalid tolerance')
    other = mv_rectangle_probability(a2,b2,r2(:1,:1))
    call check(other%status == mv_prob_invalid,'invalid shape')
    r2(1,2) = 0.66_dp
    other = mv_rectangle_probability(a2,b2,r2)
    call check(other%status == mv_prob_invalid,'asymmetry')
    r2(1,2) = 1.0_dp
    r2(2,1) = 1.0_dp
    other = mv_rectangle_probability(a2,b2,r2)
    call check(other%status == mv_prob_invalid,'singular correlation')
    q = mvstdnormcdf(a2,b2,[0.2_dp,0.1_dp])
    call check(ieee_is_nan(q),'invalid packed length')
    r2(1,2) = 0.65_dp
    r2(2,1) = 0.65_dp
    a2(1) = ieee_value(0.0_dp,ieee_quiet_nan)
    other = mv_rectangle_probability(a2,b2,r2)
    call check(other%status == mv_prob_invalid,'NaN bound')
    a2(1) = -1.3_dp

    ! Random samples use the supplied shape, rather than covariance.
    allocate(draws(100000,2))
    call random_seed(put=seed1)
    do k=1,2
        df = 8.0_dp
        if (k == 2) df = inf
        call multivariate_t_rvs(mu,cov,df,draws,istat)
        call check(istat == mv_prob_success,'random generation status')
        m = size(draws,1)
        sample_mean = sum(draws,dim=1)/m
        sample_cov = 0.0_dp
        do i=1,m
            centered = draws(i,:)-sample_mean
            do j=1,2
                sample_cov(:,j) = sample_cov(:,j)+centered*centered(j)/m
            end do
        end do
        expected_cov = cov
        if (k == 1) expected_cov = cov*df/(df-2.0_dp)
        call check(maxval(abs((sample_mean-mu)/s)) < 0.025_dp,'sample location')
        call check(maxval(abs(sample_cov/expected_cov-1.0_dp)) < 0.05_dp,'sample covariance')
        fraction = real(count(all(draws >= spread(mu+s*a2,dim=1,ncopies=m) .and. &
            draws <= spread(mu+s*b2,dim=1,ncopies=m),dim=2)),dp)/m
        other = mv_rectangle_probability(a2,b2,r2,df,maxpts=65536,seed=136)
        call check(abs(fraction-other%probability) < 0.008_dp,'sample rectangle probability')
    end do
    call multivariate_t_rvs(mu,cov,-2.0_dp,draws,istat)
    call check(istat == mv_prob_invalid .and. all(ieee_is_nan(draws)),'invalid sampler')
    print *, 'PASS: API overloads, exact tails, budget, RNG isolation, invalid inputs, 200000 random draws'
contains
    subroutine check(ok,message)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        if (.not. ok) then
            print *, 'FAIL: ',message
            error stop 1
        end if
    end subroutine check
end program test_multivariate_probability
