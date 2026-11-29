! SPDX-License-Identifier: MIT
program test_mv_elliptical
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_positive_inf, ieee_quiet_nan
    use statsmodels, only : mv_elliptical_distribution, mvnormal, mvt, mv_probability_result, &
        mv_prob_invalid, mv_prob_success
    implicit none
    integer, parameter :: dp = real64
    type(mv_elliptical_distribution) :: model,mar,con,aff,norm,std,bad,given_model
    type(mv_probability_result) :: prob,other
    real(dp), allocatable :: mu(:),sigma(:,:),x(:),x2(:),sc(:),zz(:),z(:),cm(:),cs(:,:), &
        a(:,:),shift(:),am(:),ac(:,:),cvals(:),batch(:,:),s(:,:),lower(:),upper(:)
    integer, allocatable :: idx(:),given(:),seed(:)
    integer :: u,ncases,n,m,g,i,j,k,ng,istat,checks,nprob,sim,nseed
    real(dp) :: df,inf,expected(4),lc(2),al,err,worst,prob_error,rho,refs(3),p,q,ratio, &
        r2(2,2),mu2(2),std2(2),l2(2),u2(2),draws(100000,2),avg(2),cov(2,2),d2(2), &
        nan,huge_x,exact,scale2(1,1),logdens
    character(len=1024) :: filename
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    filename = 'test/fixtures/mv_elliptical_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncases
    checks = 0
    worst = 0.0_dp
    do k=1,ncases
        read(u,*) n,m,df
        if (df<0.0_dp) df = inf
        g = n-m
        allocate(mu(n),sigma(n,n),x(n),x2(n),sc(n),zz(n),z(n),idx(m),given(g),cvals(g), &
            cm(m),cs(m,m),a(m,n),shift(m),am(m),ac(m,m),batch(2,n),s(n,n))
        read(u,*) mu
        do i=1,n
            read(u,*) sigma(i,:)
        end do
        read(u,*) x
        read(u,*) x2
        read(u,*) expected
        read(u,*) zz
        read(u,*) z
        read(u,*) idx
        read(u,*) lc
        read(u,*) cm
        do i=1,m
            read(u,*) cs(i,:)
        end do
        read(u,*) shift
        do i=1,m
            read(u,*) a(i,:)
        end do
        read(u,*) am
        do i=1,m
            read(u,*) ac(i,:)
        end do
        read(u,*) al
        call model%init(mu,sigma,df,istat)
        call require(istat==mv_prob_success,'initialization')
        sc = sqrt([(sigma(i,i),i=1,n)])
        call check_vec(model%location()/sc,mu/sc,'location')
        call check_mat(model%shape(),sigma,sc,'shape')
        call check_vec(model%std_sigma()/sc,[ (1.0_dp,i=1,n) ],'scale')
        call check(model%logdet_shape(),expected(4),'log determinant')
        call check(model%logpdf(x),expected(1),'logpdf')
        batch(1,:) = x
        batch(2,:) = x2
        call check_vec(model%logpdf(batch),expected(:2),'batch logpdf')
        if (abs(expected(1))<700.0_dp) call check(model%pdf(x)/exp(expected(1)),1.0_dp,'pdf')
        call check(model%mahalanobis2(x),expected(3),'Mahalanobis')
        call check_vec(model%standardize(x),zz,'standardize')
        call check_vec(model%normalize(x),z,'normalize')
        call check_vec(model%whiten(x)-model%whiten(mu),zz,'whiten')
        std = model%standardized()
        norm = model%normalized()
        s = 0.0_dp
        do i=1,n
            s(i,i) = 1.0_dp
        end do
        call check_mat(std%shape(),s,spread(1.0_dp,1,n),'standardized shape')
        call check_vec(std%location(),spread(0.0_dp,1,n),'standardized location')
        do i=1,n
            do j=1,n
                s(i,j) = (sigma(i,j)/sc(i))/sc(j)
            end do
        end do
        call check_mat(norm%shape(),s,spread(1.0_dp,1,n),'normalized shape')
        call check_mat(model%corr(),s,spread(1.0_dp,1,n),'scale correlation')
        norm = model%normalized(demeaned=.false.)
        call check_vec(norm%location(),mu/sc,'uncentered normalization')
        if (df>1.0_dp) then
            call check_vec(model%mean()/sc,mu/sc,'mean')
        else
            call require(all(ieee_is_nan(model%mean())),'undefined mean')
        end if
        if (df>2.0_dp) then
            ratio = 1.0_dp
            if (ieee_is_finite(df)) ratio = 1.0_dp+2.0_dp/(df-2.0_dp)
            call check_mat(model%cov(),sigma*ratio,sc,'covariance')
            call check_vec(model%std()/sc,spread(sqrt(ratio),1,n),'standard deviation')
        else
            call require(all(ieee_is_nan(model%cov())),'undefined covariance')
            call require(all(ieee_is_nan(model%std())),'undefined standard deviation')
        end if
        mar = model%marginal(idx)
        call require(mar%valid(),'marginal')
        call check(mar%logpdf(x(idx)),lc(1),'marginal logpdf')
        call check_vec(mar%location()/sc(idx),mu(idx)/sc(idx),'marginal location')
        call check_mat(mar%shape(),sigma(idx,idx),sc(idx),'marginal shape')
        ng = 0
        do i=1,n
            if (any(idx==i)) cycle
            ng = ng+1
            given(ng) = i
        end do
        cvals = x(given)
        con = model%conditional(idx,cvals)
        call require(con%valid(),'conditional')
        call check_vec(con%location()/sc(idx),cm/sc(idx),'conditional location')
        call check_mat(con%shape(),cs,sc(idx),'conditional shape')
        call check(con%logpdf(x(idx)),lc(2),'conditional density')
        if (ieee_is_finite(df)) then
            call check(con%df(),df+real(g,dp),'conditional degrees of freedom')
        else
            call require(.not. ieee_is_finite(con%df()),'normal conditional df')
        end if
        if (g>0) then
            given_model = model%marginal(given)
            call check(con%logpdf(x(idx))+given_model%logpdf(cvals),expected(1),'density factorization')
        end if
        aff = model%affine_transformed(shift,a)
        call require(aff%valid(),'affine')
        call check_vec(aff%location(),am,'affine location')
        call check_mat(aff%shape(),ac,spread(1.0_dp,1,m),'affine shape')
        call check(aff%logpdf(shift+matmul(a,x)),al,'affine density')
        deallocate(mu,sigma,x,x2,sc,zz,z,idx,given,cvals,cm,cs,a,shift,am,ac,batch,s)
    end do
    print '(a,i0,a,i0,a,es13.5)', 'PASS ',ncases,' density/transformation cases; ',checks, &
        ' checks; maximum scaled error ',worst
    read(u,*) nprob
    prob_error = 0.0_dp
    do k=1,nprob
        read(u,*) df,rho
        if (df<0.0_dp) df = inf
        read(u,*) mu2
        read(u,*) std2
        read(u,*) l2
        read(u,*) u2
        read(u,*) refs
        r2 = reshape([1.0_dp,rho,rho,1.0_dp],[2,2])
        do i=1,2
            do j=1,2
                cov(i,j) = r2(i,j)*std2(i)*std2(j)
            end do
        end do
        model = mvt(mu2,cov,df)
        prob = model%rectangle_probability(l2,u2,maxpts=8192,abseps=1.0e-7_dp,releps=1.0e-6_dp,seed=123)
        p = model%cdf(u2,maxpts=8192,abseps=1.0e-7_dp,releps=1.0e-6_dp,seed=123,info=other)
        call require(p==other%probability .and. other%status/=mv_prob_invalid,'cdf status')
        q = model%sf(l2,maxpts=8192,abseps=1.0e-7_dp,releps=1.0e-6_dp,seed=123)
        err = maxval(abs([prob%probability,p,q]-refs))
        prob_error = max(prob_error,err)
        if (.not. ieee_is_finite(err) .or. err>1.0e-3_dp) then
            print *, 'probability case ',k,df,err,[prob%probability,p,q],refs
            error stop 'rectangle reference discrepancy'
        end if
        call require(prob%status/=mv_prob_invalid,'rectangle status')
        call require(prob%evaluations<=8192,'rectangle budget')
    end do
    close(u)
    print '(a,i0,a,es13.5)', 'PASS ',3*nprob,' rectangular/cdf/sf reference probabilities; maximum absolute error ',prob_error

    ! Exact reductions and invalid input paths.
    model = mvnormal([1.0_dp,2.0_dp],reshape([4.0_dp,0.0_dp,0.0_dp,9.0_dp],[2,2]))
    call check(model%cdf([1.0_dp,2.0_dp]),0.25_dp,'independent normal orthant')
    call check(model%sf([1.0_dp,2.0_dp]),0.25_dp,'normal sf')
    prob = model%rectangle_probability([-inf,-inf],[inf,inf])
    call check(prob%probability,1.0_dp,'full support')
    prob = model%rectangle_probability([2.0_dp,1.0_dp],[1.0_dp,3.0_dp])
    call require(prob%status==mv_prob_invalid,'reversed bounds')
    bad = model%marginal([1,1])
    call require(.not. bad%valid(),'duplicate indices')
    bad = model%conditional([1],[0.0_dp,0.0_dp])
    call require(.not. bad%valid(),'conditioning shape')
    bad = model%affine_transformed([0.0_dp,0.0_dp],reshape([1.0_dp,1.0_dp,2.0_dp,2.0_dp],[2,2]))
    call require(.not. bad%valid(),'rank deficient affine transform')
    call model%init([0.0_dp,0.0_dp],reshape([1.0_dp,0.5_dp,0.2_dp,1.0_dp],[2,2]),status=istat)
    call require(istat==mv_prob_invalid .and. .not. model%valid(),'invalid reinitialization')
    call require(ieee_is_nan(model%logpdf([0.0_dp,0.0_dp])),'invalid density')
    bad = mvt([0.0_dp],reshape([1.0_dp],[1,1]),0.0_dp)
    call require(.not. bad%valid(),'invalid df')
    bad = mvnormal([0.0_dp,0.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[2,2]))
    call require(.not. bad%valid(),'singular scale')
    model = mvt([0.0_dp],reshape([1.0e-300_dp],[1,1]),3.0_dp)
    huge_x = 1.0e300_dp
    logdens = model%logpdf([huge_x])
    exact = log_gamma(2.0_dp)-log_gamma(1.5_dp)-0.5_dp*log(3.0_dp*acos(-1.0_dp)) &
        -0.5_dp*log(1.0e-300_dp)-2.0_dp*(2.0_dp*log(huge_x)-log(1.0e-300_dp)-log(3.0_dp))
    call check(logdens,exact,'overflow resistant t logpdf')
    call require(ieee_is_nan(model%logpdf([nan])),'NaN observation')
    call require(.not. ieee_is_finite(model%logpdf([inf])),'infinite observation')
    call require(.not. ieee_is_finite(model%mahalanobis2([inf])),'infinite radius')
    model = mvt([0.0_dp],reshape([1.0_dp],[1,1]),1.0e300_dp)
    call check(model%logpdf([2.0_dp]),-2.0_dp-0.5_dp*log(2.0_dp*acos(-1.0_dp)),'large df limit')
    model = mvt([0.0_dp,0.0_dp],reshape([1.0_dp,0.5_dp,0.5_dp,1.0_dp],[2,2]),0.3_dp)
    call check(model%cdf([0.0_dp,0.0_dp]),1.0_dp/3.0_dp,'t orthant')
    con = model%conditional([1],[0.0_dp])
    call check(con%df(),1.3_dp,'conditional df from heavy tailed model')
    call require(all(ieee_is_finite(con%mean())),'conditional mean exists')
    call require(all(ieee_is_nan(con%cov())),'conditional variance absent')

    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = [(12345+101*i,i=1,nseed)]
    call random_seed(put=seed)
    mu2 = [1.0_dp,-2.0_dp]
    r2 = reshape([2.0_dp,-0.6_dp,-0.6_dp,0.7_dp],[2,2])
    do sim=1,2
        df = inf
        if (sim==2) df = 8.0_dp
        model = mvt(mu2,r2,df)
        call model%rvs(draws,istat)
        call require(istat==mv_prob_success .and. all(ieee_is_finite(draws)),'random draws')
        avg = sum(draws,dim=1)/size(draws,1)
        call require(maxval(abs(avg-mu2))<0.025_dp,'sample mean')
        draws = draws-spread(avg,dim=1,ncopies=size(draws,1))
        cov = matmul(transpose(draws),draws)/real(size(draws,1)-1,dp)
        call require(maxval(abs(cov-model%cov()))<0.05_dp,'sample covariance')
    end do
    print '(a,i0,a,es13.5)', 'PASS edge cases and 200000 simulated draws; total scalar checks ',checks, &
        '; maximum scaled error ',worst
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not. ok) then
            print *, 'FAIL ',label,' case ',k
            error stop 'elliptical assertion failed'
        end if
    end subroutine require
    subroutine check(v,ref,label)
        real(dp), intent(in) :: v
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        real(dp) :: e
        e = abs(v-ref)/max(1.0_dp,abs(ref))
        if (.not. ieee_is_finite(e) .or. e>2.0e-11_dp) then
            print *, 'FAIL ',label,' case ',k,v,ref,e
            error stop 'elliptical numerical discrepancy'
        end if
        worst = max(worst,e)
        checks = checks+1
    end subroutine check
    subroutine check_vec(v,ref,label)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: ref(:)
        character(len=*), intent(in) :: label
        integer :: i
        call require(size(v)==size(ref),label//' shape')
        do i=1,size(v)
            call check(v(i),ref(i),label)
        end do
    end subroutine check_vec
    subroutine check_mat(v,ref,scale,label)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(in) :: ref(:,:)
        real(dp), intent(in) :: scale(:)
        character(len=*), intent(in) :: label
        integer :: i,j
        call require(all(shape(v)==shape(ref)),label//' shape')
        do i=1,size(v,1)
            do j=1,size(v,2)
                call check((v(i,j)/scale(i))/scale(j),(ref(i,j)/scale(i))/scale(j),label)
            end do
        end do
    end subroutine check_mat
end program test_mv_elliptical
