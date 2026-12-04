program test_lagged_mddm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
    use statsmodels_martingale_difference, only : lagged_mddm_fit, lagged_mddm_results, &
        mddm_fit, mddm_results, mdd_success, mdd_invalid, mdd_budget
    implicit none
    integer, parameter :: dp = real64
    type(lagged_mddm_results) :: f, g
    type(mddm_results) :: single
    real(dp), allocatable :: y(:,:), centered(:,:), a(:,:), terms(:,:,:), eig(:), identity(:,:), &
        basis(:,:), scores(:,:), v(:)
    real(dp) :: err, mag, q, answer, nan
    integer :: io, cases, c, n, p, k, j, flag, ex, nc, rank, nt, checks
    logical :: joint
    character(len=1024) :: filename
    filename = 'test/fixtures/lagged_mddm_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,filename)
    open(newunit=io,file=trim(filename),status='old',action='read')
    read(io,*) cases
    checks = 0
    err = 0.0_dp
    do c = 1,cases
        read(io,*) n,p,k,flag,ex,nc,rank
        joint = flag == 1
        nt = merge(1,k,joint)
        allocate(y(n,p),terms(p,p,nt),a(p,p),eig(p),identity(p,p))
        read(io,*) y
        read(io,*) terms
        read(io,*) a
        read(io,*) eig
        f = lagged_mddm_fit(scale(y,ex),max_lag=k,n_components=nc,joint=joint)
        call require(f%status==mdd_success,'status')
        call require(f%nobs==n.and.f%nresponse==p.and.f%max_lag==k.and.f%nterms==nt,'dimensions')
        call require(f%joint.eqv.joint,'joint')
        call require(f%ndim==merge(p*k,p,joint),'predictor dimension')
        call require(f%used_sort.eqv.(f%ndim==1),'sorted path')
        call require(f%n_components==nc.and.f%rank==rank,'rank and selection')
        call require(.not.f%units_overflow,'physical units')
        call require(all(shape(f%scores)==[n,nc]).and.all(shape(f%loadings)==[p,nc]),'selected shapes')
        call require(all(shape(f%remainder_scores)==[n,p-nc]).and. &
            all(shape(f%remainder_loadings)==[p,p-nc]),'complement shapes')
        call require(all(shape(f%term_matrices)==[p,p,nt]),'term shape')
        mag = max(maxval(abs(a)),tiny(1.0_dp))
        call near(maxval(abs(scale(f%matrix,-3*ex)-a)),0.0_dp,mag,'dense matrix')
        call near(maxval(abs(scale(f%eigenvalues,-3*ex)-eig)),0.0_dp,mag,'dense eigenvalues')
        call near(maxval(abs(scale(f%scaled_matrix,f%scale_exponent-3*ex)-a)),0.0_dp,mag,'scaled matrix')
        call near(maxval(abs(scale(f%scaled_eigenvalues,f%scale_exponent-3*ex)-eig)), &
            0.0_dp,mag,'scaled eigenvalues')
        do j=1,nt
            call require(f%term_nobs(j)==n-merge(k,j,joint),'aligned observations')
            call near(maxval(abs(scale(f%term_matrices(:,:,j),-3*ex)-terms(:,:,j))),0.0_dp,mag,'term matrix')
            call near(maxval(abs(scale(f%scaled_term_matrices(:,:,j),f%scale_exponent-3*ex)-terms(:,:,j))), &
                0.0_dp,mag,'scaled term matrix')
        end do
        call near(maxval(abs(sum(f%scaled_term_matrices,dim=3)-f%scaled_matrix)), &
            0.0_dp,max(1.0_dp,maxval(abs(f%scaled_matrix))),'sum of terms')
        identity=0.0_dp
        do j=1,p
            identity(j,j)=1.0_dp
        end do
        allocate(basis(p,p),scores(n,p))
        basis(:,1:nc)=f%loadings
        basis(:,nc+1:p)=f%remainder_loadings
        scores(:,1:nc)=scale(f%scores,-ex)
        scores(:,nc+1:p)=scale(f%remainder_scores,-ex)
        call near(maxval(abs(matmul(transpose(basis),basis)-identity)),0.0_dp,1.0_dp,'orthogonality')
        call near(maxval(abs(matmul(basis*spread(scale(f%eigenvalues,-3*ex),1,p),transpose(basis))-a)), &
            0.0_dp,mag,'eigen reconstruction')
        centered=y-spread(y(1,:),1,n)
        centered=centered-spread(sum(centered,dim=1)/real(n,dp),1,n)
        mag=max(maxval(abs(centered)),tiny(1.0_dp))
        call near(maxval(abs(scores-matmul(centered,basis))),0.0_dp,mag,'full-series scores')
        call near(maxval(abs(matmul(scores,transpose(basis))-centered)),0.0_dp,mag,'series reconstruction')
        if (p==1) then
            g=lagged_mddm_fit(scale(y(:,1),ex),k,joint=joint)
            call require(g%status==mdd_success.and.g%n_components==g%rank,'vector overload/default rank')
            call near(maxval(abs(g%scaled_matrix-f%scaled_matrix)),0.0_dp,1.0_dp,'vector equality')
        end if
        if (k==1) then
            single=mddm_fit(scale(y(:n-1,:),ex),scale(y(2:n,:),ex))
            call require(single%status==mdd_success,'single lag cross-sectional status')
            mag=max(maxval(abs(a)),tiny(1.0_dp))
            call near(maxval(abs(scale(single%matrix-f%matrix,-3*ex))),0.0_dp,mag,'single lag identity')
        end if
        deallocate(y,terms,a,eig,identity,basis,scores)
    end do
    close(io)
    c=cases+1
    n=100001
    allocate(v(n))
    do j=1,n
        v(j)=real(mod(j,2),dp)
    end do
    f=lagged_mddm_fit(v,4)
    call require(f%status==mdd_success.and.f%used_sort,'large series')
    answer=0.0_dp
    do j=1,4
        q=real((n-j)/2,dp)/real(n-j,dp)
        call near(f%term_matrices(1,1,j),2.0_dp*q*q*(1.0_dp-q)**2,1.0_dp,'large term')
        answer=answer+2.0_dp*q*q*(1.0_dp-q)**2
    end do
    call near(f%matrix(1,1),answer,1.0_dp,'large cumulative')
    deallocate(v)
    ! Near-pairwise independence but joint predictability: approximately
    ! equally frequent 00, 01, 10, 11 lag pairs with an XOR response.
    allocate(v(600))
    v(:150)=0.0_dp
    do j=151,600
        v(j)=merge(0.0_dp,1.0_dp,mod(j-151,3)==0)
    end do
    f=lagged_mddm_fit(v,2)
    g=lagged_mddm_fit(v,2,joint=.true.)
    call require(f%status==mdd_success.and.g%status==mdd_success,'XOR status')
    call require(g%matrix(1,1)>0.02_dp.and.f%matrix(1,1)<0.001_dp,'joint interaction')
    deallocate(v)
    ! Constant inputs, physical-unit overflow and underflow.
    f=lagged_mddm_fit([1.0_dp,1.0_dp,1.0_dp,1.0_dp],2)
    call require(f%status==mdd_success.and.f%rank==0.and.f%n_components==0,'zero rank')
    call require(all(f%scaled_matrix==0.0_dp).and.all(f%remainder_scores==0.0_dp),'zero matrix/scores')
    f=lagged_mddm_fit(scale([0.0_dp,1.0_dp,0.0_dp,1.0_dp],500),2)
    call require(f%status==mdd_success.and.f%units_overflow.and.ieee_is_nan(f%matrix(1,1)), 'overflow')
    call require(all(ieee_is_finite(f%scaled_eigenvalues)).and.f%rank==1,'scaled overflow eigenvalue')
    f=lagged_mddm_fit(scale([0.0_dp,1.0_dp,0.0_dp,1.0_dp],-500),2)
    call require(f%status==mdd_success.and.f%matrix(1,1)==0.0_dp.and.f%rank==1,'physical underflow')
    ! Different aligned sample scales; compare against existing single-lag estimator.
    v=[scale(1.0_dp,500),0.0_dp,1.0_dp,0.0_dp,2.0_dp,1.0_dp]
    f=lagged_mddm_fit(v,3)
    call require(f%status==mdd_success.and..not.f%units_overflow,'different lag scales')
    do j=1,3
        single=mddm_fit(v(:size(v)-j),reshape(v(j+1:),[size(v)-j,1]))
        call require(single%status==mdd_success,'different lag single')
        call near(f%term_matrices(1,1,j),single%matrix(1,1),max(abs(single%matrix(1,1)),tiny(1.0_dp)), &
            'different lag scales agreement')
    end do
    ! A physical term can be representable even when the common scale
    ! of a different, overflowing term causes it to underflow internally.
    v=[scale(1.0_dp,700),scale(1.0_dp,700),0.0_dp,1.0_dp,0.0_dp,2.0_dp,1.0_dp]
    f=lagged_mddm_fit(v,2)
    single=mddm_fit(v(:size(v)-2),reshape(v(3:),[size(v)-2,1]))
    call require(f%status==mdd_success.and.f%units_overflow,'mixed overflow status')
    call require(single%status==mdd_success.and.single%matrix(1,1)>0.0_dp,'small term representable')
    call near(f%term_matrices(1,1,2),single%matrix(1,1),abs(single%matrix(1,1)),'physical term preserved')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    f=lagged_mddm_fit(v,0)
    call require(f%status==mdd_invalid,'lag zero')
    f=lagged_mddm_fit(v,size(v)-1)
    call require(f%status==mdd_invalid,'lag too large')
    f=lagged_mddm_fit(v,1,n_components=-1)
    call require(f%status==mdd_invalid,'negative dimension')
    f=lagged_mddm_fit(v,1,n_components=2)
    call require(f%status==mdd_invalid,'too many dimensions')
    f=lagged_mddm_fit(v,1,rtol=nan)
    call require(f%status==mdd_invalid,'nonfinite tolerance')
    f=lagged_mddm_fit(v,1,rtol=1.0_dp)
    call require(f%status==mdd_invalid,'invalid tolerance')
    v(1)=nan
    f=lagged_mddm_fit(v,1)
    call require(f%status==mdd_invalid,'nonfinite input')
    f=lagged_mddm_fit([1.0_dp,2.0_dp],1)
    call require(f%status==mdd_invalid,'short input')
    allocate(y(5,0))
    f=lagged_mddm_fit(y,1)
    call require(f%status==mdd_invalid,'empty dimension')
    deallocate(y)
    allocate(y(100,129))
    y=0.0_dp
    f=lagged_mddm_fit(y,1)
    call require(f%status==mdd_budget,'dimension guard')
    deallocate(y)
    allocate(y(8000,3))
    y=0.0_dp
    f=lagged_mddm_fit(y,4)
    call require(f%status==mdd_budget,'pairwise work guard')
    f=lagged_mddm_fit(y,4,joint=.true.)
    call require(f%status==mdd_budget,'joint work guard')
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',cases,' dense cases; ',checks,' checks; max scaled discrepancy ',err
contains
    subroutine require(ok,message)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        checks=checks+1
        if (.not.ok) then
            print *, 'Case ',c,': ',message
            error stop 1
        end if
    end subroutine require
    subroutine near(actual,expected,scale_value,message)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: expected
        real(dp), intent(in) :: scale_value
        character(len=*), intent(in) :: message
        real(dp) :: delta
        delta=abs(actual-expected)/scale_value
        err=max(err,delta)
        if (.not.ieee_is_finite(delta).or.delta>3.0e-10_dp) then
            print *, 'Actual, expected, scale, discrepancy: ',actual,expected,scale_value,delta
        end if
        call require(ieee_is_finite(delta).and.delta<=3.0e-10_dp,message)
    end subroutine near
end program test_lagged_mddm
