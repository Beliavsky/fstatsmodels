program test_mddm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_martingale_difference, only : mdd_statistics_fast, mdd_results, &
        mddm_fit, mddm_results, mdd_screen, mdd_screen_results, mdd_success, mdd_invalid
    implicit none
    integer, parameter :: dp = real64
    type(mdd_results) :: s
    type(mddm_results) :: fit, f2
    type(mdd_screen_results) :: scr
    real(dp), allocatable :: x(:,:), y(:,:), a(:,:), eig(:), v(:,:), x1(:), y1(:), sc(:,:), ident(:,:)
    real(dp) :: expected(8), actual(8), err, sca, vmax, nan, nreal, uref
    integer :: io, ns, nm, c, n, p, m, ex, ey, nondeg, nc, rank, i, j, checks, eunit
    character(len=1024) :: filename
    filename = 'test/fixtures/mddm_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,filename)
    open(newunit=io,file=trim(filename),status='old',action='read')
    read(io,*) ns,nm
    checks = 0
    err = 0.0_dp
    do c = 1,ns
        read(io,*) n,ex,ey,nondeg
        allocate(x1(n),y1(n))
        read(io,*) x1
        read(io,*) y1
        read(io,*) expected
        s = mdd_statistics_fast(scale(x1,ex),scale(y1,ey))
        call require(s%status == mdd_success,'fast status')
        call require(s%nobs == n .and. s%ndim == 1,'fast metadata')
        call require(s%unbiased_available .eqv. (n>=4),'U availability')
        call require(s%unbiased_nondegenerate .eqv. (nondeg==1),'U degeneracy')
        call require(.not.s%units_overflow,'representable units')
        eunit = ex+2*ey
        actual = [scale(s%mdd2,-eunit),scale(s%mdd,-eunit/2),s%mdc2,s%mdc, &
            scale(s%mdd2_unbiased,-eunit),s%mdc2_unbiased,scale(s%distance_variance_x,-ex),scale(s%variance_y,-2*ey)]
        do j=1,8
            sca = max(abs(expected(j)),1.0_dp)
            if (j==1 .or. j==5) sca = max(expected(7)*expected(8),tiny(1.0_dp))
            if (j==2) sca = max(sqrt(expected(7)*expected(8)),tiny(1.0_dp))
            if (j==7 .or. j==8) sca = max(expected(j),tiny(1.0_dp))
            ! Near-singleton U correlation is particularly sensitive to
            ! cancellation in a dense reference. Allow a looser comparison
            ! only for these small U-normalizers.
            if (j==6 .and. n>32) then
                call near(actual(j),expected(j),sca,'fast U correlation',2.0e-8_dp)
            else
                call near(actual(j),expected(j),sca,'fast statistic',3.0e-10_dp)
            end if
        end do
        ! Exact rank-one MDDM reduces to the scalar biased divergence.
        fit = mddm_fit(scale(x1,ex),reshape(scale(y1,ey),[n,1]),n_components=1)
        call require(fit%status==mdd_success .and. fit%used_sort,'scalar MDDM')
        call near(scale(fit%matrix(1,1),-eunit),expected(1),max(expected(7)*expected(8),tiny(1.0_dp)), &
            'matrix-scalar equality',3.0e-10_dp)
        deallocate(x1,y1)
    end do
    do i=1,nm
        c = ns+i
        read(io,*) n,p,m,ex,ey,nc,rank
        allocate(x(n,p),y(n,m),a(m,m),eig(m),ident(m,m))
        read(io,*) x
        read(io,*) y
        read(io,*) a
        read(io,*) eig
        fit = mddm_fit(scale(x,ex),scale(y,ey),n_components=nc)
        call require(fit%status==mdd_success,'matrix status')
        call require(fit%nobs==n.and.fit%ndim==p.and.fit%nresponse==m,'matrix dimensions')
        call require(fit%used_sort.eqv.(p==1),'matrix algorithm')
        call require(fit%rank==rank,'numerical rank')
        call require(fit%n_components==nc,'selected dimension')
        call require(all(shape(fit%scores)==[n,nc]),'scores shape')
        call require(all(shape(fit%loadings)==[m,nc]),'loadings shape')
        call require(.not.fit%units_overflow,'matrix representable units')
        eunit=ex+2*ey
        vmax=max(maxval(abs(a)),tiny(1.0_dp))
        v=scale(fit%matrix,-eunit)
        call near(maxval(abs(v-a)),0.0_dp,vmax,'matrix dense reference',3.0e-10_dp)
        call near(maxval(abs(scale(fit%scaled_matrix,fit%scale_exponent-eunit)-a)),0.0_dp,vmax, &
            'scaled matrix',3.0e-10_dp)
        call near(maxval(abs(scale(fit%eigenvalues,-eunit)-eig)),0.0_dp,vmax,'eigenvalues',3.0e-10_dp)
        ident=0.0_dp
        do j=1,m
            ident(j,j)=1.0_dp
        end do
        call near(maxval(abs(matmul(transpose(fit%eigenvectors),fit%eigenvectors)-ident)), &
            0.0_dp,1.0_dp,'orthogonality',3.0e-10_dp)
        v=matmul(fit%eigenvectors*spread(scale(fit%eigenvalues,-eunit),1,m),transpose(fit%eigenvectors))
        call near(maxval(abs(v-a)),0.0_dp,vmax,'eigen reconstruction',3.0e-10_dp)
        if (nc>0) then
            ! Subtract a reference row before the mean to preserve offsets.
            y=y-spread(y(1,:),1,n)
            y=y-spread(sum(y,dim=1)/real(n,dp),1,n)
            sc=matmul(y,fit%loadings)
            call near(maxval(abs(scale(fit%scores,-ey)-sc)),0.0_dp,max(maxval(abs(y)),tiny(1.0_dp)), &
                'projected centered responses',3.0e-10_dp)
        end if
        if (p==1) then
            f2=mddm_fit(scale(x(:,1),ex),scale(y,ey))
            call require(f2%status==mdd_success.and.f2%n_components==f2%rank,'vector predictor and default dimension')
            ! y was centered above; both fits are translation invariant.
            call near(maxval(abs(scale(f2%matrix,-eunit)-a)),0.0_dp,vmax,'vector overload',3.0e-10_dp)
        end if
        deallocate(x,y,a,eig,ident)
    end do
    close(io)
    ! A 100,000-observation binary design has closed-form MDD and MDC.
    c=ns+nm+1
    n=100000
    nreal=real(n,dp)
    allocate(x1(n),y1(n),x(n,3),y(n,2))
    do i=1,n
        x1(i)=real(mod(i,2),dp)
    end do
    y1=x1
    s=mdd_statistics_fast(x1,y1)
    call require(s%status==mdd_success,'large scalar')
    call near(s%mdd2,0.125_dp,1.0_dp,'large biased',1.0e-12_dp)
    call near(s%mdc2,1.0_dp,1.0_dp,'large MDC',1.0e-12_dp)
    uref=2.0_dp*(nreal/2.0_dp*(nreal/2.0_dp-1.0_dp))**2/ &
        ((nreal-1.0_dp)*(nreal-2.0_dp)*nreal*(nreal-3.0_dp))
    call near(s%mdd2_unbiased,uref,1.0_dp,'large unbiased',1.0e-12_dp)
    call near(s%mdc2_unbiased,1.0_dp,1.0_dp,'large U MDC',1.0e-12_dp)
    y(:,1)=y1
    y(:,2)=2.0_dp*y1
    fit=mddm_fit(x1,y)
    call require(fit%status==mdd_success.and.fit%rank==1.and.fit%n_components==1,'large rank one matrix')
    call near(fit%eigenvalues(1),0.625_dp,1.0_dp,'large matrix eigenvalue',1.0e-12_dp)
    x(:,1)=x1
    x(:,2)=1.0_dp-x1
    x(:,3)=0.0_dp
    scr=mdd_screen(x,y1,top=2)
    call require(scr%status==mdd_success,'screen status')
    call require(all(scr%selected==[1,2]).and.all(scr%order==[1,2,3]),'screen ordering and ties')
    call near(maxval(abs(scr%scores-[1.0_dp,1.0_dp,0.0_dp])),0.0_dp,1.0_dp,'screen scores',1.0e-12_dp)
    scr=mdd_screen(x,y1,top=1,unbiased=.true.)
    call require(scr%status==mdd_success.and.scr%unbiased,'U screen')
    call near(maxval(abs(scr%scores-[1.0_dp,1.0_dp,0.0_dp])),0.0_dp,1.0_dp,'U screen scores',1.0e-12_dp)
    x1=0.0_dp
    x1(n/2)=1.0_dp
    s=mdd_statistics_fast(x1,y1)
    call require(.not.s%unbiased_nondegenerate.and.s%mdd2_unbiased==0.0_dp,'singleton predictor')
    y1=0.0_dp
    y1(n/2)=1.0_dp
    s=mdd_statistics_fast(x(:,1),y1)
    call require(.not.s%unbiased_nondegenerate.and.s%mdd2_unbiased==0.0_dp,'singleton response')
    ! Near singleton responses and predictors: finite U normalization.
    do i=1,n
        y1(i)=1.0e-9_dp*sin(real(i,dp))
    end do
    y1(n/2)=1.0_dp
    s=mdd_statistics_fast(x(:,1),y1)
    call require(s%unbiased_nondegenerate.and.ieee_is_finite(s%mdc2_unbiased),'near singleton response')
    deallocate(x,y,x1,y1)
    ! Overflow is reported separately from dimensionless estimates.
    allocate(x1(100),y1(100),y(100,2))
    do i=1,100
        x1(i)=real(mod(i,2),dp)*scale(1.0_dp,500)
        y1(i)=x1(i)
    end do
    s=mdd_statistics_fast(x1,y1)
    call require(s%status==mdd_success.and.s%units_overflow.and.ieee_is_nan(s%mdd2),'fast units overflow')
    call near(s%mdc2,1.0_dp,1.0_dp,'fast units overflow correlation',1.0e-12_dp)
    y(:,1)=y1
    y(:,2)=y1
    fit=mddm_fit(x1,y,n_components=1)
    call require(fit%status==mdd_success.and.fit%units_overflow,'matrix units overflow')
    call require(ieee_is_nan(fit%eigenvalues(1)).and.all(ieee_is_finite(fit%scaled_matrix)), &
        'scaled matrix remains available')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    s=mdd_statistics_fast([nan,1.0_dp],[0.0_dp,1.0_dp])
    call require(s%status==mdd_invalid,'fast invalid NaN')
    fit=mddm_fit(x1,y,n_components=3)
    call require(fit%status==mdd_invalid,'invalid component count')
    fit=mddm_fit(x1,y,rtol=nan)
    call require(fit%status==mdd_invalid,'invalid tolerance')
    fit=mddm_fit(x1(:10),y)
    call require(fit%status==mdd_invalid,'matrix shape mismatch')
    scr=mdd_screen(y,y1,top=3)
    call require(scr%status==mdd_invalid,'invalid screen count')
    scr=mdd_screen(y(:3,:),y1(:3),unbiased=.true.)
    call require(scr%status==mdd_invalid,'short unbiased screen')
    write(*,'(a,i0,a,i0,a,i0,a,es12.4)') 'PASS: ',ns,' scalar + ',nm,' matrix datasets; ',checks, &
        ' checks; max scaled discrepancy ',err
contains
    subroutine require(ok,what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',what
            error stop 1
        end if
    end subroutine require
    subroutine near(a,b,sca,what,tol)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: sca
        character(len=*), intent(in) :: what
        real(dp), intent(in) :: tol
        real(dp) :: discrepancy
        if (ieee_is_nan(b)) then
            call require(ieee_is_nan(a),what)
            return
        end if
        discrepancy=abs(a-b)/max(abs(b),abs(sca),tiny(1.0_dp))
        if (.not.(discrepancy<=tol)) print *, 'actual, expected, scale, error: ',a,b,sca,discrepancy
        call require(discrepancy<=tol,what)
        err=max(err,discrepancy)
    end subroutine near
end program test_mddm
