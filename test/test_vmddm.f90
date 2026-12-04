! SPDX-License-Identifier: MIT
program test_vmddm
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
    use statsmodels_martingale_difference, only : vmddm_fit, vmddm_results, mdd_statistics_fast, mdd_results, &
        mdd_success, mdd_invalid, mdd_budget
    implicit none
    type(vmddm_results) :: fit, other
    type(mdd_results) :: s
    real(dp), allocatable :: x(:,:), y(:,:), a(:,:), cov(:,:), eig(:), v(:,:), r(:,:), ident(:,:), xx(:), yy(:)
    real(dp) :: err=0.0_dp, bound, sca, sc_cov, nan, expected, tol
    real(dp) :: q(2,2), yrot(8,2), xc(8), yc(8,2), nearx(8,2), z(8)
    integer :: io, ns, c, n, p, m, centered, ex, ey, nc, rank, eunit, j, checks=0
    character(len=512) :: path
    path = 'test/fixtures/vmddm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) ns
    do c=1,ns
        read(io,*) n,p,m,centered,ex,ey,nc,rank
        allocate(x(n,p),y(n,m),a(m,m),cov(m,m),eig(m),ident(m,m))
        read(io,*) x
        read(io,*) y
        read(io,*) a
        read(io,*) cov
        read(io,*) eig
        read(io,*) bound
        fit=vmddm_fit(scale(x,ex),scale(y,ey),n_components=nc,center=centered==1)
        call require(fit%status==mdd_success,'matrix status')
        call require(fit%nobs==n.and.fit%ndim==p.and.fit%nresponse==m,'metadata')
        call require(fit%centered.eqv.(centered==1),'center metadata')
        call require(fit%used_sort.eqv.(p==1),'algorithm')
        call require(fit%n_components==nc,'dimension')
        if (rank>=0) call require(fit%rank==rank,'rank')
        call require(all(shape(fit%matrix)==[m,m]),'matrix shape')
        call require(all(shape(fit%scores)==[n,nc]),'scores shape')
        eunit=ex+4*ey
        sca=max(maxval(abs(a)),1.0e-5_dp*bound,tiny(1.0_dp))
        tol=2.0e-10_dp
        ! Dense long-double reference may lose relative precision on
        ! nearly constant outer products; comparison still uses their scale.
        if (maxval(abs(y-1.0_dp)) < 1.0e-5_dp.and.centered==0) tol=2.0e-8_dp
        call near(maxval(abs(scale(fit%scaled_matrix,fit%scale_exponent-eunit)-a)), &
            0.0_dp,sca,'scaled matrix',tol)
        call near(maxval(abs(scale(fit%scaled_eigenvalues,fit%scale_exponent-eunit)-eig)), &
            0.0_dp,sca,'scaled eigenvalues',tol)
        sc_cov=max(maxval(abs(cov)),tiny(1.0_dp))
        call near(maxval(abs(scale(fit%scaled_second_moment,fit%second_moment_exponent-2*ey)-cov)), &
            0.0_dp,sc_cov,'second moment')
        call near(maxval(abs(scale(fit%second_moment,-2*ey)-cov)),0.0_dp,sc_cov,'physical second moment')
        if (maxval(abs(a)) > 0.0_dp.and.exponent(maxval(abs(a)))+eunit > 1024) then
            call require(fit%units_overflow,'overflow flag')
            call require(any(ieee_is_nan(fit%matrix)),'overflow matrix')
        else if (eunit >= -950 .and. eunit <= 950) then
            call require(.not.fit%units_overflow,'finite physical units')
            call near(maxval(abs(scale(fit%matrix,-eunit)-a)),0.0_dp,sca,'physical matrix',tol)
            call near(maxval(abs(scale(fit%eigenvalues,-eunit)-eig)),0.0_dp,sca,'physical eigenvalues',tol)
        end if
        ident=0.0_dp
        do j=1,m
            ident(j,j)=1.0_dp
        end do
        call near(maxval(abs(matmul(transpose(fit%eigenvectors),fit%eigenvectors)-ident)), &
            0.0_dp,1.0_dp,'orthogonal eigenvectors')
        v=matmul(fit%eigenvectors*spread(scale(fit%scaled_eigenvalues,fit%scale_exponent-eunit),1,m), &
            transpose(fit%eigenvectors))
        call near(maxval(abs(v-a)),0.0_dp,sca,'eigen reconstruction',tol)
        if (nc>0) then
            r=y
            if (centered==1) then
                r=r-spread(r(1,:),1,n)
                r=r-spread(sum(r,dim=1)/real(n,dp),1,n)
            end if
            v=matmul(r,fit%loadings)
            call near(maxval(abs(scale(fit%scores,-ey)-v)),0.0_dp, &
                max(maxval(abs(r)),tiny(1.0_dp)),'scores')
        end if
        if (p==1.and.m==1) then
            other=vmddm_fit(scale(x(:,1),ex),scale(y(:,1),ey),center=centered==1)
        else if (p==1) then
            other=vmddm_fit(scale(x(:,1),ex),scale(y,ey),center=centered==1)
        else if (m==1) then
            other=vmddm_fit(scale(x,ex),scale(y(:,1),ey),center=centered==1)
        else
            other=vmddm_fit(scale(x,ex),scale(y,ey),center=centered==1)
        end if
        call require(other%status==mdd_success.and.other%n_components==other%rank,'overload and default rank')
        call near(maxval(abs(scale(other%scaled_matrix,other%scale_exponent-eunit)-a)),0.0_dp,sca,'overload',tol)
        if (p==1.and.m==1.and.eunit>=-950.and.eunit<=950.and.centered==0) then
            s=mdd_statistics_fast(x(:,1),y(:,1)**2)
            call require(s%status==mdd_success,'ordinary MDD status')
            call near(scale(fit%matrix(1,1),-eunit),s%mdd2,sca,'scalar squared-response MDD',tol)
        end if
        deallocate(x,y,a,cov,eig,ident)
    end do
    close(io)
    c=ns+1
    ! Conditional covariance changes while both marginal squares are constant.
    xc=[0.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp]
    yc(:,1)=[1.0_dp,-1.0_dp,1.0_dp,-1.0_dp,1.0_dp,-1.0_dp,1.0_dp,-1.0_dp]
    yc(:,2)=yc(:,1)
    yc(5:,2)=-yc(5:,2)
    fit=vmddm_fit(xc,yc)
    call require(fit%status==mdd_success.and.fit%rank==2,'covariance-only dependence')
    q=0.0_dp
    q(1,1)=0.5_dp
    q(2,2)=0.5_dp
    call near(maxval(abs(fit%matrix-q)),0.0_dp,1.0_dp,'covariance-only exact result')
    ! Orthogonal transformation of the response must transform the VMDDM.
    q=reshape([0.6_dp,0.8_dp,-0.8_dp,0.6_dp],[2,2])
    yc(:,2)=yc(:,2)*3.0_dp+yc(:,1)
    fit=vmddm_fit(xc,yc)
    yrot=matmul(yc,q)
    other=vmddm_fit(xc,yrot)
    call require(fit%status==mdd_success.and.other%status==mdd_success,'rotation status')
    v=matmul(transpose(q),matmul(fit%matrix,q))
    call near(maxval(abs(other%matrix-v)),0.0_dp,maxval(abs(v)),'orthogonal equivariance')
    other=vmddm_fit(xc+17.0_dp,yc,center=.true.)
    call require(other%status==mdd_success,'centered status')
    v=other%matrix
    other=vmddm_fit(xc,spread([2.0_dp**40,-2.0_dp**39],1,8)+yc,center=.true.)
    call require(other%status==mdd_success,'large offset status')
    call near(maxval(abs(other%matrix-v)),0.0_dp,maxval(abs(v)),'translation invariance')
    ! For known-zero residuals a translation is NOT an invariance.
    fit=vmddm_fit(xc,xc)
    other=vmddm_fit(xc,xc+3.0_dp)
    call require(other%status==mdd_success.and.abs(other%matrix(1,1)-fit%matrix(1,1))>0.1_dp,'zero mean convention')
    ! General-distance exact null with identical conditional second moments.
    nearx(:,1)=xc
    nearx(:,2)=2.0_dp*xc
    yc(:,1)=[1.0_dp,-1.0_dp,1.0_dp,-1.0_dp,1.0_dp,-1.0_dp,1.0_dp,-1.0_dp]
    yc(:,2)=[1.0_dp,-1.0_dp,-1.0_dp,1.0_dp,1.0_dp,-1.0_dp,-1.0_dp,1.0_dp]
    other=vmddm_fit(nearx,yc)
    call require(other%status==mdd_success.and.other%rank==0,'exact conditional covariance independence')
    ! Very small variations of squared responses around a nonzero constant.
    z=1.0_dp
    z(5:)=1.0_dp+2.0_dp**(-45)
    fit=vmddm_fit(xc,z)
    expected=0.125_dp*(2.0_dp**(-44)+2.0_dp**(-90))**2
    call require(fit%status==mdd_success,'small variation status')
    call near(fit%matrix(1,1),expected,expected,'small variation accurate difference')
    ! Extreme response units: report valid scaled values even if raw overflow.
    fit=vmddm_fit(xc,scale(z,900))
    call require(fit%status==mdd_success.and.fit%units_overflow,'extreme overflow status')
    call require(ieee_is_nan(fit%matrix(1,1)).and.ieee_is_nan(fit%second_moment(1,1)),'extreme overflow NaN')
    call near(scale(fit%scaled_matrix(1,1),fit%scale_exponent-3600),expected,expected,'extreme scaled result')
    fit=vmddm_fit(xc,scale(z,-900))
    call require(fit%status==mdd_success.and..not.fit%units_overflow,'extreme underflow status')
    call require(fit%matrix(1,1)==0.0_dp,'underflow raw matrix')
    call near(scale(fit%scaled_matrix(1,1),fit%scale_exponent+3600),expected,expected,'underflow scaled result')
    ! Large sorted sample with a known exact result, including rank-one matrix.
    n=100000
    allocate(xx(n),yy(n))
    xx(:n/2)=0.0_dp
    xx(n/2+1:)=1.0_dp
    yy(:n/2)=1.0_dp
    yy(n/2+1:)=2.0_dp
    do j=2,n,2
        yy(j)=-yy(j)
    end do
    fit=vmddm_fit(xx,yy)
    call require(fit%status==mdd_success.and.fit%used_sort,'large scalar sample')
    call near(fit%matrix(1,1),1.125_dp,1.125_dp,'large scalar exact value')
    allocate(y(n,3))
    y(:,1)=yy
    y(:,2)=2.0_dp*yy
    y(:,3)=-3.0_dp*yy
    other=vmddm_fit(xx,y)
    call require(other%status==mdd_success.and.other%rank==1,'large matrix response')
    v=spread([1.0_dp,2.0_dp,-3.0_dp],1,3)*spread([1.0_dp,2.0_dp,-3.0_dp],2,3)
    v=v*(14.0_dp*1.125_dp)
    call near(maxval(abs(other%matrix-v)),0.0_dp,maxval(abs(v)),'large rank-one matrix')
    ! Invalid input and deterministic resource guards.
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=vmddm_fit(xc,zc_bad())
    call require(fit%status==mdd_invalid,'nonfinite data')
    fit=vmddm_fit(xc,xc(:7))
    call require(fit%status==mdd_invalid,'length mismatch')
    fit=vmddm_fit(xc(:1),xc(:1))
    call require(fit%status==mdd_invalid,'short sample')
    fit=vmddm_fit(xc,xc,n_components=-1)
    call require(fit%status==mdd_invalid,'negative dimension')
    fit=vmddm_fit(xc,xc,n_components=2)
    call require(fit%status==mdd_invalid,'too many components')
    fit=vmddm_fit(xc,xc,rtol=nan)
    call require(fit%status==mdd_invalid,'nonfinite tolerance')
    fit=vmddm_fit(xc,xc,rtol=1.0_dp)
    call require(fit%status==mdd_invalid,'invalid tolerance')
    fit=vmddm_fit(spread(xx,2,2),yy)
    call require(fit%status==mdd_budget,'quadratic work guard')
    fit=vmddm_fit(xc,spread(xc,2,129))
    call require(fit%status==mdd_budget,'dimension guard')
    print '(a,i0,a,i0,a,es12.5)', 'PASS: ',ns,' dense VMDDM datasets; ',checks,' checks; max scaled error ',err
contains
    function zc_bad() result(bad)
        real(dp) :: bad(8)
        bad=xc
        bad(1)=nan
    end function zc_bad

    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',label
            error stop 1
        end if
        checks=checks+1
    end subroutine require

    subroutine near(actual,ref,scale_value,label,tolerance)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: ref
        real(dp), intent(in) :: scale_value
        character(len=*), intent(in) :: label
        real(dp), intent(in), optional :: tolerance
        real(dp) :: e,t
        t=2.0e-10_dp
        if (present(tolerance)) t=tolerance
        e=abs(actual-ref)/max(scale_value,tiny(1.0_dp))
        if (.not.ieee_is_finite(e).or.e>t) then
            print *, 'Actual, reference, scale, error, tolerance:',actual,ref,scale_value,e,t
            call require(.false.,label)
        end if
        err=max(err,e)
        checks=checks+1
    end subroutine near
end program test_vmddm
