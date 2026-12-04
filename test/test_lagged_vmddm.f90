! SPDX-License-Identifier: MIT
program test_lagged_vmddm
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
    use statsmodels_martingale_difference, only : lagged_vmddm_fit, lagged_vmddm_results, &
        vmddm_fit, vmddm_results, mdd_success, mdd_invalid, mdd_budget
    implicit none
    type(lagged_vmddm_results) :: fit, other
    type(vmddm_results) :: single
    real(dp), allocatable :: y(:,:), a(:,:), eig(:), terms(:,:,:), r(:,:), v(:,:), ident(:,:), z(:)
    real(dp) :: err=0.0_dp, bound, sca, nan, tol, ridge
    real(dp) :: small(8), q(2,2), yy(12,2)
    integer :: io, ns, c, n, p, lag, joint, centered, ex, method, nc, rmax, rank, nt, j, checks=0
    integer :: modes(0:3)=0
    character(len=512) :: path
    path='test/fixtures/lagged_vmddm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) ns
    do c=1,ns
        read(io,*) n,p,lag,joint,centered,ex,method,nc,rmax,rank
        read(io,*) ridge,bound
        nt=lag
        if (joint==1) nt=1
        allocate(y(n,p),a(p,p),eig(p),terms(p,p,nt),ident(p,p))
        read(io,*) y
        read(io,*) a
        read(io,*) eig
        read(io,*) terms
        select case (method)
        case (0)
            fit=lagged_vmddm_fit(scale(y,ex),lag,n_components=nc,joint=joint==1,center=centered==1)
        case (1)
            fit=lagged_vmddm_fit(scale(y,ex),lag,joint=joint==1,center=centered==1)
        case (2)
            fit=lagged_vmddm_fit(scale(y,ex),lag,joint=joint==1,center=centered==1,rank_method='ratio',max_rank=rmax)
        case (3)
            fit=lagged_vmddm_fit(scale(y,ex),lag,joint=joint==1,center=centered==1,rank_method='regularized', &
                max_rank=rmax,ridge=ridge)
        end select
        modes(method)=modes(method)+1
        call require(fit%status==mdd_success,'fit status')
        call require(fit%nobs==n.and.fit%nresponse==p.and.fit%max_lag==lag.and.fit%nterms==nt,'metadata')
        call require(fit%joint.eqv.(joint==1),'joint metadata')
        call require(fit%centered.eqv.(centered==1),'centered metadata')
        call require(fit%used_sort.eqv.(p==1.and.(joint==0.or.lag==1)),'algorithm')
        if (joint==1) then
            call require(fit%ndim==p*lag.and.fit%term_nobs(1)==n-lag,'joint sample alignment')
        else
            call require(fit%ndim==p.and.all(fit%term_nobs==[(n-j,j=1,lag)]),'pairwise sample alignment')
        end if
        call require(fit%n_components==nc,'selected rank')
        if (rank>=0) call require(fit%rank==rank,'numerical rank')
        if (method>=2) then
            call require(fit%selection%status==mdd_success.and.fit%selection%rank==nc,'selection result')
            call require(fit%selection%max_rank==rmax,'maximum rank')
        end if
        call require(all(shape(fit%loadings)==[p,nc]).and.all(shape(fit%scores)==[n,nc]),'retained shapes')
        call require(all(shape(fit%remainder_loadings)==[p,p-nc]).and. &
            all(shape(fit%remainder_scores)==[n,p-nc]),'remainder shapes')
        sca=max(maxval(abs(a)),1.0e-5_dp*bound,tiny(1.0_dp))
        tol=2.0e-10_dp
        if (maxval(abs(y-1.0_dp))<1.0e-5_dp.and.centered==0) tol=2.0e-8_dp
        call near(maxval(abs(scale(fit%scaled_matrix,fit%scale_exponent-5*ex)-a)),0.0_dp,sca,'matrix',tol)
        call near(maxval(abs(scale(fit%scaled_eigenvalues,fit%scale_exponent-5*ex)-eig)),0.0_dp,sca,'eigenvalues',tol)
        call near(maxval(abs(scale(fit%scaled_term_matrices,fit%scale_exponent-5*ex)-terms)), &
            0.0_dp,sca,'individual term matrices',tol)
        call near(maxval(abs(sum(fit%scaled_term_matrices,dim=3)-fit%scaled_matrix)), &
            0.0_dp,max(maxval(abs(fit%scaled_matrix)),tiny(1.0_dp)),'term sum')
        if (maxval(abs(a))>0.0_dp.and.exponent(maxval(abs(a)))+5*ex>1024) then
            call require(fit%units_overflow.and.any(ieee_is_nan(fit%matrix)),'overflow metadata')
        else if (abs(5*ex)<=900) then
            call require(.not.fit%units_overflow,'finite units')
            call near(maxval(abs(scale(fit%matrix,-5*ex)-a)),0.0_dp,sca,'physical matrix',tol)
            call near(maxval(abs(scale(fit%term_matrices,-5*ex)-terms)),0.0_dp,sca,'physical terms',tol)
        end if
        ident=0.0_dp
        do j=1,p
            ident(j,j)=1.0_dp
        end do
        call near(maxval(abs(matmul(transpose(fit%eigenvectors),fit%eigenvectors)-ident)),0.0_dp,1.0_dp,'orthogonality')
        v=matmul(fit%eigenvectors*spread(scale(fit%scaled_eigenvalues,fit%scale_exponent-5*ex),1,p), &
            transpose(fit%eigenvectors))
        call near(maxval(abs(v-a)),0.0_dp,sca,'spectral reconstruction',tol)
        r=y
        if (centered==1) then
            r=r-spread(r(1,:),1,n)
            r=r-spread(sum(r,dim=1)/real(n,dp),1,n)
        end if
        if (nc>0) then
            call near(maxval(abs(scale(fit%scores,-ex)-matmul(r,fit%loadings))), &
                0.0_dp,max(maxval(abs(r)),tiny(1.0_dp)),'retained scores')
        end if
        if (nc<p) then
            call near(maxval(abs(scale(fit%remainder_scores,-ex)-matmul(r,fit%remainder_loadings))), &
                0.0_dp,max(maxval(abs(r)),tiny(1.0_dp)),'remaining scores')
        end if
        v=matmul(scale(fit%scores,-ex),transpose(fit%loadings))+ &
            matmul(scale(fit%remainder_scores,-ex),transpose(fit%remainder_loadings))
        call near(maxval(abs(v-r)),0.0_dp,max(maxval(abs(r)),tiny(1.0_dp)),'full response reconstruction')
        if (p==1) then
            other=lagged_vmddm_fit(scale(y(:,1),ex),lag,n_components=nc,joint=joint==1,center=centered==1)
            call require(other%status==mdd_success,'vector overload')
            call near(maxval(abs(scale(other%scaled_matrix,other%scale_exponent-5*ex)-a)),0.0_dp,sca,'vector matrix',tol)
        end if
        deallocate(y,a,eig,terms,ident)
    end do
    close(io)
    c=ns+1
    ! Large balanced sample: lag one switches between 1 and 2, with equal
    ! frequencies. The squared-response MDD equals 2*(1/4)*(3/2)^2=1.125.
    n=100001
    allocate(z(n))
    z(1:n:2)=1.0_dp
    z(2:n:2)=2.0_dp
    fit=lagged_vmddm_fit(z,1,rank_method='ratio')
    call require(fit%status==mdd_success.and.fit%used_sort.and.fit%n_components==1,'large sorted scalar')
    call near(fit%matrix(1,1),1.125_dp,1.125_dp,'large closed form')
    other=lagged_vmddm_fit(z,1,joint=.true.,center=.true.)
    call require(other%status==mdd_success,'large centered joint scalar')
    single=vmddm_fit(z(:n-1),z(2:)-sum(z)/real(n,dp))
    call require(single%status==mdd_success,'one-term comparison status')
    call near(other%matrix(1,1),single%matrix(1,1),max(abs(single%matrix(1,1)),1.0e-9_dp),'full centering')
    ! Scaling by 2**e multiplies cumulative VMDDM by 2**(5e).
    small=[1.0_dp,2.0_dp,-1.0_dp,4.0_dp,0.0_dp,2.0_dp,1.0_dp,-2.0_dp]
    fit=lagged_vmddm_fit(small,3)
    call require(fit%status==mdd_success,'scale baseline')
    other=lagged_vmddm_fit(scale(small,900),3)
    call require(other%status==mdd_success.and.other%units_overflow.and.ieee_is_nan(other%matrix(1,1)),'extreme overflow')
    call near(scale(other%scaled_matrix(1,1),other%scale_exponent-4500),fit%matrix(1,1),fit%matrix(1,1),'scaled overflow')
    other=lagged_vmddm_fit(scale(small,-900),3)
    call require(other%status==mdd_success.and..not.other%units_overflow.and.other%matrix(1,1)==0.0_dp,'extreme underflow')
    call near(scale(other%scaled_matrix(1,1),other%scale_exponent+4500),fit%matrix(1,1),fit%matrix(1,1),'scaled underflow')
    ! Orthogonal equivariance: rotate responses and lag predictors together.
    do j=1,12
        yy(j,:)=[sin(real(j,dp)),cos(0.4_dp*real(j,dp))]*real(j,dp)
    end do
    q=reshape([0.6_dp,0.8_dp,-0.8_dp,0.6_dp],[2,2])
    fit=lagged_vmddm_fit(yy,3,joint=.true.)
    other=lagged_vmddm_fit(matmul(yy,q),3,joint=.true.)
    call require(fit%status==mdd_success.and.other%status==mdd_success,'rotation status')
    v=matmul(transpose(q),matmul(fit%matrix,q))
    call near(maxval(abs(other%matrix-v)),0.0_dp,maxval(abs(v)),'rotation')
    ! Identically constant outer products: exact zero-rank and full remainder.
    fit=lagged_vmddm_fit([1.0_dp,-1.0_dp,1.0_dp,-1.0_dp],2,rank_method='ratio')
    call require(fit%status==mdd_success.and.fit%n_components==0.and.fit%rank==0,'zero rank')
    call require(all(fit%matrix==0.0_dp).and.size(fit%remainder_scores,2)==1,'zero matrix')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    other=lagged_vmddm_fit(small,0)
    call require(other%status==mdd_invalid,'zero lag')
    other=lagged_vmddm_fit(small,7)
    call require(other%status==mdd_invalid,'large lag')
    other=lagged_vmddm_fit(small(:2),1)
    call require(other%status==mdd_invalid,'short series')
    other=lagged_vmddm_fit(small,1,n_components=2)
    call require(other%status==mdd_invalid,'component count')
    other=lagged_vmddm_fit(small,1,n_components=-1)
    call require(other%status==mdd_invalid,'negative component count')
    other=lagged_vmddm_fit(small,1,rank_method='bogus')
    call require(other%status==mdd_invalid,'unknown rank method')
    other=lagged_vmddm_fit(small,1,n_components=1,rank_method='ratio')
    call require(other%status==mdd_invalid,'conflicting selection options')
    other=lagged_vmddm_fit(small,1,rank_method='fixed')
    call require(other%status==mdd_invalid,'missing fixed count')
    other=lagged_vmddm_fit(small,1,rank_method='regularized',ridge=0.0_dp)
    call require(other%status==mdd_invalid,'invalid ridge')
    other=lagged_vmddm_fit(small,1,rank_method='ratio',max_rank=2)
    call require(other%status==mdd_invalid,'invalid rank bound')
    other=lagged_vmddm_fit(small,1,max_rank=1)
    call require(other%status==mdd_invalid,'rank bound without ratio method')
    other=lagged_vmddm_fit(small,1,rtol=nan)
    call require(other%status==mdd_invalid,'nonfinite tolerance')
    other=lagged_vmddm_fit([small,nan],1)
    call require(other%status==mdd_invalid,'nonfinite observations')
    other=lagged_vmddm_fit(spread(z,2,2),1)
    call require(other%status==mdd_budget,'quadratic operation guard')
    other=lagged_vmddm_fit(z,2,joint=.true.)
    call require(other%status==mdd_budget,'joint operation guard')
    other=lagged_vmddm_fit(spread(small,2,129),1)
    call require(other%status==mdd_budget,'dimension guard')
    print '(a,i0,a,4(i0,1x),a,i0,a,es12.5)', 'PASS: ',ns,' datasets, selection mode counts ',modes, &
        '; ',checks,' checks; max scaled error ',err
contains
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
            print *, 'Actual, reference, scale, discrepancy:',actual,ref,scale_value,e
            call require(.false.,label)
        end if
        err=max(err,e)
        call require(.true.,label)
    end subroutine near
end program test_lagged_vmddm
