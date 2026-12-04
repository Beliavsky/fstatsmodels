! SPDX-License-Identifier: MIT
program test_cuc
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_martingale_difference, only : vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, &
        vmddm_fit, lagged_vmddm_fit, vmddm_results, lagged_vmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    implicit none
    type(vecvmddm_results) :: v, other
    type(vmddm_results) :: vm
    type(lagged_vmddm_results) :: lv
    type(cuc_diagonalization_results) :: jd
    type(cuc_results) :: fit
    real(dp), allocatable :: x(:,:),y(:,:),terms(:,:,:),g(:,:),a(:,:,:),z(:,:),eig(:),ident(:,:),r(:,:), &
        b(:,:),large(:),qrot(:,:),tmp(:,:)
    real(dp) :: expected,bound,sc,err=0.0_dp,nan,t,ob,alt,theta
    integer :: io,nv,nd,nc,ic,n,p,q,k,joint,center,ex,nt,m,i,j,l,checks=0
    character(len=512) :: path
    path='test/fixtures/cuc_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nv,nd,nc
    do ic=1,nv
        read(io,*) n,p,q,center,k,joint,ex
        m=p*p
        nt=max(1,k)
        if (joint==1) nt=1
        allocate(x(n,q),y(n,p),terms(m,m,nt),g(m,m),b(p,p))
        read(io,*) x
        read(io,*) y
        read(io,*) terms
        read(io,*) bound
        g=sum(terms,dim=3)
        if (k==0) then
            v=vecvmddm_fit(scale(x,ex),scale(y,ex),center=center==1)
        else
            v=lagged_vecvmddm_fit(scale(y,ex),k,joint=joint==1,center=center==1)
        end if
        call require(v%status==mdd_success,'vec status')
        call require(v%nobs==n.and.v%nresponse==p.and.v%nterms==nt.and.v%max_lag==k,'metadata')
        call require(v%centered.eqv.(center==1),'centering')
        call require(v%joint.eqv.(joint==1),'joint')
        if (k==0) then
            call require(v%term_nobs(1)==n.and.v%ndim==q,'single alignment')
            call require(v%used_sort.eqv.(q==1),'single sort')
        else if (joint==1) then
            call require(v%term_nobs(1)==n-k.and.v%ndim==p*k,'joint alignment')
        else
            call require(all(v%term_nobs==[(n-j,j=1,k)]).and.v%ndim==p,'lag alignment')
        end if
        sc=max(maxval(abs(g)),1.0e-5_dp*bound,tiny(1.0_dp))
        call near(maxval(abs(scale(v%scaled_matrix,v%scale_exponent-5*ex)-g)),0.0_dp,sc,'dense matrix',2.0e-8_dp)
        call near(maxval(abs(scale(v%scaled_term_matrices,v%scale_exponent-5*ex)-terms)),0.0_dp, &
            sc,'dense terms',2.0e-8_dp)
        call near(maxval(abs(sum(v%scaled_term_matrices,dim=3)-v%scaled_matrix)),0.0_dp, &
            max(maxval(abs(v%scaled_matrix)),tiny(1.0_dp)),'common exponent')
        if (maxval(abs(g))>0.0_dp.and.exponent(maxval(abs(g)))+5*ex>1024) then
            call require(v%units_overflow.and.any(ieee_is_nan(v%matrix)),'overflow reporting')
        else if (abs(5*ex)<=900) then
            call require(.not.v%units_overflow,'ordinary units')
            call near(maxval(abs(scale(v%matrix,-5*ex)-g)),0.0_dp,sc,'physical matrix',2.0e-8_dp)
        end if
        ! The ordinary VMDDM is a partial trace of vecVMDDM (published identity).
        do i=1,p
            do j=1,p
                b(i,j)=0.0_dp
                do l=1,p
                    b(i,j)=b(i,j)+g((i-1)*p+l,(j-1)*p+l)
                end do
            end do
        end do
        if (k==0) then
            vm=vmddm_fit(x,y,center=center==1)
            call require(vm%status==mdd_success,'ordinary VMDDM status')
            call near(maxval(abs(vm%matrix-b)),0.0_dp,p*sc,'VMDDM contraction',2.0e-8_dp)
            if (q==1) then
                other=vecvmddm_fit(x(:,1),y,center=center==1)
                call require(other%status==mdd_success,'vector x interface')
                call near(maxval(abs(other%matrix-g)),0.0_dp,sc,'vector x matrix',2.0e-8_dp)
            end if
            if (p==1) then
                other=vecvmddm_fit(x,y(:,1),center=center==1)
                call require(other%status==mdd_success,'vector y interface')
                call near(maxval(abs(other%matrix-g)),0.0_dp,sc,'vector y matrix',2.0e-8_dp)
                if (q==1) then
                    other=vecvmddm_fit(x(:,1),y(:,1),center=center==1)
                    call require(other%status==mdd_success,'vector vector interface')
                    call near(maxval(abs(other%matrix-g)),0.0_dp,sc,'vector vector matrix',2.0e-8_dp)
                end if
            end if
        else
            lv=lagged_vmddm_fit(y,k,joint=joint==1,center=center==1)
            call require(lv%status==mdd_success,'lagged VMDDM status')
            call near(maxval(abs(lv%matrix-b)),0.0_dp,p*sc,'lagged contraction',2.0e-8_dp)
            if (p==1) then
                other=lagged_vecvmddm_fit(y(:,1),k,joint=joint==1,center=center==1)
                call require(other%status==mdd_success,'scalar lag interface')
                call near(maxval(abs(other%matrix-g)),0.0_dp,sc,'scalar lag matrix',2.0e-8_dp)
            end if
        end if
        deallocate(x,y,terms,g,b)
    end do
    do ic=1,nd
        read(io,*) p,m,ex
        allocate(a(p,p,m),ident(p,p))
        read(io,*) a
        read(io,*) expected
        call identity(ident)
        jd=cuc_joint_diagonalize(scale(a,ex),max_sweeps=200,tol=1.0e-10_dp)
        call require(jd%status==mdd_success,'joint diagonalization status')
        call require(jd%converged,'joint diagonalization converged')
        sc=sum(a*a)
        call near(maxval(abs(matmul(transpose(jd%rotation),jd%rotation)-ident)),0.0_dp,1.0_dp,'rotation')
        call near(scale(jd%scaled_initial_objective,jd%scale_exponent-2*ex),offdiag(a),sc,'initial objective')
        call near(scale(jd%scaled_objective,jd%scale_exponent-2*ex),expected,sc,'global objective',2.0e-9_dp)
        call near(jd%offdiag_fraction,2.0_dp*expected/sc,1.0_dp,'offdiag fraction',2.0e-9_dp)
        do j=1,m
            call near(maxval(abs(scale(jd%scaled_diagonalized(:,:,j),jd%scale_exponent/2-ex)- &
                matmul(transpose(jd%rotation),matmul(a(:,:,j),jd%rotation)))),0.0_dp,sqrt(sc),'rotated matrix')
        end do
        deallocate(a,ident)
    end do
    do ic=1,nc
        read(io,*) n,p,k,joint,center,ex
        m=p*p
        allocate(y(n,p),z(n,p),g(m,m),eig(p),ident(p,p),r(n,p),qrot(p,p),tmp(p,p))
        read(io,*) y
        read(io,*) z
        read(io,*) g
        read(io,*) eig
        read(io,*) expected
        fit=cuc_fit(scale(y,ex),k,joint=joint==1,center=center==1,tol=1.0e-9_dp,max_sweeps=200)
        call require(fit%status==mdd_success,'CUC status')
        call require(fit%converged,'CUC converged')
        call require(fit%covariance_rank==p,'covariance rank')
        call identity(ident)
        r=y
        if (center==1) r=r-spread(sum(y,dim=1)/real(n,dp),1,n)
        call near(maxval(abs(scale(fit%scaled_covariance_eigenvalues,2*(fit%data_exponent-ex))-eig)), &
            0.0_dp,maxval(eig),'covariance eigenvalues')
        call near(maxval(abs(matmul(transpose(fit%whitened),fit%whitened)/real(n,dp)-ident)),0.0_dp,1.0_dp, &
            'whitening',1.0e-8_dp)
        call near(maxval(abs(fit%whitened-z)),0.0_dp,maxval(abs(z)),'independent whitening',1.0e-8_dp)
        call near(maxval(abs(fit%divergence%matrix-g)),0.0_dp,max(maxval(abs(g)),tiny(1.0_dp)), &
            'independent cumulative divergence',2.0e-8_dp)
        call near(maxval(abs(matmul(transpose(fit%scores),fit%scores)/real(n,dp)-ident)),0.0_dp,1.0_dp, &
            'component covariance',1.0e-8_dp)
        call near(maxval(abs(matmul(fit%scores,scale(fit%scaled_mixing,fit%data_exponent-ex))-r)), &
            0.0_dp,maxval(abs(r)),'reconstruction',1.0e-8_dp)
        call near(maxval(abs(matmul(r,scale(fit%scaled_unmixing,ex-fit%data_exponent))-fit%scores)), &
            0.0_dp,maxval(abs(fit%scores)),'unmixing',1.0e-8_dp)
        sc=max(maxval(abs(g)),tiny(1.0_dp))
        ob=objective(g,fit%rotation)
        call near(fit%objective,ob,sc,'quadratic objective',2.0e-8_dp)
        call near(fit%initial_objective,objective(g,ident),sc,'identity objective',2.0e-8_dp)
        call require(fit%objective<=fit%initial_objective+1.0e-8_dp*sc,'objective decreases')
        if (expected>=0.0_dp) call near(ob,expected,sc,'two-dimensional global objective',2.0e-8_dp)
        ! Independent coordinate stationarity check: no nearby or large
        ! coordinate-plane perturbation should lower the objective materially.
        do i=1,p-1
            do j=i+1,p
                do l=1,8
                    theta=real(l-4,dp)*acos(-1.0_dp)/16.0_dp
                    qrot=fit%rotation
                    qrot(:,i)=cos(theta)*fit%rotation(:,i)+sin(theta)*fit%rotation(:,j)
                    qrot(:,j)=-sin(theta)*fit%rotation(:,i)+cos(theta)*fit%rotation(:,j)
                    alt=objective(g,qrot)
                    call require(alt>=ob-1.0e-8_dp*sc,'coordinatewise stationarity')
                end do
            end do
        end do
        deallocate(y,z,g,eig,ident,r,qrot,tmp)
    end do
    close(io)
    ! Known exact large-sample formula: x in {0,1}, y in {0,2}.
    allocate(large(100000))
    large(:50000)=0.0_dp
    large(50001:)=2.0_dp
    v=vecvmddm_fit(large/2.0_dp,large)
    call require(v%status==mdd_success.and.v%used_sort,'large sorted path')
    call near(v%matrix(1,1),2.0_dp,1.0_dp,'closed form 100000')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    v=vecvmddm_fit([0.0_dp,nan],[1.0_dp,2.0_dp])
    call require(v%status==mdd_invalid,'nonfinite predictor')
    v=vecvmddm_fit([0.0_dp,1.0_dp],[1.0_dp])
    call require(v%status==mdd_invalid,'mismatched lengths')
    v=lagged_vecvmddm_fit([0.0_dp,1.0_dp,2.0_dp],2)
    call require(v%status==mdd_invalid,'invalid lag')
    v=vecvmddm_fit([0.0_dp,1.0_dp],spread([0.0_dp,1.0_dp],2,17))
    call require(v%status==mdd_budget,'dimension budget')
    jd=cuc_joint_diagonalize(reshape([1.0_dp,2.0_dp,0.0_dp,1.0_dp],[2,2,1]))
    call require(jd%status==mdd_invalid,'nonsymmetric matrices')
    jd=cuc_joint_diagonalize(reshape([1.0_dp,0.0_dp,0.0_dp,2.0_dp],[2,2,1]))
    call require(jd%status==mdd_success.and.jd%converged.and.jd%sweeps==0,'already diagonal')
    fit=cuc_fit(spread([0.0_dp,1.0_dp,2.0_dp,3.0_dp],2,2),1)
    call require(fit%status==mdd_degenerate.and.fit%covariance_rank==1,'singular covariance')
    fit=cuc_fit(reshape([0.0_dp,1.0_dp,2.0_dp,3.0_dp],[4,1]),1,rtol=1.0_dp)
    call require(fit%status==mdd_invalid,'invalid covariance tolerance')
    print '(a,i0,a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nv,' vecVMDDM, ',nd,' diagonalization, ',nc, &
        ' CUC cases; checks=',checks,' maximum scaled discrepancy=',err
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',ic,': ',label
            error stop 1
        end if
    end subroutine require
    subroutine near(a,b,sc,label,tol)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: sc
        character(len=*), intent(in) :: label
        real(dp), intent(in), optional :: tol
        real(dp) :: limit,diff
        limit=2.0e-10_dp
        if (present(tol)) limit=tol
        diff=abs(a-b)/sc
        err=max(err,diff)
        if (.not.(diff<=limit)) print *, 'actual expected scale difference:',a,b,sc,diff
        call require(diff<=limit,label)
    end subroutine near
    subroutine identity(a)
        real(dp), intent(out) :: a(:,:)
        integer :: i
        a=0.0_dp
        do i=1,size(a,1)
            a(i,i)=1.0_dp
        end do
    end subroutine identity
    real(dp) function offdiag(a) result(o)
        real(dp), intent(in) :: a(:,:,:)
        integer :: i,j
        o=0.0_dp
        do j=2,size(a,1)
            do i=1,j-1
                o=o+sum(a(i,j,:)**2)
            end do
        end do
    end function offdiag
    real(dp) function objective(g,q) result(o)
        real(dp), intent(in) :: g(:,:)
        real(dp), intent(in) :: q(:,:)
        real(dp) :: v(size(q,1)**2)
        integer :: i,j,k,p
        p=size(q,1)
        o=0.0_dp
        do j=2,p
            do i=1,j-1
                do k=1,p
                    v((k-1)*p+1:k*p)=q(:,i)*q(k,j)
                end do
                o=o+dot_product(v,matmul(g,v))
            end do
        end do
    end function objective
end program test_cuc
