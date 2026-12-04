! SPDX-License-Identifier: MIT
program test_glm_gaussian_ridge_scale
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use statsmodels, only: glm_gaussian_fit_regularized,glm_power_fit_regularized,glm_power_regularized_results
    implicit none
    type(glm_power_regularized_results) :: fit,other
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),a(:),start(:),b(:),mu(:), &
        design(:,:),eta(:),der(:),g(:),ones(:)
    integer, allocatable :: idx(:)
    real(dp) :: stats(6),maxerr,ratio,ss,xx(6,2),yy(6),aa(2)
    integer :: id,lid,n,k,ins,aut,rep,i,j,u,ncases,checks,reps,autos,scalar_checks,rank_cases,nr,pos
    character(len=20) :: link
    checks=0; reps=0; autos=0; scalar_checks=0; rank_cases=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_gaussian_ridge_scale_reference.dat',status='old',action='read')
    read(u,*) ncases
    do id=1,ncases
        read(u,*) lid,n,k,ins,aut,rep
        select case(lid)
        case(0); link='identity'
        case(1); link='log'
        case default; link='inverse'
        end select
        allocate(y(n),x(n,k-ins),off(n),expo(n),fw(n),vw(n),a(k),start(k),b(k),mu(n),design(n,k),ones(n))
        read(u,*) y
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) b
        read(u,*) mu
        read(u,*) stats
        if (ins==1) then
            design(:,1)=1.0_dp; design(:,2:)=x
        else
            design=x
        end if
        ones=1.0_dp
        fit=run(y,x,off,expo,fw,vw,a,start)
        call verify(fit)
        ! Upstream's score, independently from the optimizer's diagnostic.
        eta=matmul(design,fit%params)+off+log(expo)
        select case(lid)
        case(0); der=ones
        case(1); der=exp(eta)
        case default; der=-1.0_dp/eta**2
        end select
        g=matmul(transpose(design),fw*vw*(fit%fittedvalues-y)*der)/(real(n,dp)*fit%scale)+a*fit%params
        call check(maxval(abs(g)),0.0_dp,2.0e-9_dp,'upstream score residual')
        call check(fit%regularization%kkt_inf_norm,maxval(abs(g)),1.0e-12_dp,'reported KKT')
        if (abs(stats(1)-(sum(fw)-real(k,dp)))>0.5_dp) rank_cases=rank_cases+1
        ! Verify the equivalent fixed-scale score solution and preserve old default.
        other=glm_gaussian_fit_regularized(y,x,alpha_vector=a,l1_wt=0.0_dp,scale=fit%scale, &
            add_intercept=ins==1,offset=off+log(expo),start_params=fit%params,link=link, &
            freq_weights=fw,var_weights=vw,tol=1.0e-9_dp)
        if (other%status/=0.or.other%estimates_penalty_scale) error stop 'fixed-scale equivalence failed'
        call check_vec(other%params,b,2.0e-7_dp,'fixed scale coefficients')
        if (aut==1) then
            other=run(y,x,off,expo,fw,vw,a)
            call verify(other); autos=autos+1
        end if
        ! Uniform scaling of analytic weights changes Pearson scale but not the ridge score.
        other=run(y,x,off,expo,fw,3.5_dp*vw,a,start)
        if (other%status/=0) error stop 'analytic weight scaling failed'
        call check_vec(other%params,b,2.0e-7_dp,'analytic weight scaling coefficients')
        call check(other%scale,3.5_dp*stats(2),2.0e-7_dp,'analytic weight scaling dispersion')
        if (rep==1) then
            nr=sum(nint(fw)); allocate(idx(nr)); pos=0
            do i=1,n
                do j=1,nint(fw(i))
                    pos=pos+1; idx(pos)=i
                end do
            end do
            ratio=real(n,dp)/real(nr,dp)
            other=run(y(idx),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,nr),vw(idx),ratio*a,start)
            if (other%status/=0) error stop 'row replication failed'
            call check_vec(other%params,b,2.0e-7_dp,'replicated coefficients')
            call check(other%scale,stats(2),2.0e-7_dp,'replicated dispersion')
            call check(other%df_resid,stats(1),1.0e-12_dp,'replicated df')
            deallocate(idx); reps=reps+1
        end if
        if (all(a==a(1))) then
            other=glm_power_fit_regularized(y,x,'gaussian',alpha=a(1),l1_wt=0.0_dp, &
                add_intercept=ins==1,offset=off+log(expo),start_params=start,link=link, &
                freq_weights=fw,var_weights=vw,estimate_scale=.true.,tol=1.0e-9_dp)
            call verify(other); scalar_checks=scalar_checks+1
        end if
        deallocate(y,x,off,expo,fw,vw,a,start,b,mu,design,ones,eta,der,g)
    end do
    close(u)
    ! Input and degeneracy checks.
    xx(:,1)=1.0_dp; xx(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp]
    yy=[1.0_dp,2.0_dp,0.9_dp,2.5_dp,2.0_dp,3.2_dp]; aa=0.1_dp
    other=glm_gaussian_fit_regularized(yy,xx,alpha_vector=aa,l1_wt=0.0_dp,estimate_scale=.true.,scale=1.0_dp)
    if (other%status==0) error stop 'fixed/estimated conflict accepted'
    other=glm_gaussian_fit_regularized(yy,xx,alpha_vector=aa,l1_wt=0.5_dp,estimate_scale=.true.)
    if (other%status==0) error stop 'nonridge estimate accepted'
    other=glm_gaussian_fit_regularized(yy,xx,alpha_vector=aa,estimate_scale=.true.)
    if (other%status==0) error stop 'missing l1_wt accepted'
    other=glm_gaussian_fit_regularized(yy,xx,alpha_vector=aa,l1_wt=0.0_dp,estimate_scale=.true.,refit=.true.)
    if (other%status==0) error stop 'unsupported ridge refit accepted'
    other=glm_gaussian_fit_regularized(yy,xx,alpha_vector=aa,l1_wt=0.0_dp,estimate_scale=.true., &
        freq_weights=spread(0.25_dp,1,6))
    if (other%status==0) error stop 'nonpositive residual df accepted'
    other=glm_gaussian_fit_regularized(xx(:,1),xx,alpha_vector=aa,l1_wt=0.0_dp,estimate_scale=.true., &
        start_params=[1.0_dp,0.0_dp])
    if (other%status==0) error stop 'perfect fit accepted'
    other=glm_power_fit_regularized(yy,xx,'gamma',alpha_vector=aa,l1_wt=0.0_dp,estimate_scale=.true.)
    if (other%status==0) error stop 'non-Gaussian estimate accepted'
    print '(a,i0,a,i0,a,es12.5)', 'Gaussian estimated-scale ridge: ',ncases,' references, ',checks, &
        ' comparisons; max scaled error=',maxerr
    print '(a,i0,a,i0,a,i0,a,i0)', 'Replication=',reps,', automatic starts=',autos, &
        ', scalar/generic=',scalar_checks,', rank-deficient=',rank_cases
contains
    function run(y,x,off,expo,fw,vw,a,start) result(f)
        real(dp), intent(in) :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),a(:)
        real(dp), intent(in), optional :: start(:)
        type(glm_power_regularized_results) :: f
        if (link=='log') then
            f=glm_gaussian_fit_regularized(y,x,alpha_vector=a,l1_wt=0.0_dp,add_intercept=ins==1, &
                offset=off,exposure=expo,start_params=start,link=link,freq_weights=fw,var_weights=vw, &
                estimate_scale=.true.,tol=1.0e-9_dp,max_iter=1000)
        else
            f=glm_gaussian_fit_regularized(y,x,alpha_vector=a,l1_wt=0.0_dp,add_intercept=ins==1, &
                offset=off,start_params=start,link=link,freq_weights=fw,var_weights=vw, &
                estimate_scale=.true.,tol=1.0e-9_dp,max_iter=1000)
        end if
    end function run
    subroutine verify(f)
        type(glm_power_regularized_results), intent(in) :: f
        if (f%status/=0.or..not.f%converged) then
            print *, 'case',id,link,trim(f%message),f%regularization%kkt_inf_norm
            error stop 'estimated scale convergence failed'
        end if
        if (.not.f%estimates_penalty_scale.or..not.f%has_pearson_scale.or.f%regularization%refitted) &
            error stop 'scale result flags incorrect'
        if (allocated(f%cov_params).or..not.ieee_is_nan(f%aic).or..not.ieee_is_nan(f%bic_llf)) &
            error stop 'ridge inference should remain unavailable'
        call check_vec(f%params,b,2.0e-7_dp,'params')
        call check_vec(f%regularization%penalized_params,b,2.0e-7_dp,'penalized params')
        call check_vec(f%fittedvalues,mu,2.0e-7_dp,'fitted values')
        call check_vec(f%fitted_variance,stats(2)/vw,2.0e-7_dp,'fitted variance')
        call check(f%df_resid,stats(1),1.0e-12_dp,'residual df')
        call check(f%scale,stats(2),2.0e-7_dp,'scale')
        call check(f%pearson_scale,stats(2),2.0e-7_dp,'Pearson scale')
        call check(f%deviance,stats(3),2.0e-7_dp,'deviance')
        call check(f%llf,stats(4),2.0e-7_dp,'upstream loglike')
        call check(f%regularization%objective,stats(5),2.0e-7_dp,'consistent working objective')
        call check(f%regularization%penalty,stats(6),2.0e-7_dp,'penalty')
    end subroutine verify
    subroutine check_vec(got,expected,tol,what)
        real(dp), intent(in) :: got(:),expected(:),tol
        character(len=*), intent(in) :: what
        integer :: i
        if (size(got)/=size(expected)) error stop 'shape mismatch'
        do i=1,size(got)
            call check(got(i),expected(i),tol,what)
        end do
    end subroutine check_vec
    subroutine check(got,expected,tol,what)
        real(dp), intent(in) :: got,expected,tol
        character(len=*), intent(in) :: what
        real(dp) :: err
        err=abs(got-expected)/(1.0_dp+abs(expected))
        if (.not.ieee_is_finite(got).or.err>tol) then
            print *, 'case',id,trim(what),got,expected,err
            error stop 'reference mismatch'
        end if
        checks=checks+1; maxerr=max(maxerr,err)
    end subroutine check
end program test_glm_gaussian_ridge_scale
