program test_binned_distribution
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_negative_inf, ieee_positive_inf, ieee_quiet_nan
    use statsmodels, only : binned_distribution_fit, fitbinned, fitbinnedgmm, binned_distribution_results, &
        binned_probabilities
    use scifort_math, only : log1pexp, expm1_safe
    implicit none
    integer, parameter :: dp=real64
    character(len=8), parameter :: methods(0:3)=[character(len=8)::'mle','identity','optimal','legacy']
    integer :: u,nc,c,family,cond,method,m,k,mode,i,j,checks,fits,status
    integer, allocatable :: freq(:)
    real(dp), allocatable :: edges(:),b0(:),b(:),p(:),w(:),cov(:,:),prelim(:),prob(:),lp(:)
    real(dp) :: f,diag(3),gof(3),maxerr,err,ni,pi,ee(7),pp(6),ll(6),ratio
    type(binned_distribution_results) :: r,r2
    character(len=1024) :: path
    checks=0; fits=0; maxerr=0.0_dp
    ni=ieee_value(0.0_dp,ieee_negative_inf); pi=ieee_value(0.0_dp,ieee_positive_inf)
    path='test/fixtures/binned_distribution_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    do c=1,nc
        read(u,*) family,cond,method,m,k
        allocate(edges(m+1),freq(m),b0(k),b(k),p(m),w(m),cov(k,k),prelim(k),prob(m),lp(m))
        read(u,*) edges
        read(u,*) freq
        read(u,*) b0
        read(u,*) b
        read(u,*) f
        read(u,*) p
        read(u,*) w
        read(u,*) cov
        read(u,*) diag
        read(u,*) gof
        read(u,*) prelim
        do mode=1,4
            select case(mode)
            case(1)
                r=fitbinned(freq,edges,b0,cdf=cdf,jacobian=cdf_jac,method=methods(method),conditional=cond==1)
            case(2)
                r=binned_distribution_fit(freq,edges,b0,cdf=cdf,method=methods(method),conditional=cond==1)
            case(3)
                r=binned_distribution_fit(freq,edges,b0,logtails=tails,logtails_jacobian=tail_jac, &
                    method=methods(method),conditional=cond==1)
            case(4)
                if (method==0) then
                    r=fitbinned(freq,edges,b0,logtails=tails,conditional=cond==1)
                else
                    r=fitbinnedgmm(freq,edges,b0,logtails=tails,weight_method=methods(method),conditional=cond==1)
                end if
            end select
            if (.not.r%converged.or.r%status/=0.or..not.r%covariance_valid) then
                print *, 'case, family, method, mode, conditional:',c,family,method,mode,cond
                print *, 'status:',r%status,trim(r%message),r%covariance_valid
                if (allocated(r%params)) print *, 'params, ref',r%params,b
                if (allocated(r%gradient)) print *, 'gradient',r%gradient
                error stop 'fit failed'
            end if
            if (r%nobs/=sum(int(freq,int64)).or.r%df_gof/=m-1-k) error stop 'metadata'
            do i=1,k
                call check(r%params(i),b(i),1.5e-6_dp)
                call check(r%gradient(i),0.0_dp,2e-9_dp)
                call check(r%bse(i),sqrt(cov(i,i)),1e-6_dp)
                do j=1,k
                    call check(r%cov_params(i,j),cov(i,j),1e-6_dp)
                end do
                if (method==2) call check(r%preliminary_params(i),prelim(i),1e-6_dp)
            end do
            do i=1,m
                call check(r%probability(i),p(i),1e-6_dp)
                call check(r%expected(i),r%nobs*r%probability(i),1e-13_dp)
                if (method/=0) call check(r%weights(i),w(i),2e-5_dp)
            end do
            call check(sum(r%probability),1.0_dp,1e-13_dp)
            call check(r%objective,f,1e-7_dp)
            call check(r%llf,diag(1),2e-6_dp)
            call check(r%pearson,diag(2),2e-5_dp)
            call check(r%deviance,diag(3),2e-5_dp)
            if (method==0.or.method==2) then
                if (.not.r%gof_valid) error stop 'efficient GOF missing'
                call check(r%pearson_pvalue,gof(1),2e-5_dp)
                call check(r%deviance_pvalue,gof(2),2e-5_dp)
                if (method==2) then
                    if (.not.r%j_valid) error stop 'J missing'
                    call check(r%j_pvalue,gof(3),2e-5_dp)
                    call check(r%j_stat,r%nobs*r%objective,1e-13_dp)
                end if
            else
                if (r%gof_valid.or.r%j_valid) error stop 'invalid GOF calibration'
            end if
            if (method==0) then
                call check(r%aic,-2*r%llf+2*k,1e-13_dp)
                call check(r%bic,-2*r%llf+k*log(real(r%nobs,dp)),1e-13_dp)
            end if
            call binned_probabilities(r%params,edges,prob,status,logtails=tails,conditional=cond==1,log_prob=lp)
            if (status/=0) error stop 'probabilities failed'
            do i=1,m
                call check(prob(i),r%probability(i),1e-11_dp)
                call check(lp(i),r%log_probability(i),1e-10_dp)
            end do
            fits=fits+1
        end do
        deallocate(edges,freq,b0,b,p,w,cov,prelim,prob,lp)
    end do
    close(u)
    family=2
    ! Both tails beyond double-precision probability underflow.
    ee=[ni,-1001.0_dp,-1000.0_dp,0.0_dp,1000.0_dp,1001.0_dp,pi]
    call binned_probabilities([0.0_dp,0.0_dp],ee,pp,status,logtails=tails,log_prob=ll)
    if (status/=0) error stop 'extreme tail probabilities'
    call check(ll(1),-1001.0_dp,1e-14_dp)
    call check(ll(2),-1000.0_dp+log(1.0_dp-exp(-1.0_dp)),1e-14_dp)
    call check(ll(5),ll(2),1e-14_dp)
    call check(ll(6),ll(1),1e-14_dp)
    call binned_probabilities([0.0_dp,0.0_dp],[1000.0_dp,1001.0_dp,1002.0_dp],pp(:2),status, &
        logtails=tails,conditional=.true.,log_prob=ll(:2))
    ratio=1.0_dp/(1.0_dp+exp(-1.0_dp))
    if (status/=0) error stop 'extreme conditional mass'
    call check(pp(1),ratio,1e-13_dp)
    call check(pp(2),1.0_dp-ratio,1e-13_dp)
    call binned_probabilities([0.0_dp,0.0_dp],[-1.0_dp,0.0_dp,1.0_dp],pp(:2),status,cdf=cdf)
    if (status/=2) error stop 'incomplete histogram accepted'
    call binned_probabilities([0.0_dp,0.0_dp],[ni,0.0_dp,0.0_dp,pi],pp(:3),status,cdf=cdf)
    if (status/=1) error stop 'repeated edges'
    call binned_probabilities([0.0_dp,0.0_dp],[ni,0.0_dp,pi],pp(:2),status,cdf=cdf,logtails=tails)
    if (status/=1) error stop 'ambiguous callbacks'
    ! Structural zero bins, observed zero bins, and total counts beyond int32.
    family=3
    r=fitbinned([0,19,23,0,58],[ni,0.0_dp,0.3_dp,0.7_dp,0.8_dp,pi],[0.0_dp],logtails=tails, &
        logtails_jacobian=tail_jac)
    r2=fitbinned([19,23,0,58],[0.0_dp,0.3_dp,0.7_dp,0.8_dp,pi],[0.0_dp],logtails=tails)
    if (.not.r%converged.or..not.r2%converged.or.r%df_gof/=2.or.r%probability(1)/=0.0_dp) error stop 'zero bins'
    call check(r%params(1),r2%params(1),1e-8_dp)
    call check(r%llf,r2%llf,1e-12_dp)
    r=fitbinnedgmm([0,19,23,0,58],[ni,0.0_dp,0.3_dp,0.7_dp,0.8_dp,pi],[0.0_dp],logtails=tails)
    r2=fitbinnedgmm([19,23,0,58],[0.0_dp,0.3_dp,0.7_dp,0.8_dp,pi],[0.0_dp],logtails=tails)
    if (.not.r%converged.or..not.r2%converged.or..not.r%j_valid.or.r%weights(1)/=0.0_dp) error stop 'GMM zero bins'
    call check(r%params(1),r2%params(1),1e-8_dp)
    call check(r%j_stat,r2%j_stat,1e-10_dp)
    r=fitbinned([1,19,23,0,58],[ni,0.0_dp,0.3_dp,0.7_dp,0.8_dp,pi],[0.0_dp],cdf=cdf)
    if (r%status/=2) error stop 'positive count in structural zero bin'
    r=fitbinned([1000000000,1000000000,1000000000],[0.0_dp,0.5_dp,1.0_dp,pi],[0.0_dp],logtails=tails)
    if (.not.r%converged.or.r%nobs/=3000000000_int64) error stop 'int64 counts'
    ! Just-identified fit: two cells, one free exponential scale.
    r=fitbinned([25,75],[0.0_dp,1.0_dp,pi],[0.0_dp],logtails=tails)
    if (.not.r%converged.or..not.r%covariance_valid.or.r%gof_valid.or.r%df_gof/=0) error stop 'just identified'
    call check(r%params(1),-log(-log(0.75_dp)),1e-8_dp)
    r=fitbinned([10,20,30],[0.0_dp,0.5_dp,1.0_dp,pi],[0.0_dp,0.0_dp],logtails=tails)
    if (.not.r%converged.or.r%covariance_valid.or.r%gof_valid) error stop 'unidentified parameter'
    r=fitbinned([-1,10,10],[0.0_dp,0.5_dp,1.0_dp,pi],[0.0_dp],cdf=cdf)
    if (r%status/=1) error stop 'negative counts'
    r=fitbinned([10,10,10],[0.0_dp,0.5_dp,1.0_dp,pi],[0.0_dp],cdf=cdf,maxiter=1)
    if (r%status/=3) error stop 'iteration limit'
    print '(a,i0,a,i0,a,es12.5)', 'PASS: ',fits,' reference fits; scalar checks ',checks,' max scaled error ',maxerr
contains
    subroutine check(a,b,tol)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: tol
        err=abs(a-b)/(1.0_dp+abs(b)); checks=checks+1; maxerr=max(err,maxerr)
        if (.not.(err<=tol)) then
            print *, 'case, method, mode:',c,method,mode,'actual/ref/error/tol:',a,b,err,tol
            error stop 'reference mismatch'
        end if
    end subroutine
    subroutine tails(beta,xx,lc,ls)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: lc(:)
        real(dp), intent(out) :: ls(:)
        real(dp) :: z(size(xx)),h,shape
        integer :: ii
        select case(family)
        case(1)
            z=(xx-beta(1))*exp(-beta(2))
            lc=log(0.5_dp*erfc(-z/sqrt(2.0_dp))); ls=log(0.5_dp*erfc(z/sqrt(2.0_dp)))
        case(2)
            z=(xx-beta(1))*exp(-beta(2))
            lc=-log1pexp(-z); ls=-log1pexp(z)
        case(3,4)
            shape=exp(beta(1))
            do ii=1,size(xx)
                if (xx(ii)<=0.0_dp) then
                    lc(ii)=ni; ls(ii)=0.0_dp
                else
                    if (family==3) then
                        h=xx(ii)*exp(-beta(1))
                    else
                        h=exp(shape*(log(xx(ii))-beta(2)))
                    end if
                    ls(ii)=-h; lc(ii)=log(-expm1_safe(-h))
                end if
            end do
        end select
    end subroutine
    subroutine tail_jac(beta,xx,jc,js)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: jc(:,:)
        real(dp), intent(out) :: js(:,:)
        real(dp) :: z(size(xx)),h,lc(size(xx)),ls(size(xx)),lp(size(xx)),scale,shape
        integer :: ii
        call tails(beta,xx,lc,ls)
        select case(family)
        case(1,2)
            scale=exp(-beta(2)); z=(xx-beta(1))*scale
            if (family==1) then
                lp=-0.5_dp*z*z-0.5_dp*log(2*acos(-1.0_dp))
                jc(:,1)=-exp(lp-lc)*scale; jc(:,2)=-exp(lp-lc)*z
                js(:,1)=exp(lp-ls)*scale; js(:,2)=exp(lp-ls)*z
            else
                jc(:,1)=-exp(ls)*scale; jc(:,2)=-exp(ls)*z
                js(:,1)=exp(lc)*scale; js(:,2)=exp(lc)*z
            end if
        case(3,4)
            jc=0.0_dp; js=0.0_dp; shape=exp(beta(1))
            do ii=1,size(xx)
                if (xx(ii)<=0.0_dp) cycle
                h=-ls(ii)
                if (family==3) then
                    js(ii,1)=h; jc(ii,1)=-h*exp(ls(ii)-lc(ii))
                else
                    js(ii,1)=-h*shape*(log(xx(ii))-beta(2)); js(ii,2)=h*shape
                    jc(ii,:)=-js(ii,:)*exp(ls(ii)-lc(ii))
                end if
            end do
        end select
    end subroutine
    subroutine cdf(beta,xx,p)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: p(:)
        real(dp) :: lc(size(xx)),ls(size(xx))
        call tails(beta,xx,lc,ls); p=exp(lc)
    end subroutine
    subroutine cdf_jac(beta,xx,jac)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xx(:)
        real(dp), intent(out) :: jac(:,:)
        real(dp) :: jc(size(xx),size(beta)),js(size(xx),size(beta)),p(size(xx))
        call cdf(beta,xx,p); call tail_jac(beta,xx,jc,js)
        jac=jc*spread(p,2,size(beta))
    end subroutine
end program
