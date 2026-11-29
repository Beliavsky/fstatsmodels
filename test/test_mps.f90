program test_mps
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : mps_fit, fit_mps, logmps, mps_criterion, mps_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u, nc, c, family, n, k, tied, mode, status, i, checks, nt, fits
    real(dp), allocatable :: x(:), b0(:), b(:), g0(:), g(:), cov(:,:)
    real(dp) :: f0, f, fref, gof, pvalue, err, maxerr
    type(mps_results) :: r
    character(len=1024) :: path
    character(len=16) :: ties
    checks=0; maxerr=0.0_dp; fits=0
    path='test/fixtures/mps_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    do c=1,nc
        read(u,*) family,n,k,tied
        allocate(x(n),b0(k),b(k),g0(k),g(k),cov(k,k))
        read(u,*) x
        read(u,*) b0
        read(u,*) b
        read(u,*) f0
        read(u,*) g0
        read(u,*) fref
        read(u,*) cov
        read(u,*) gof,pvalue
        ties='error'
        if (tied==1) ties='grouped'
        do mode=1,4
            select case(mode)
            case(1)
                call mps_criterion(b0,x,f,g,status,cdf=cdf,jacobian=cdf_jac,ties=ties)
                r=mps_fit(x,b0,cdf=cdf,jacobian=cdf_jac,ties=ties)
            case(2)
                call mps_criterion(b0,x,f,g,status,cdf=cdf,ties=ties)
                r=mps_fit(x,b0,cdf=cdf,ties=ties)
            case(3)
                call mps_criterion(b0,x,f,g,status,logtails=tails,logtails_jacobian=tail_jac,ties=ties)
                r=mps_fit(x,b0,logtails=tails,logtails_jacobian=tail_jac,ties=ties)
            case(4)
                call mps_criterion(b0,x,f,g,status,logtails=tails,ties=ties)
                r=fit_mps(x,b0,logtails=tails,ties=ties)
            end select
            if (status/=0.or.r%status/=0) then
                print *, 'case/mode/status:',c,mode,status,r%status,trim(r%message)
                if (allocated(r%gradient)) print *, 'gradient',r%gradient
                print *, "iterations, params, ref", r%iterations,r%params,b
                error stop 'fit or criterion failed'
            end if
            call check(f,f0,1e-10_dp)
            do i=1,k
                call check(g(i),g0(i),2e-7_dp)
                call check(r%params(i),b(i),2e-7_dp)
                call check(r%gradient(i),0.0_dp,2e-8_dp)
            end do
            call check(r%objective,fref,1e-10_dp)
            call check(r%moran_stat,(n+1)*fref,1e-10_dp)
            call check(sum(exp(r%log_spacings)),1.0_dp,1e-12_dp)
            if (sum(r%multiplicity)/=n+1.or.(r%has_ties.neqv.(tied==1))) error stop 'tie metadata'
            if (tied==0) then
                if (.not.r%covariance_valid.or..not.r%gof_valid) error stop 'inference invalid'
                do i=1,k
                    call check(r%bse(i),sqrt(cov(i,i)),2e-5_dp)
                    do status=1,k
                        call check(r%cov_params(i,status),cov(i,status),2e-5_dp)
                    end do
                end do
                call check(r%gof_stat,gof,1e-8_dp)
                call check(r%gof_pvalue,pvalue,1e-8_dp)
            else
                if (r%covariance_valid.or.r%gof_valid.or.allocated(r%cov_params)) error stop 'tied inference'
            end if
            fits=fits+1
        end do
        call check(logmps(b0,x,logtails=tails,ties=ties),f0,1e-10_dp)
        call check(logmps(b0,x(n:1:-1),logtails=tails,ties=ties),f0,1e-10_dp)
        deallocate(x,b0,b,g0,g,cov)
    end do
    read(u,*) nt
    do c=1,nt
        read(u,*) family,n,k
        allocate(x(n),b(k),g0(k),g(k))
        read(u,*) x
        read(u,*) b
        read(u,*) f0
        read(u,*) g0
        call mps_criterion(b,x,f,g,status,logtails=tails,logtails_jacobian=tail_jac)
        if (status/=0) error stop 'extreme-tail criterion failed'
        call check(f,f0,1e-11_dp)
        do i=1,k
            call check(g(i),g0(i),1e-7_dp)
        end do
        call check(logmps(b,x,logtails=tails),f0,1e-11_dp)
        if (logmps(b,x,cdf=cdf)<huge(1.0_dp)) error stop 'expected saturated cdf rejection'
        deallocate(x,b,g0,g)
    end do
    close(u)
    family=2
    r=mps_fit([1.0_dp,1.0_dp,2.0_dp,3.0_dp],[0.0_dp,0.0_dp],cdf=cdf)
    if (r%status/=1) error stop 'ties should be rejected by default'
    r=mps_fit([1.0_dp,2.0_dp,3.0_dp],[0.0_dp,0.0_dp],cdf=cdf,logtails=tails)
    if (r%status/=1) error stop 'ambiguous callback'
    r=mps_fit([1.0_dp,2.0_dp,3.0_dp],[0.0_dp,0.0_dp],cdf=cdf,ties='bad')
    if (r%status/=1) error stop 'invalid tie method'
    r=mps_fit([1.0_dp,2.0_dp,3.0_dp],[0.0_dp,0.0_dp],cdf=cdf,maxiter=1)
    if (r%converged.or.r%status/=3) error stop 'iteration limit'
    r=mps_fit([1.0_dp,2.0_dp,3.0_dp],[0.0_dp,0.0_dp],cdf=cdf,parameter_scale=[1.0_dp])
    if (r%status/=1) error stop 'parameter scaling'
    r=mps_fit([1.0_dp,2.0_dp,ieee_value(0.0_dp,ieee_quiet_nan)],[0.0_dp,0.0_dp],cdf=cdf)
    if (r%status/=1) error stop 'nonfinite sample'
    print '(a,i0,a,i0,a,es12.5)', 'PASS: ',fits,' reference fits; scalar checks ',checks,' max scaled error ',maxerr
contains
    subroutine check(a,b,tol)
        real(dp), intent(in) :: a,b,tol
        err=abs(a-b)/(1.0_dp+abs(b)); checks=checks+1; maxerr=max(err,maxerr)
        if (.not.(err<=tol)) then
            print *, 'case/mode:',c,mode,'actual/ref/error/tol:',a,b,err,tol
            error stop 'reference mismatch'
        end if
    end subroutine
    elemental real(dp) function sp(z)
        real(dp), intent(in) :: z
        sp=max(z,0.0_dp)+log(1.0_dp+exp(-abs(z)))
    end function
    elemental real(dp) function log1mexp(z)
        real(dp), intent(in) :: z
        if (z<1e-3_dp) then
            log1mexp=log(z*(1-z*(0.5_dp-z*(1.0_dp/6-z*(1.0_dp/24-z/120)))))
        else
            log1mexp=log(1-exp(-z))
        end if
    end function
    subroutine tails(beta,xx,lc,ls)
        real(dp), intent(in) :: beta(:),xx(:)
        real(dp), intent(out) :: lc(:),ls(:)
        real(dp) :: z(size(xx)),h(size(xx)),shape
        select case(family)
        case(1)
            z=(xx-beta(1))*exp(-beta(2))
            lc=log(0.5_dp*erfc(-z/sqrt(2.0_dp))); ls=log(0.5_dp*erfc(z/sqrt(2.0_dp)))
        case(2)
            z=(xx-beta(1))*exp(-beta(2))
            lc=-sp(-z); ls=-sp(z)
        case(3)
            h=xx*exp(-beta(1)); ls=-h; lc=log1mexp(h)
        case(4)
            shape=exp(beta(1)); h=exp(shape*(log(xx)-beta(2))); ls=-h; lc=log1mexp(h)
        end select
    end subroutine
    subroutine tail_jac(beta,xx,jc,js)
        real(dp), intent(in) :: beta(:),xx(:)
        real(dp), intent(out) :: jc(:,:),js(:,:)
        real(dp) :: z(size(xx)),h(size(xx)),lc(size(xx)),ls(size(xx)),lp(size(xx)),scale,shape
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
        case(3)
            h=xx*exp(-beta(1)); js(:,1)=h; jc(:,1)=-h*exp(ls-lc)
        case(4)
            shape=exp(beta(1)); z=shape*(log(xx)-beta(2)); h=exp(z)
            js(:,1)=-h*z; js(:,2)=h*shape
            jc(:,1)=h*z*exp(ls-lc); jc(:,2)=-h*shape*exp(ls-lc)
        end select
    end subroutine
    subroutine cdf(beta,xx,p)
        real(dp), intent(in) :: beta(:),xx(:)
        real(dp), intent(out) :: p(:)
        real(dp) :: lc(size(xx)),ls(size(xx))
        call tails(beta,xx,lc,ls); p=exp(lc)
    end subroutine
    subroutine cdf_jac(beta,xx,jac)
        real(dp), intent(in) :: beta(:),xx(:)
        real(dp), intent(out) :: jac(:,:)
        real(dp) :: jc(size(xx),size(beta)),js(size(xx),size(beta)),p(size(xx))
        call cdf(beta,xx,p); call tail_jac(beta,xx,jc,js)
        jac=jc*spread(p,2,size(beta))
    end subroutine
end program
