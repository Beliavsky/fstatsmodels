! SPDX-License-Identifier: MIT
program test_dist_quantiles_gmm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only : dist_quantiles_gmm_fit, dist_quantiles_gmm_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=sqrt(2.0_dp), sqrt2pi=sqrt(2.0_dp*acos(-1.0_dp))
    character(len=512) :: path
    character(len=16), parameter :: methods(3)=[character(len=16)::'optimal','identity','custom']
    integer :: family,n,k,l,method,grid,u,ncase,icase,mode
    real(dp), allocatable :: y(:),start(:),p(:),x(:),w(:,:),s(:,:),b(:),g(:),d(:,:),cv(:,:),se(:),pv(:)
    real(dp) :: q,jp,maxerr
    type(dist_quantiles_gmm_results) :: fit,other
    path='test/fixtures/dist_quantiles_gmm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    maxerr=0.0_dp
    do icase=1,ncase
        read(u,*) family,n,k,l,method,grid
        allocate(y(n),start(k),p(l),x(l),w(l,l),s(l,l),b(k),g(l),d(l,k),cv(k,k),se(k),pv(k))
        read(u,*) y
        read(u,*) start
        read(u,*) p
        read(u,*) x
        read(u,*) w
        read(u,*) s
        read(u,*) b
        read(u,*) g
        read(u,*) d
        read(u,*) cv
        read(u,*) se
        read(u,*) pv
        read(u,*) q,jp
        do mode=1,2
            if (method==3) then
                call run_case(w)
            else
                call run_case()
            end if
            if (fit%status/=0.or..not.fit%converged) then
                print *, 'Case, family, mode, method, grid:',icase,family,mode,method,grid
                print *, fit%status,trim(fit%message),fit%grad_norm
                if (allocated(fit%params)) print *, 'fit/reference',fit%params,b
                error stop 'quantile GMM did not converge'
            end if
            if (fit%nobs/=n.or.fit%k_params/=k.or.fit%k_moments/=l.or.fit%df_j/=l-k) error stop 'dimensions'
            if (fit%weight_method/=methods(method)) error stop 'weight method'
            if (fit%sample_has_ties) error stop 'unexpected ties'
            if (fit%j_test_valid.neqv.(method==1.and.l>k)) error stop 'J flag'
            call check(fit%pquant,p,'pquant',1.0e-14_dp)
            call check(fit%xquant,x,'xquant',2.0e-13_dp)
            call check(reshape(fit%moment_cov,[l*l]),reshape(s,[l*l]),'S',1.0e-13_dp)
            call check(reshape(fit%weight_matrix,[l*l]),reshape(w,[l*l]),'W',1.0e-12_dp)
            call check(fit%params,b,'params',2.0e-7_dp)
            call check(fit%moments,g,'moments',2.0e-8_dp)
            call check(fit%fitted_cdf,g+p,'CDF',2.0e-8_dp)
            call check(reshape(fit%moment_jacobian,[l*k]),reshape(d,[l*k]),'Jacobian',2.0e-7_dp)
            call check(reshape(fit%cov_params,[k*k]),reshape(cv,[k*k]),'covariance',2.0e-7_dp)
            call check(fit%bse,se,'bse',2.0e-7_dp)
            call check(fit%pvalues,pv,'coefficient pvalues',2.0e-7_dp)
            call check([fit%objective,fit%j_stat],[q,q],'objective',2.0e-9_dp)
            call check(fit%gradient,2.0_dp*matmul(transpose(fit%moment_jacobian), &
                matmul(fit%weight_matrix,fit%moments)),'gradient',1.0e-14_dp)
            if (fit%j_test_valid) then
                call check([fit%j_pvalue],[jp],'J pvalue',2.0e-8_dp)
            else if (ieee_is_finite(fit%j_pvalue)) then
                error stop 'invalid J pvalue must be NaN'
            end if
        end do
        deallocate(y,start,p,x,w,s,b,g,d,cv,se,pv)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,es12.4)', 'PASS: ',2*ncase,' quantile GMM reference fits; max scaled error ',maxerr
    print *, 'PASS: default grid, permutation, weight scaling, ties and invalid inputs'
contains
    subroutine run_case(custom)
        real(dp), optional, intent(in) :: custom(:,:)
        if (mode==1) then
            if (grid==0) then
                fit=dist_quantiles_gmm_fit(y,start,cdf,weight_method=methods(method),weight_matrix=custom,jacobian=jac)
            else
                fit=dist_quantiles_gmm_fit(y,start,cdf,p,methods(method),custom,jacobian=jac)
            end if
        else
            if (grid==0) then
                fit=dist_quantiles_gmm_fit(y,start,cdf,weight_method=methods(method),weight_matrix=custom)
            else
                fit=dist_quantiles_gmm_fit(y,start,cdf,p,methods(method),custom)
            end if
        end if
    end subroutine run_case

    subroutine check(a,b,name,tol)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: tol
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'shape mismatch'
        if (.not.all(ieee_is_finite(a))) error stop 'nonfinite result'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        maxerr=max(maxerr,err)
        if (err>tol) then
            print *, 'case,family,mode,method,grid=',icase,family,mode,method,grid,trim(name),err,tol
            print *, 'actual',a
            print *, 'expected',b
            error stop 'reference discrepancy'
        end if
    end subroutine check

    subroutine cdf(beta,x,f)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        real(dp) :: z(size(x)),a(size(x)),scale
        integer :: i
        select case (family)
        case (1)
            z=(x-beta(1))/exp(beta(2))
            f=0.5_dp*erfc(-z/sqrt2)
        case (2)
            z=(x-beta(1))/exp(beta(2))
            do i=1,size(x)
                if (z(i)>=0.0_dp) then
                    f(i)=1.0_dp/(1.0_dp+exp(-z(i)))
                else
                    f(i)=exp(z(i))/(1.0_dp+exp(z(i)))
                end if
            end do
        case (3)
            a=exp(exp(beta(1))*(log(x)-beta(2)))
            f=1.0_dp-exp(-a)
        case (4)
            f=1.0_dp-exp(-x/exp(beta(1)))
        case (5)
            scale=exp(beta(2))
            f=0.0_dp
            do i=1,size(x)
                if (x(i)<=beta(3)) cycle
                z(i)=(log(x(i)-beta(3))-beta(1))/scale
                f(i)=0.5_dp*erfc(-z(i)/sqrt2)
            end do
        end select
    end subroutine cdf

    subroutine jac(beta,x,d)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: d(:,:)
        real(dp) :: z(size(x)),a(size(x)),f(size(x)),pdf(size(x)),scale
        integer :: i
        select case (family)
        case (1,2)
            scale=exp(beta(2))
            z=(x-beta(1))/scale
            if (family==1) then
                pdf=exp(-0.5_dp*z*z)/sqrt2pi
            else
                call cdf(beta,x,f)
                pdf=f*(1.0_dp-f)
            end if
            d(:,1)=-pdf/scale
            d(:,2)=-z*pdf
        case (3)
            z=exp(beta(1))*(log(x)-beta(2))
            a=exp(z)
            d(:,1)=a*exp(-a)*z
            d(:,2)=-a*exp(-a)*exp(beta(1))
        case (4)
            a=x/exp(beta(1))
            d(:,1)=-a*exp(-a)
        case (5)
            d=0.0_dp
            scale=exp(beta(2))
            do i=1,size(x)
                if (x(i)<=beta(3)) cycle
                z(i)=(log(x(i)-beta(3))-beta(1))/scale
                pdf(i)=exp(-0.5_dp*z(i)**2)/sqrt2pi
                d(i,1)=-pdf(i)/scale
                d(i,2)=-z(i)*pdf(i)
                d(i,3)=d(i,1)/(x(i)-beta(3))
            end do
        end select
    end subroutine jac

    subroutine bad_cdf(beta,x,f)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        f=ieee_value(0.0_dp,ieee_quiet_nan)
    end subroutine bad_cdf

    subroutine descending_cdf(beta,x,f)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        f=0.5_dp*erfc((x-beta(1))/sqrt2)
    end subroutine descending_cdf

    subroutine flat_jac(beta,x,d)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: d(:,:)
        d=0.0_dp
    end subroutine flat_jac

    subroutine edge_cases()
        real(dp) :: sample(9),probs(4),st(2),nan,badw(4,4),median_fit
        sample=[2.5_dp,-0.8_dp,1.7_dp,0.5_dp,-1.5_dp,1.0_dp,-0.2_dp,0.1_dp,3.0_dp]
        probs=[0.1_dp,0.3_dp,0.7_dp,0.9_dp]
        st=[0.0_dp,0.0_dp]
        family=1
        fit=dist_quantiles_gmm_fit(sample,st,cdf,probs,jacobian=jac)
        if (fit%status/=0.or..not.fit%j_test_valid) error stop 'baseline'
        other=dist_quantiles_gmm_fit(sample(9:1:-1),st,cdf,probs,jacobian=jac)
        if (other%status/=0) error stop 'permutation fit'
        call check(fit%params,other%params,'permutation',1.0e-13_dp)
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_matrix=2.0_dp*fit%weight_matrix,jacobian=jac)
        if (other%status/=0.or.other%j_test_valid.or.other%weight_method/='custom') error stop 'custom flag'
        call check(fit%params,other%params,'weight scaling params',2.0e-8_dp)
        call check([2.0_dp*fit%objective],[other%objective],'weight scaling objective',1.0e-12_dp)
        call check(reshape(fit%cov_params,[4]),reshape(other%cov_params,[4]),'weight scaling cov',1.0e-8_dp)
        sample(1)=sample(2)
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,jacobian=jac)
        if (other%status/=0.or..not.other%sample_has_ties.or.other%j_test_valid) error stop 'ties diagnostic'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        other=dist_quantiles_gmm_fit(sample,st,cdf,[0.0_dp,0.5_dp])
        if (other%status/=1) error stop 'endpoint'
        other=dist_quantiles_gmm_fit(sample,st,cdf,[0.7_dp,0.3_dp])
        if (other%status/=1) error stop 'unordered probabilities'
        other=dist_quantiles_gmm_fit(sample,st,cdf,[0.3_dp,0.3_dp])
        if (other%status/=1) error stop 'duplicate probabilities'
        other=dist_quantiles_gmm_fit(sample,st,cdf,[0.3_dp,nan])
        if (other%status/=1) error stop 'nonfinite probabilities'
        other=dist_quantiles_gmm_fit(sample,st,cdf,[0.3_dp])
        if (other%status/=1) error stop 'underidentified'
        other=dist_quantiles_gmm_fit(sample(1:2),st,cdf,probs)
        if (other%status/=1) error stop 'too few observations'
        other=dist_quantiles_gmm_fit([sample,nan],st,cdf,probs)
        if (other%status/=1) error stop 'nonfinite sample'
        other=dist_quantiles_gmm_fit(sample,[nan,0.0_dp],cdf,probs)
        if (other%status/=1) error stop 'nonfinite start'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,tol=nan)
        if (other%status/=1) error stop 'nonfinite tolerance'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,max_iter=0)
        if (other%status/=1) error stop 'invalid iterations'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_method='custom')
        if (other%status/=1) error stop 'missing custom weight'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_method='foobar')
        if (other%status/=1) error stop 'unknown weight'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_matrix=fit%weight_matrix(:2,:2))
        if (other%status/=1) error stop 'bad weight shape'
        badw=0.0_dp
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_matrix=badw)
        if (other%status/=2) error stop 'singular custom weight'
        badw=fit%weight_matrix
        badw(1,2)=badw(1,2)+1.0_dp
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,weight_matrix=badw)
        if (other%status/=2) error stop 'asymmetric weight'
        other=dist_quantiles_gmm_fit(sample,st,bad_cdf,probs)
        if (other%status/=2) error stop 'invalid callback'
        other=dist_quantiles_gmm_fit(sample,st,descending_cdf,probs)
        if (other%status/=2) error stop 'invalid CDF monotonicity'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,jacobian=flat_jac)
        if (other%status/=2) error stop 'unidentified Jacobian'
        other=dist_quantiles_gmm_fit(sample,st,cdf,probs,max_iter=1,tol=1.0e-14_dp,jacobian=jac)
        if (other%status/=3.or.other%converged.or.other%j_test_valid) error stop 'nonconvergence flag'
        ! Single parameter/single quantile, the median is a linear interpolation.
        family=4
        other=dist_quantiles_gmm_fit([4.0_dp,2.0_dp],[0.0_dp],cdf,[0.5_dp],jacobian=jac)
        if (other%status/=0.or.other%j_test_valid) error stop 'single probability'
        median_fit=log(3.0_dp/log(2.0_dp))
        call check(other%params,[median_fit],'closed form exponential',1.0e-8_dp)
    end subroutine edge_cases
end program test_dist_quantiles_gmm
