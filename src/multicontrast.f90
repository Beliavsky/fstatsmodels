! SPDX-License-Identifier: MIT
! Independent implementation of simultaneous maximum-t inference, inspired by
! statsmodels.sandbox.stats.multicomp.multicontrast_pvalues.
module statsmodels_multicontrast
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, positive_infinity, negative_infinity, log1p_safe, expm1_safe
    use scifort_normal, only : normal_cdf, normal_sf, normal_ppf, normal_logcdf
    use scifort_student_t, only : t_sf, t_isf
    use scifort_incomplete_gamma, only : gammaincinv
    implicit none
    private
    integer, parameter :: dp=real64, nrep=8
    integer, parameter, public :: max_t_success=0, max_t_budget=1, max_t_invalid=2
    public :: multicontrast_pvalues, simultaneous_contrasts, multicontrast_results

    type :: multicontrast_results
        integer :: status=max_t_invalid, rank=0, evaluations=0
        logical :: exact=.false., converged=.false.
        character(len=160) :: message='Invalid input'
        character(len=10) :: alternative='two-sided'
        real(dp) :: alpha=0.05_dp, df=0.0_dp, critical=0.0_dp, critical_error=0.0_dp
        real(dp) :: pvalue_global=0.0_dp, global_error=0.0_dp
        real(dp), allocatable :: statistic(:), pvalues(:), pvalues_raw(:), errors(:)
        real(dp), allocatable :: estimate(:), stderr(:), conf_low(:), conf_high(:)
        logical, allocatable :: reject(:)
    end type multicontrast_results
contains
    ! Pivoted Cholesky of a correlation matrix, retaining all numerically
    ! nonzero directions. Check the complete residual, not just its diagonal.
    subroutine correlation_factor(r,l,rank,valid)
        real(dp), intent(in) :: r(:,:)
        real(dp), allocatable, intent(out) :: l(:,:)
        integer, intent(out) :: rank
        logical, intent(out) :: valid
        real(dp), allocatable :: residual(:,:), work(:,:), d(:)
        real(dp) :: tol,pivot
        integer :: n,i,j,k
        valid=.false.
        rank=0
        n=size(r,1)
        if (n<1 .or. size(r,2)/=n) return
        if (.not.all(ieee_is_finite(r))) return
        tol=64.0_dp*epsilon(1.0_dp)*max(1,n)
        if (maxval(abs(r))>1.0_dp+tol) return
        if (maxval(abs(r-transpose(r)))>tol) return
        allocate(residual(n,n),work(n,n),d(n))
        residual=0.5_dp*(r+transpose(r))
        do i=1,n
            if (abs(r(i,i)-1.0_dp)>tol) return
            residual(i,i)=1.0_dp
        end do
        work=0.0_dp
        do k=1,n
            do i=1,n
                d(i)=residual(i,i)
            end do
            if (minval(d)<-tol) return
            j=maxloc(d,dim=1)
            pivot=d(j)
            if (pivot<=tol) exit
            work(:,k)=residual(:,j)/sqrt(pivot)
            do i=1,n
                residual(:,i)=residual(:,i)-work(:,k)*work(i,k)
            end do
            residual(j,:)=0.0_dp
            residual(:,j)=0.0_dp
            rank=k
        end do
        if (rank==0 .or. maxval(abs(residual))>4.0_dp*tol) return
        l=work(:,:rank)
        ! Normalize small diagonal roundoff; exact unit marginal variances.
        do i=1,n
            l(i,:)=l(i,:)/norm2(l(i,:))
        end do
        if (maxval(abs(matmul(l,transpose(l))-r))>8.0_dp*tol) return
        valid=.true.
    end subroutine correlation_factor

    ! Rotate the Gaussian latent coordinates so the integrated direction
    ! has substantial loading on as many contrasts as possible.
    subroutine rotate_factor(l)
        real(dp), intent(inout) :: l(:,:)
        real(dp) :: v(size(l,2)), best(size(l,2)), q(size(l,1)), score, bestscore
        integer :: j,k
        if (size(l,2)<2) return
        best=0.0_dp
        best(1)=1.0_dp
        bestscore=minval(abs(l(:,1)))
        do k=1,16
            do j=1,size(v)
                v(j)=sin(real(j,dp)*real(k,dp)*2.399963229728653_dp+0.3141592653589793_dp)
            end do
            v=v/norm2(v)
            score=minval(abs(matmul(l,v)))
            if (score>bestscore) then
                best=v
                bestscore=score
            end if
        end do
        v=-best
        v(1)=v(1)+1.0_dp
        if (norm2(v)<=epsilon(1.0_dp)) return
        v=v/norm2(v)
        q=matmul(l,v)
        do j=1,size(v)
            l(:,j)=l(:,j)-2.0_dp*q*v(j)
        end do
    end subroutine rotate_factor

    pure subroutine prime_bases(bases)
        integer, intent(out) :: bases(:)
        integer :: n,c,j
        logical :: prime
        n=0
        c=2
        do while(n<size(bases))
            prime=.true.
            do j=2,int(sqrt(real(c,dp)))
                if(mod(c,j)==0) then
                    prime=.false.
                    exit
                end if
            end do
            if(prime) then
                n=n+1
                bases(n)=c
            end if
            c=c+1
        end do
    end subroutine prime_bases

    pure real(dp) function radical_inverse(index,base) result(x)
        integer, intent(in) :: index
        integer, intent(in) :: base
        integer :: k
        real(dp) :: inv,factor
        k=index
        inv=1.0_dp/real(base,dp)
        factor=inv
        x=0.0_dp
        do while(k>0)
            x=x+factor*real(mod(k,base),dp)
            k=k/base
            factor=factor*inv
        end do
    end function radical_inverse

    real(dp) function next_uniform(state) result(u)
        integer(int64), intent(inout) :: state
        state=modulo(48271_int64*state,2147483647_int64)
        u=real(state,dp)/2147483647.0_dp
    end function next_uniform

    ! Conditional probability of exceeding threshold, given all Gaussian
    ! coordinates but the first, and the common Student-t scale.
    pure real(dp) function conditional_tail(x,loading,offset,twosided) result(p)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: loading(:)
        real(dp), intent(in) :: offset(:)
        logical, intent(in) :: twosided
        real(dp) :: lo,hi,a,b,c
        integer :: i
        lo=negative_infinity(0.0_dp)
        hi=positive_infinity(0.0_dp)
        do i=1,size(loading)
            c=loading(i)
            if (abs(c)<=tiny(c)) then
                if (offset(i)>x .or. (twosided.and.offset(i)<-x)) then
                    p=1.0_dp
                    return
                end if
                cycle
            end if
            a=(x-offset(i))/c
            if (twosided) then
                b=(-x-offset(i))/c
                lo=max(lo,min(a,b))
                hi=min(hi,max(a,b))
            else if (c>0.0_dp) then
                hi=min(hi,a)
            else
                lo=max(lo,a)
            end if
            if (lo>=hi) then
                p=1.0_dp
                return
            end if
        end do
        ! Direct union of the disjoint left and right tails: no 1-CDF loss.
        p=min(1.0_dp,normal_cdf(lo)+normal_sf(hi))
    end function conditional_tail

    function multicontrast_pvalues(tstat,tcorr,df,dist,alternative,alpha,maxpts,seed,abseps) result(out)
        real(dp), intent(in) :: tstat(:)
        real(dp), intent(in) :: tcorr(:,:)
        real(dp), intent(in), optional :: df
        character(len=*), intent(in), optional :: dist
        character(len=*), intent(in), optional :: alternative
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: maxpts
        integer, intent(in), optional :: seed
        real(dp), intent(in), optional :: abseps
        type(multicontrast_results) :: out
        real(dp), allocatable :: l(:,:), offsets(:,:,:), scales(:,:), shift(:,:), h(:), u(:), z(:), thresholds(:)
        integer, allocatable :: bases(:)
        integer :: n,rank,limit,perrep,ndim,i,j,k,offset,idx
        integer(int64) :: state
        real(dp) :: nu,level,tol,halfdf,g,lo,hi,mid,p,err,tailfactor,maxerr
        logical :: valid,normal,twosided,mixed,independent,rankone_absolute
        character(len=10) :: alt
        character(len=10) :: distribution
        n=size(tstat)
        out%critical=quiet_nan(0.0_dp)
        out%pvalue_global=out%critical
        if (n<1.or.n>256) return
        if (size(tcorr,1)/=n.or.size(tcorr,2)/=n) return
        if (.not.all(ieee_is_finite(tstat))) return
        nu=positive_infinity(0.0_dp)
        if (present(df)) nu=df
        distribution='normal'
        if (present(df)) distribution='t'
        if (present(dist)) then
            select case(trim(dist))
            case('normal','norm','z')
                distribution='normal'
            case('t')
                distribution='t'
            case default
                return
            end select
        end if
        if (distribution=='normal') nu=positive_infinity(0.0_dp)
        if (distribution=='t'.and..not.present(df)) return
        if (ieee_is_nan(nu).or.nu<=0.0_dp) return
        normal=.not.ieee_is_finite(nu)
        ! The normal approximation at enormous df is below the numerical
        ! accuracy of this routine and avoids ill-conditioned gamma inversion.
        if (nu>=1.0e12_dp) then
            normal=.true.
            nu=positive_infinity(0.0_dp)
        end if
        alt='two-sided'
        if (present(alternative)) then
            select case(trim(alternative))
            case('two-sided','greater','less')
                alt=alternative
            case default
                return
            end select
        end if
        twosided=alt=='two-sided'
        level=0.05_dp
        if(present(alpha)) level=alpha
        if(.not.ieee_is_finite(level).or.level<=0.0_dp.or.level>=1.0_dp) return
        limit=32768
        if(present(maxpts)) limit=maxpts
        tol=5.0e-4_dp
        if(present(abseps)) tol=abseps
        if(.not.ieee_is_finite(tol).or.tol<0.0_dp) return
        if(limit<8*nrep.or.limit>1048576) return
        call correlation_factor(tcorr,l,rank,valid)
        if(.not.valid) then
            out%message='Correlation matrix must be symmetric positive semidefinite with unit diagonal'
            return
        end if
        out%rank=rank
        out%df=nu
        out%alpha=level
        out%alternative=alt
        thresholds=tstat
        if(twosided) thresholds=abs(tstat)
        if(alt=='less') thresholds=-tstat
        out%statistic=tstat
        allocate(out%pvalues(n),out%pvalues_raw(n),out%errors(n),out%reject(n))
        tailfactor=1.0_dp
        if(twosided) tailfactor=2.0_dp
        out%pvalues_raw=min(1.0_dp,tailfactor*t_sf(thresholds,nu))
        mixed=any(l(:,1)>0.0_dp).and.any(l(:,1)<0.0_dp)
        rankone_absolute=twosided.or.mixed
        independent=normal.and.rank==n
        if(independent) then
            do i=1,n
                do j=1,i-1
                    if(tcorr(i,j)/=0.0_dp) independent=.false.
                end do
            end do
        end if
        out%exact=rank==1.or.independent
        perrep=limit/nrep
        if(.not.out%exact) then
            if(int(n,int64)*int(perrep*nrep,int64)>20000000_int64) then
                out%message='Integration cache exceeds 20 million entries; reduce maxpts'
                return
            end if
            call rotate_factor(l)
            offset=0
            if(.not.normal) offset=1
            ndim=rank-1+offset
            allocate(offsets(n,perrep,nrep),scales(perrep,nrep),shift(ndim,nrep), &
                h(ndim),u(ndim),z(rank-1),bases(ndim))
            call prime_bases(bases)
            state=1234567_int64
            if(present(seed)) state=modulo(int(seed,int64),2147483646_int64)+1_int64
            do k=1,nrep
                do j=1,ndim
                    shift(j,k)=next_uniform(state)
                end do
            end do
            halfdf=nu/2.0_dp
            if(.not.normal.and.halfdf<=0.0_dp) return
            do i=1,perrep
                do j=1,ndim
                    h(j)=radical_inverse(i,bases(j))
                end do
                do k=1,nrep
                    u=max(epsilon(1.0_dp)/2.0_dp,min(nearest(1.0_dp,-1.0_dp),modulo(h+shift(:,k),1.0_dp)))
                    scales(i,k)=1.0_dp
                    if(.not.normal) then
                        g=gammaincinv(halfdf,u(1))
                        if(g<=tiny(g)) then
                            scales(i,k)=exp(0.5_dp*((log(u(1))+log_gamma(1.0_dp+halfdf))/halfdf-log(halfdf)))
                        else
                            scales(i,k)=sqrt(g/halfdf)
                        end if
                        if(.not.ieee_is_finite(scales(i,k))) then
                            out%message='Numerical failure in Student-t scale integration'
                            return
                        end if
                    end if
                    z=normal_ppf(u(1+offset:))
                    offsets(:,i,k)=matmul(l(:,2:),z)
                end do
            end do
            out%evaluations=perrep*nrep
        end if
        do i=1,n
            call tail_probability(thresholds(i),p,err)
            out%pvalues(i)=p
            out%errors(i)=err
        end do
        idx=maxloc(thresholds,dim=1)
        out%pvalue_global=out%pvalues(idx)
        out%global_error=out%errors(idx)
        if(rank==1) then
            if(rankone_absolute) then
                out%critical=t_isf(level/2.0_dp,nu)
            else
                out%critical=t_isf(level,nu)
            end if
        else if(independent) then
            p=-expm1_safe(log1p_safe(-level)/real(n,dp))
            out%critical=t_isf(p/tailfactor,nu)
        else
            ! Marginal and union bounds bracket the exact critical value.
            lo=t_isf(level/tailfactor,nu)
            hi=t_isf(level/(tailfactor*real(n,dp)),nu)
            if(.not.ieee_is_finite(lo).or..not.ieee_is_finite(hi)) then
                out%message='Critical value exceeds floating-point range'
                return
            end if
            do i=1,48
                mid=0.5_dp*lo+0.5_dp*hi
                call tail_probability(mid,p,err)
                if(p>level) then
                    lo=mid
                else
                    hi=mid
                end if
                if(hi-lo<=1.0e-9_dp*max(1.0_dp,abs(mid))) exit
            end do
            out%critical=0.5_dp*lo+0.5_dp*hi
        end if
        if(.not.ieee_is_finite(out%critical)) then
            out%message='Critical value exceeds floating-point range'
            return
        end if
        call tail_probability(out%critical,p,out%critical_error)
        maxerr=max(maxval(out%errors),out%critical_error)
        out%converged=out%exact.or.(perrep>=128.and.maxerr<=tol)
        out%status=max_t_budget
        out%message='Estimated integration error exceeds tolerance; increase maxpts'
        if(out%converged) then
            out%status=max_t_success
            out%message='OK'
        end if
        out%reject=out%pvalues<=level
    contains
        subroutine tail_probability(c,p,e)
            real(dp), intent(in) :: c
            real(dp), intent(out) :: p
            real(dp), intent(out) :: e
            real(dp) :: means(nrep),raw,bounded,upper,lower
            integer :: a,b
            e=0.0_dp
            if(rank==1) then
                if(rankone_absolute) then
                    p=1.0_dp
                    if(c>0.0_dp) p=min(1.0_dp,2.0_dp*t_sf(c,nu))
                else
                    p=t_sf(c,nu)
                end if
            else if(independent) then
                if(twosided) then
                    p=1.0_dp
                    if(c>0.0_dp) then
                        raw=2.0_dp*normal_sf(c)
                        if(raw<0.5_dp) then
                            p=-expm1_safe(real(n,dp)*log1p_safe(-raw))
                        else
                            p=1.0_dp-(erf(c/sqrt(2.0_dp)))**n
                        end if
                    end if
                else
                    p=-expm1_safe(real(n,dp)*normal_logcdf(c))
                end if
            else
                if(twosided.and.c<=0.0_dp) then
                    p=1.0_dp
                    return
                end if
                means=0.0_dp
                do b=1,nrep
                    do a=1,perrep
                        means(b)=means(b)+conditional_tail(c*scales(a,b),l(:,1),offsets(:,a,b),twosided)
                    end do
                end do
                means=means/real(perrep,dp)
                raw=sum(means)/real(nrep,dp)
                e=3.0_dp*sqrt(sum((means-raw)**2)/real(nrep*(nrep-1),dp))
                ! Enforce rigorous marginal and union probability bounds.
                ! Report the projection magnitude as additional numerical error.
                lower=min(1.0_dp,tailfactor*t_sf(c,nu))
                upper=min(1.0_dp,real(n,dp)*lower)
                bounded=max(lower,min(upper,raw))
                e=max(e,abs(raw-bounded))
                p=bounded
            end if
            p=max(0.0_dp,min(1.0_dp,p))
        end subroutine tail_probability
    end function multicontrast_pvalues

    function simultaneous_contrasts(params,cov,contrasts,null,df,dist,alternative,alpha,maxpts,seed,abseps) result(out)
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: cov(:,:)
        real(dp), intent(in) :: contrasts(:,:)
        real(dp), intent(in), optional :: null(:)
        real(dp), intent(in), optional :: df
        character(len=*), intent(in), optional :: dist
        character(len=*), intent(in), optional :: alternative
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: maxpts
        integer, intent(in), optional :: seed
        real(dp), intent(in), optional :: abseps
        type(multicontrast_results) :: out
        real(dp), allocatable :: estimate(:),v(:,:),se(:),r(:,:),stat(:),q(:),normalized(:,:),row_scale(:)
        real(dp) :: scale,tol
        integer :: n,k,i,j
        n=size(contrasts,1)
        k=size(params)
        if(n<1.or.n>256.or.k<1.or.size(contrasts,2)/=k) return
        if(size(cov,1)/=k.or.size(cov,2)/=k) return
        if(.not.all(ieee_is_finite(params)).or..not.all(ieee_is_finite(cov)).or. &
            .not.all(ieee_is_finite(contrasts))) return
        scale=maxval(abs(cov))
        if(scale<=0.0_dp) return
        tol=64.0_dp*epsilon(1.0_dp)*max(1,k)
        if(maxval(abs(cov/scale-transpose(cov/scale)))>tol) return
        do j=1,k
            if(cov(j,j)<0.0_dp) return
            if(cov(j,j)==0.0_dp.and.any(cov(j,:)/=0.0_dp)) return
        end do
        allocate(se(n),r(n,n),q(n),row_scale(n))
        q=0.0_dp
        if(present(null)) then
            if(size(null)/=n) return
            if(.not.all(ieee_is_finite(null))) return
            q=null
        end if
        ! Row scaling permits tiny or large restriction coefficients.
        do i=1,n
            row_scale(i)=maxval(abs(contrasts(i,:)))
            if(row_scale(i)<=0.0_dp) return
        end do
        normalized=contrasts/spread(row_scale,2,k)
        v=matmul(matmul(normalized,cov/scale),transpose(normalized))
        estimate=matmul(normalized,params)*row_scale
        do i=1,n
            if(v(i,i)<=0.0_dp.or..not.ieee_is_finite(v(i,i))) then
                out%message='Every contrast must have strictly positive variance'
                return
            end if
            se(i)=sqrt(v(i,i))
        end do
        do i=1,n
            do j=1,n
                r(i,j)=(v(i,j)/se(i))/se(j)
            end do
        end do
        r=0.5_dp*(r+transpose(r))
        do i=1,n
            r(i,i)=1.0_dp
        end do
        se=se*sqrt(scale)*row_scale
        if(any(se<=0.0_dp).or..not.all(ieee_is_finite(se))) return
        stat=(estimate-q)/se
        out=multicontrast_pvalues(stat,r,df,dist,alternative,alpha,maxpts,seed,abseps)
        if(out%status==max_t_invalid) return
        out%estimate=estimate
        out%stderr=se
        allocate(out%conf_low(n),out%conf_high(n))
        out%conf_low=negative_infinity(0.0_dp)
        out%conf_high=positive_infinity(0.0_dp)
        if(out%alternative/='less') out%conf_low=estimate-out%critical*se
        if(out%alternative/='greater') out%conf_high=estimate+out%critical*se
    end function simultaneous_contrasts
end module statsmodels_multicontrast
