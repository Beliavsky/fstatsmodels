! SPDX-License-Identifier: MIT
! Based on the polynomial WLS and kernel smoothing interfaces in
! statsmodels.sandbox.nonparametric.smoothers. Local polynomial extension.
module statsmodels_polynomial_smoothers
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg_svd, only : svd
    use scifort_linalg, only : linalg_status_success
    use scifort_normal, only : normal_ppf
    use scifort_student_t, only : t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: smoother_success=0, smoother_invalid=1, smoother_rank_deficient=2, &
        smoother_no_support=3, smoother_numerical=4
    integer, parameter :: max_degree=32
    public :: poly_smoother_fit, kernel_smoother_fit, local_polynomial_predict, local_polynomial_cv
    public :: poly_smoother_results, kernel_smoother_results, smoother_prediction, smoother_kernel_callback

    abstract interface
        function smoother_kernel_callback(u) result(w)
            import dp
            real(dp), intent(in) :: u
            real(dp) :: w
        end function
    end interface

    type :: smoother_prediction
        real(dp), allocatable :: mean(:), derivative(:), variance(:), stderr(:), lower(:), upper(:), noise_variance(:)
        integer, allocatable :: point_status(:), rank(:)
        integer :: status=smoother_invalid
    end type

    type :: poly_smoother_results
        real(dp), allocatable :: coef(:), covariance(:,:), fittedvalues(:), resid(:)
        real(dp) :: center=0.0_dp, scale=1.0_dp, sigma2=0.0_dp, weight_scale=1.0_dp
        integer :: status=smoother_invalid, degree=0, rank=0, nobs=0, df_resid=0
        real(dp), allocatable, private :: xtrain(:)
    contains
        procedure :: predict => poly_predict
    end type

    type :: kernel_smoother_results
        real(dp), allocatable :: fittedvalues(:), resid(:), cv_bandwidths(:), cv_scores(:)
        real(dp) :: bandwidth=0.0_dp, cv_score=0.0_dp
        integer :: degree=0, nobs=0, status=smoother_invalid
        integer, allocatable :: point_status(:)
        character(len=20) :: kernel='gaussian'
        logical :: robust=.false.
        real(dp), allocatable, private :: xtrain(:), ytrain(:), weights(:)
        procedure(smoother_kernel_callback), pointer, nopass, private :: custom=>null()
    contains
        procedure :: predict => kernel_predict
    end type
contains
    pure real(dp) function nan_value() result(v)
        v=ieee_value(0.0_dp,ieee_quiet_nan)
    end function

    pure subroutine chebyshev(z,b,d)
        real(dp), intent(in) :: z
        real(dp), intent(out) :: b(:)
        real(dp), intent(out) :: d(:)
        integer :: j
        b(1)=1.0_dp
        d(1)=0.0_dp
        if (size(b)<2) return
        b(2)=z
        d(2)=1.0_dp
        do j=3,size(b)
            b(j)=2.0_dp*z*b(j-1)-b(j-2)
            d(j)=2.0_dp*(b(j-1)+z*d(j-1))-d(j-2)
        end do
    end subroutine

    logical function valid_data(x,y,w,degree) result(ok)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: degree
        ok=.false.
        if (size(x)/=size(y).or.size(x)/=size(w).or.size(x)<1) return
        if (degree<0.or.degree>max_degree) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(w))) return
        if (any(w<0.0_dp).or..not.any(w>0.0_dp)) return
        ok=.true.
    end function

    subroutine weighted_decomp(z,y,w,coef,u,s,vh,r,st)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(out) :: coef(:)
        real(dp), intent(out) :: u(:,:)
        real(dp), intent(out) :: s(:)
        real(dp), intent(out) :: vh(:,:)
        integer, intent(out) :: r
        integer, intent(out) :: st
        real(dp) :: a(size(z),size(coef)), b(size(coef)), db(size(coef)), wy(size(z)), offset, cutoff
        integer :: i,j,m,info
        m=size(coef)
        coef=0.0_dp
        r=0
        st=smoother_rank_deficient
        if (count(w>0.0_dp)<m) return
        a=0.0_dp
        wy=0.0_dp
        offset=y(maxloc(w,dim=1))
        do i=1,size(z)
            if (w(i)<=0.0_dp) cycle
            call chebyshev(z(i),b,db)
            a(i,:)=sqrt(w(i))*b
            wy(i)=sqrt(w(i))*(y(i)-offset)
        end do
        st=smoother_numerical
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(wy))) return
        call svd(a,u,s,vh,info)
        if (info/=linalg_status_success) return
        cutoff=epsilon(1.0_dp)*real(max(size(z),m),dp)*s(1)
        r=count(s>cutoff)
        st=smoother_rank_deficient
        if (r<m) return
        do j=1,m
            b(j)=dot_product(u(:,j),wy)/s(j)
        end do
        coef=matmul(transpose(vh),b)
        coef(1)=coef(1)+offset
        st=smoother_numerical
        if (.not.all(ieee_is_finite(coef))) return
        st=smoother_success
    end subroutine

    function poly_smoother_fit(x,y,degree,weights) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: degree
        real(dp), intent(in), optional :: weights(:)
        type(poly_smoother_results) :: fit
        real(dp), allocatable :: w(:),z(:),u(:,:),s(:),vh(:,:),b(:),db(:),v(:,:)
        real(dp) :: lo,hi,s2
        integer :: n,m,i,j
        n=size(x)
        allocate(w(n))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            w=weights
        end if
        if (.not.valid_data(x,y,w,degree)) return
        m=degree+1
        fit%degree=degree
        fit%nobs=count(w>0.0_dp)
        fit%status=smoother_rank_deficient
        if (fit%nobs<m) return
        fit%weight_scale=maxval(w)
        w=w/fit%weight_scale
        fit%nobs=count(w>0.0_dp)
        lo=minval(x,mask=w>0.0_dp)
        hi=maxval(x,mask=w>0.0_dp)
        fit%center=lo/2.0_dp+hi/2.0_dp
        fit%scale=max(abs(lo-fit%center),abs(hi-fit%center))
        if (fit%scale==0.0_dp) fit%scale=1.0_dp
        allocate(z(n),u(n,m),s(m),vh(m,m),b(m),db(m),v(m,m))
        z=(x-fit%center)/fit%scale
        allocate(fit%coef(m))
        call weighted_decomp(z,y,w,fit%coef,u,s,vh,fit%rank,fit%status)
        if (fit%status/=smoother_success) return
        allocate(fit%fittedvalues(n),fit%resid(n),fit%covariance(m,m))
        do i=1,n
            call chebyshev(z(i),b,db)
            fit%fittedvalues(i)=dot_product(b,fit%coef)
        end do
        fit%resid=y-fit%fittedvalues
        fit%xtrain=x
        fit%df_resid=fit%nobs-m
        fit%sigma2=nan_value()
        fit%covariance=nan_value()
        if (fit%df_resid>0) then
            s2=0.0_dp
            do i=1,n
                if (w(i)>0.0_dp) s2=s2+(sqrt(w(i))*fit%resid(i))**2
            end do
            s2=s2/real(fit%df_resid,dp)
            fit%sigma2=s2*fit%weight_scale
            do j=1,m
                v(:,j)=vh(j,:)/s(j)
            end do
            fit%covariance=matmul(v,transpose(v))*s2
        end if
        if (.not.all(ieee_is_finite(fit%fittedvalues))) fit%status=smoother_numerical
    end function

    subroutine allocate_prediction(p,n)
        type(smoother_prediction), intent(out) :: p
        integer, intent(in) :: n
        allocate(p%mean(n),p%derivative(n),p%variance(n),p%stderr(n),p%lower(n),p%upper(n), &
            p%noise_variance(n),p%rank(n),p%point_status(n))
        p%mean=nan_value()
        p%derivative=nan_value()
        p%variance=nan_value()
        p%stderr=nan_value()
        p%lower=nan_value()
        p%upper=nan_value()
        p%noise_variance=nan_value()
        p%rank=0
        p%point_status=smoother_invalid
    end subroutine

    function poly_predict(self,x,alpha) result(p)
        class(poly_smoother_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:)
        real(dp), intent(in), optional :: alpha
        type(smoother_prediction) :: p
        real(dp) :: a,crit,z
        real(dp), allocatable :: q(:),b(:),db(:)
        integer :: i,m
        if (self%status/=smoother_success) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.ieee_is_finite(a).or.a<=0.0_dp.or.a>=1.0_dp) return
        m=self%degree+1
        if (present(x)) then
            q=x
        else
            q=self%xtrain
        end if
        call allocate_prediction(p,size(q))
        allocate(b(m),db(m))
        crit=nan_value()
        if (self%df_resid>0) crit=-t_ppf(a/2.0_dp,real(self%df_resid,dp))
        do i=1,size(q)
            if (.not.ieee_is_finite(q(i))) cycle
            z=(q(i)-self%center)/self%scale
            call chebyshev(z,b,db)
            p%mean(i)=dot_product(b,self%coef)
            p%derivative(i)=dot_product(db,self%coef)/self%scale
            p%point_status(i)=smoother_success
            p%rank(i)=self%rank
            if (.not.ieee_is_finite(p%mean(i)).or..not.ieee_is_finite(p%derivative(i))) &
                p%point_status(i)=smoother_numerical
            if (self%df_resid<=0) cycle
            p%variance(i)=max(0.0_dp,dot_product(b,matmul(self%covariance,b)))
            p%stderr(i)=sqrt(p%variance(i))
            p%noise_variance(i)=self%sigma2
            p%lower(i)=p%mean(i)-crit*p%stderr(i)
            p%upper(i)=p%mean(i)+crit*p%stderr(i)
        end do
        p%status=maxval(p%point_status)
        if (size(q)==0) p%status=smoother_success
    end function

    logical function valid_kernel(kernel,custom) result(ok)
        character(len=*), intent(in) :: kernel
        procedure(smoother_kernel_callback), optional :: custom
        if (present(custom)) then
            ok=.true.
            return
        end if
        select case(kernel)
        case('gaussian','uniform','triangular','epanechnikov','biweight','triweight','tricube')
            ok=.true.
        case default
            ok=.false.
        end select
    end function

    subroutine local_at(x,y,obsw,q,h,degree,kernel,robust,skip,mean,slope,var,noise,rank,st,custom,only_mean)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: obsw(:)
        real(dp), intent(in) :: q
        real(dp), intent(in) :: h
        integer, intent(in) :: degree
        character(len=*), intent(in) :: kernel
        logical, intent(in) :: robust
        integer, intent(in) :: skip
        real(dp), intent(out) :: mean
        real(dp), intent(out) :: slope
        real(dp), intent(out) :: var
        real(dp), intent(out) :: noise
        integer, intent(out) :: rank
        integer, intent(out) :: st
        procedure(smoother_kernel_callback), optional :: custom
        logical, intent(in), optional :: only_mean
        real(dp), allocatable :: z(:),w(:),u(:,:),s(:),vh(:,:),coef(:),b(:),db(:),lin(:),r(:),v(:),lev(:)
        real(dp) :: t,kval,lmax,xscale,den,ss
        integer :: n,m,i,j
        mean=nan_value()
        slope=nan_value()
        var=nan_value()
        noise=nan_value()
        rank=0
        st=smoother_invalid
        if (.not.ieee_is_finite(q)) return
        n=size(x)
        m=degree+1
        allocate(z(n),w(n))
        z=x-q
        st=smoother_numerical
        if (.not.all(ieee_is_finite(z))) return
        w=-huge(1.0_dp)
        do i=1,n
            if (i==skip.or.obsw(i)<=0.0_dp) cycle
            t=z(i)/h
            if (.not.ieee_is_finite(t)) cycle
            if (present(custom)) then
                kval=custom(t)
                st=smoother_invalid
                if (.not.ieee_is_finite(kval).or.kval<0.0_dp) return
                if (kval>0.0_dp) w(i)=log(obsw(i))+log(kval)
            else if (kernel=='gaussian') then
                if (abs(t)<sqrt(huge(1.0_dp))) w(i)=log(obsw(i))-0.5_dp*t*t
            else if (abs(t)<=1.0_dp) then
                select case(kernel)
                case('uniform')
                    kval=1.0_dp
                case('triangular')
                    kval=1.0_dp-abs(t)
                case('epanechnikov')
                    kval=1.0_dp-t*t
                case('biweight')
                    kval=(1.0_dp-t*t)**2
                case('triweight')
                    kval=(1.0_dp-t*t)**3
                case('tricube')
                    kval=(1.0_dp-abs(t)**3)**3
                case default
                    return
                end select
                if (kval>0.0_dp) w(i)=log(obsw(i))+log(kval)
            end if
        end do
        lmax=maxval(w)
        st=smoother_no_support
        if (lmax==-huge(1.0_dp)) return
        where(w>-huge(1.0_dp))
            w=exp(w-lmax)
        elsewhere
            w=0.0_dp
        end where
        xscale=maxval(abs(z),mask=w>0.0_dp)
        if (xscale==0.0_dp) xscale=1.0_dp
        where(w>0.0_dp)
            z=z/xscale
        elsewhere
            z=0.0_dp
        end where
        allocate(u(n,m),s(m),vh(m,m),coef(m),b(m),db(m))
        call weighted_decomp(z,y,w,coef,u,s,vh,rank,st)
        if (st/=smoother_success) return
        call chebyshev(0.0_dp,b,db)
        mean=dot_product(b,coef)
        slope=dot_product(db,coef)/xscale
        if (.not.ieee_is_finite(mean).or..not.ieee_is_finite(slope)) then
            st=smoother_numerical
            return
        end if
        if (present(only_mean)) then
            if (only_mean) return
        end if
        allocate(lin(n),r(n),v(m),lev(n))
        do j=1,m
            v(j)=dot_product(vh(j,:),b)/s(j)
        end do
        lin=sqrt(w)*matmul(u,v)
        r=0.0_dp
        do i=1,n
            if (w(i)<=0.0_dp) cycle
            call chebyshev(z(i),b,db)
            r(i)=y(i)-dot_product(b,coef)
        end do
        lev=sum(u*u,dim=2)
        den=sum(w*max(0.0_dp,1.0_dp-lev))
        if (count(w>0.0_dp)<=m.or.den<=epsilon(1.0_dp)*sum(w)*real(m,dp)) return
        ss=sum((sqrt(w)*r)**2)
        noise=ss/den
        var=noise*sum(lin*lin)
        if (robust) var=sum((lin*r)**2)
    end subroutine

    function local_polynomial_predict(x,y,points,bandwidth,degree,kernel,weights,alpha,robust,custom) result(p)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: points(:)
        real(dp), intent(in) :: bandwidth
        integer, intent(in), optional :: degree
        character(len=*), intent(in), optional :: kernel
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: robust
        procedure(smoother_kernel_callback), optional :: custom
        type(smoother_prediction) :: p
        real(dp), allocatable :: w(:)
        real(dp) :: a,crit
        integer :: i,d
        logical :: rb
        character(len=20) :: name
        d=0
        if (present(degree)) d=degree
        name='gaussian'
        if (present(kernel)) name=kernel
        if (present(kernel)) then
            if (len_trim(kernel)>len(name).and..not.present(custom)) return
        end if
        rb=.false.
        if (present(robust)) rb=robust
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.ieee_is_finite(a).or.a<=0.0_dp.or.a>=1.0_dp) return
        if (.not.ieee_is_finite(bandwidth).or.bandwidth<=0.0_dp) return
        allocate(w(size(x)))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=size(x)) return
            w=weights
        end if
        if (.not.valid_data(x,y,w,d).or..not.valid_kernel(name,custom)) return
        call allocate_prediction(p,size(points))
        crit=-normal_ppf(a/2.0_dp)
        do i=1,size(points)
            call local_at(x,y,w,points(i),bandwidth,d,name,rb,0,p%mean(i),p%derivative(i), &
                p%variance(i),p%noise_variance(i),p%rank(i),p%point_status(i),custom)
            if (p%point_status(i)/=smoother_success) cycle
            if (.not.ieee_is_finite(p%variance(i))) cycle
            p%stderr(i)=sqrt(max(0.0_dp,p%variance(i)))
            p%lower(i)=p%mean(i)-crit*p%stderr(i)
            p%upper(i)=p%mean(i)+crit*p%stderr(i)
        end do
        p%status=smoother_success
        if (size(points)>0) p%status=maxval(p%point_status)
    end function

    function local_polynomial_cv(x,y,bandwidth,degree,kernel,weights,custom) result(score)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: bandwidth
        integer, intent(in), optional :: degree
        character(len=*), intent(in), optional :: kernel
        real(dp), intent(in), optional :: weights(:)
        procedure(smoother_kernel_callback), optional :: custom
        real(dp) :: score,mu,slope,var,noise,ss
        real(dp), allocatable :: w(:)
        integer :: d,i,r,st
        character(len=20) :: name
        score=huge(1.0_dp)
        d=0
        if (present(degree)) d=degree
        name='gaussian'
        if (present(kernel)) name=kernel
        if (present(kernel)) then
            if (len_trim(kernel)>len(name).and..not.present(custom)) return
        end if
        if (.not.ieee_is_finite(bandwidth).or.bandwidth<=0.0_dp) return
        allocate(w(size(x)))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=size(x)) return
            w=weights
        end if
        if (.not.valid_data(x,y,w,d).or..not.valid_kernel(name,custom)) return
        if (count(w>0.0_dp)<=d+1) return
        w=w/maxval(w)
        ss=0.0_dp
        do i=1,size(x)
            if (w(i)<=0.0_dp) cycle
            call local_at(x,y,w,x(i),bandwidth,d,name,.false.,i,mu,slope,var,noise,r,st,custom,only_mean=.true.)
            if (st/=smoother_success) return
            ss=ss+(sqrt(w(i))*(y(i)-mu))**2
        end do
        if (ieee_is_finite(ss)) score=ss/sum(w)
    end function

    function kernel_smoother_fit(x,y,bandwidth,degree,kernel,weights,bandwidths,robust,custom) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in), optional :: bandwidth
        integer, intent(in), optional :: degree
        character(len=*), intent(in), optional :: kernel
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: bandwidths(:)
        logical, intent(in), optional :: robust
        procedure(smoother_kernel_callback), optional :: custom
        type(kernel_smoother_results) :: fit
        type(smoother_prediction) :: p
        real(dp), allocatable :: w(:)
        real(dp) :: span,lo,hi,base
        integer :: i,best
        allocate(w(size(x)))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=size(x)) return
            w=weights
        end if
        if (present(degree)) fit%degree=degree
        if (present(kernel)) fit%kernel=kernel
        if (present(kernel)) then
            if (len_trim(kernel)>len(fit%kernel).and..not.present(custom)) return
        end if
        if (present(robust)) fit%robust=robust
        if (.not.valid_data(x,y,w,fit%degree).or..not.valid_kernel(fit%kernel,custom)) return
        if (present(bandwidth).and.present(bandwidths)) return
        if (present(bandwidth)) then
            if (.not.ieee_is_finite(bandwidth).or.bandwidth<=0.0_dp) return
            fit%bandwidth=bandwidth
            fit%cv_score=nan_value()
        else
            if (present(bandwidths)) then
                if (size(bandwidths)<1.or..not.all(ieee_is_finite(bandwidths)).or.any(bandwidths<=0.0_dp)) return
                fit%cv_bandwidths=bandwidths
            else
                lo=minval(x,mask=w>0.0_dp)
                hi=maxval(x,mask=w>0.0_dp)
                span=hi/2.0_dp-lo/2.0_dp
                if (span<=0.0_dp) span=1.0_dp
                base=span*real(count(w>0.0_dp),dp)**(-1.0_dp/real(2*fit%degree+5,dp))
                fit%cv_bandwidths=base*[0.125_dp,0.25_dp,0.5_dp,1.0_dp,2.0_dp,4.0_dp,8.0_dp]
            end if
            allocate(fit%cv_scores(size(fit%cv_bandwidths)))
            do i=1,size(fit%cv_bandwidths)
                fit%cv_scores(i)=local_polynomial_cv(x,y,fit%cv_bandwidths(i),fit%degree,fit%kernel,w,custom)
            end do
            best=minloc(fit%cv_scores,dim=1)
            fit%cv_score=fit%cv_scores(best)
            if (fit%cv_score==huge(1.0_dp)) then
                fit%status=smoother_rank_deficient
                return
            end if
            fit%bandwidth=fit%cv_bandwidths(best)
        end if
        if (present(custom)) fit%custom=>custom
        fit%xtrain=x
        fit%ytrain=y
        fit%weights=w
        fit%nobs=size(x)
        p=local_polynomial_predict(x,y,x,fit%bandwidth,fit%degree,fit%kernel,w,robust=fit%robust,custom=custom)
        fit%status=p%status
        if (allocated(p%mean)) then
            fit%fittedvalues=p%mean
            fit%point_status=p%point_status
            fit%resid=y-p%mean
        end if
    end function

    function kernel_predict(self,x,alpha) result(p)
        class(kernel_smoother_results), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: alpha
        type(smoother_prediction) :: p
        if (.not.allocated(self%xtrain)) return
        if (associated(self%custom)) then
            p=local_polynomial_predict(self%xtrain,self%ytrain,x,self%bandwidth,self%degree,self%kernel, &
                self%weights,alpha,self%robust,self%custom)
        else
            p=local_polynomial_predict(self%xtrain,self%ytrain,x,self%bandwidth,self%degree,self%kernel, &
                self%weights,alpha,self%robust)
        end if
    end function
end module statsmodels_polynomial_smoothers
