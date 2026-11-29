! SPDX-License-Identifier: MIT
! Based on statsmodels.sandbox.stats.stats_dhuard and stats_mstats_short.
module statsmodels_empirical_histogram
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64, max_hist_bins=1000000
    public :: empiricalcdf, plotting_positions, meppf, plotting_positions_w1d
    public :: quantiles, scoreatpercentile, percentileofscore, edf_normal_inverse_transformed
    public :: histogram_distribution, histdist, histdist_from_counts, optimize_binning
    type :: histogram_distribution
        private
        real(dp), allocatable :: edges(:), mass(:), lower(:), upper(:)
        integer, public :: status=1
        character(len=120), public :: message='Not initialized'
    contains
        procedure :: pdf => hist_pdf
        procedure :: cdf => hist_cdf
        procedure :: sf => hist_sf
        procedure :: ppf => hist_ppf
        procedure :: isf => hist_isf
        procedure :: rvs => hist_rvs
        procedure :: bin_edges => hist_edges
        procedure :: probabilities => hist_mass
    end type
    interface plotting_positions
        module procedure positions_vector, positions_matrix
    end interface
    interface meppf
        module procedure positions_vector, positions_matrix
    end interface
    interface quantiles
        module procedure quantiles_vector, quantiles_matrix
    end interface
    interface scoreatpercentile
        module procedure score_vector, score_scalar
    end interface
    interface percentileofscore
        module procedure percentile_vector, percentile_scalar
    end interface
    interface edf_normal_inverse_transformed
        module procedure normal_scores_vector, normal_scores_matrix
    end interface
contains
    pure recursive subroutine merge_indices(x,ind,work,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: ind(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call merge_indices(x,ind,work,lo,mid)
        call merge_indices(x,ind,work,mid+1,hi)
        i=lo; j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=ind(j); j=j+1
            else if (j>hi) then
                work(k)=ind(i); i=i+1
            else if (x(ind(i))<=x(ind(j))) then
                work(k)=ind(i); i=i+1
            else
                work(k)=ind(j); j=j+1
            end if
        end do
        ind(lo:hi)=work(lo:hi)
    end subroutine
    pure function sorted_indices(x,masknan,limit) result(ind)
        real(dp), intent(in) :: x(:)
        logical, intent(in), optional :: masknan
        real(dp), intent(in), optional :: limit(2)
        integer, allocatable :: ind(:),work(:)
        logical, allocatable :: keep(:)
        logical :: omit
        integer :: i
        allocate(ind(0))
        omit=.false.
        if (present(masknan)) omit=masknan
        if (any(.not.ieee_is_finite(x) .and. .not.ieee_is_nan(x))) return
        if (.not.omit .and. any(ieee_is_nan(x))) return
        keep=ieee_is_finite(x)
        if (present(limit)) then
            if (any(ieee_is_nan(limit))) return
            if (limit(1)>=limit(2)) return
            where(keep) keep=x>limit(1) .and. x<limit(2)
        end if
        ind=pack([(i,i=1,size(x))],keep)
        allocate(work(size(ind)))
        call merge_indices(x,ind,work,1,size(ind))
    end function
    pure function lowercase(s) result(t)
        character(len=*), intent(in) :: s
        character(len=len(s)) :: t
        integer :: i,c
        t=s
        do i=1,len(s)
            c=iachar(s(i:i))
            if (c>=65 .and. c<=90) t(i:i)=achar(c+32)
        end do
    end function
    pure logical function valid_ab(a,b)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        valid_ab=ieee_is_finite(a) .and. ieee_is_finite(b) .and. min(a,b)>=0.0_dp .and. max(a,b)<=1.0_dp
    end function
    pure subroutine plotting_parameters(method,a,b)
        character(len=*), intent(in) :: method
        real(dp), intent(out) :: a
        real(dp), intent(out) :: b
        select case(trim(lowercase(method)))
        case('hazen'); a=0.5_dp; b=a
        case('weibull'); a=0.0_dp; b=a
        case('california'); a=1.0_dp; b=0.0_dp
        case('chegodayev'); a=0.3_dp; b=a
        case('cunnane'); a=0.4_dp; b=a
        case('gringorten'); a=0.44_dp; b=a
        case('blom'); a=0.375_dp; b=a
        case default; a=quiet_nan(0.0_dp); b=a
        end select
    end subroutine
    pure function empiricalcdf(data,method,ties,masknan) result(p)
        real(dp), intent(in) :: data(:)
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: ties
        logical, intent(in), optional :: masknan
        real(dp) :: p(size(data)),a,b
        a=0.5_dp; b=a
        if (present(method)) call plotting_parameters(method,a,b)
        p=positions_vector(data,a,b,masknan,ties)
    end function
    pure function positions_vector(data,alpha,beta,masknan,ties) result(p)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: beta
        logical, intent(in), optional :: masknan
        character(len=*), intent(in), optional :: ties
        real(dp) :: p(size(data)),a,b,den,rank
        integer, allocatable :: ind(:)
        integer :: i,j,k,n
        character(len=:), allocatable :: tie
        a=0.4_dp; b=a
        if (present(alpha)) a=alpha
        if (present(beta)) b=beta
        p=quiet_nan(0.0_dp)
        if (.not.valid_ab(a,b)) return
        tie='average'
        if (present(ties)) tie=trim(lowercase(ties))
        if (tie/='average' .and. tie/='ordinal' .and. tie/='min' .and. tie/='max') return
        ind=sorted_indices(data,masknan); n=size(ind)
        if (n==0) return
        den=real(n,dp)+1.0_dp-a-b
        if (den<=0.0_dp) then
            p(ind)=0.5_dp
            return
        end if
        i=1
        do while(i<=n)
            j=i
            do while(j<n)
                if (data(ind(j+1))/=data(ind(i))) exit
                j=j+1
            end do
            do k=i,j
                select case(tie)
                case('average'); rank=0.5_dp*(real(i,dp)+real(j,dp))
                case('ordinal'); rank=real(k,dp)
                case('min'); rank=real(i,dp)
                case('max'); rank=real(j,dp)
                end select
                p(ind(k))=(rank-a)/den
            end do
            i=j+1
        end do
    end function
    pure function positions_matrix(data,alpha,beta,axis,masknan,ties) result(p)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: beta
        integer, intent(in), optional :: axis
        logical, intent(in), optional :: masknan
        character(len=*), intent(in), optional :: ties
        real(dp) :: p(size(data,1),size(data,2))
        integer :: ax,i
        ax=1
        if (present(axis)) ax=axis
        p=quiet_nan(0.0_dp)
        select case(ax)
        case(1)
            do i=1,size(data,2)
                p(:,i)=positions_vector(data(:,i),alpha,beta,masknan,ties)
            end do
        case(2)
            do i=1,size(data,1)
                p(i,:)=positions_vector(data(i,:),alpha,beta,masknan,ties)
            end do
        end select
    end function
    pure function plotting_positions_w1d(data,weights,alpha,beta,method) result(p)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: beta
        character(len=*), intent(in), optional :: method
        real(dp) :: p(size(data)),a,b,total,run,den,w(size(data))
        integer, allocatable :: ind(:)
        integer :: n,i
        character(len=:), allocatable :: mode
        p=quiet_nan(0.0_dp); n=size(data)
        if (n==0) return
        a=0.4_dp; b=a
        if (present(alpha)) a=alpha
        if (present(beta)) b=beta
        if (.not.valid_ab(a,b)) return
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            if (any(.not.ieee_is_finite(weights)) .or. any(weights<=0.0_dp)) return
            w=weights
        end if
        ind=sorted_indices(data)
        if (size(ind)/=n) return
        mode='notnormed'
        if (present(method)) mode=trim(lowercase(method))
        select case(mode)
        case('normed')
            w=w/maxval(w); w=w*(real(n,dp)/sum(w)); total=real(n,dp)
        case('notnormed'); total=sum(w)
        case default; return
        end select
        if (.not.ieee_is_finite(total)) return
        den=total+1.0_dp-a-b
        if (den<=0.0_dp) return
        run=0.0_dp
        do i=1,n
            run=run+w(ind(i))
            if (i==n) run=total
            p(ind(i))=(run-a)/den
        end do
    end function
    pure function quantiles_vector(data,prob,alphap,betap,limit,masknan) result(q)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: prob(:)
        real(dp), intent(in), optional :: alphap
        real(dp), intent(in), optional :: betap
        real(dp), intent(in), optional :: limit(2)
        logical, intent(in), optional :: masknan
        real(dp) :: q(size(prob)),a,b,t
        integer, allocatable :: ind(:)
        integer :: n,i,j
        q=quiet_nan(0.0_dp); a=0.4_dp; b=a
        if (present(alphap)) a=alphap
        if (present(betap)) b=betap
        if (.not.valid_ab(a,b)) return
        ind=sorted_indices(data,masknan,limit); n=size(ind)
        if (n==0) return
        do i=1,size(prob)
            if (.not.ieee_is_finite(prob(i))) cycle
            if (prob(i)<0.0_dp .or. prob(i)>1.0_dp) cycle
            t=a+prob(i)*(real(n,dp)+1.0_dp-a-b)
            if (t<=1.0_dp .or. n==1) then
                q(i)=data(ind(1))
            else if (t>=real(n,dp)) then
                q(i)=data(ind(n))
            else
                j=int(t); q(i)=lerp(data(ind(j)),data(ind(j+1)),t-real(j,dp))
            end if
        end do
    end function
    pure function quantiles_matrix(data,prob,alphap,betap,axis,limit,masknan) result(q)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: prob(:)
        real(dp), intent(in), optional :: alphap
        real(dp), intent(in), optional :: betap
        integer, intent(in), optional :: axis
        real(dp), intent(in), optional :: limit(2)
        logical, intent(in), optional :: masknan
        real(dp), allocatable :: q(:,:)
        integer :: ax,i
        ax=1
        if (present(axis)) ax=axis
        select case(ax)
        case(1)
            allocate(q(size(prob),size(data,2)))
            do i=1,size(data,2)
                q(:,i)=quantiles_vector(data(:,i),prob,alphap,betap,limit,masknan)
            end do
        case(2)
            allocate(q(size(data,1),size(prob)))
            do i=1,size(data,1)
                q(i,:)=quantiles_vector(data(i,:),prob,alphap,betap,limit,masknan)
            end do
        case default; allocate(q(0,0))
        end select
    end function
    pure function score_vector(data,percentile,method,masknan) result(q)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: percentile(:)
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: masknan
        real(dp) :: q(size(percentile)),a,b
        a=0.5_dp; b=a
        if (present(method)) call plotting_parameters(method,a,b)
        q=quantiles_vector(data,percentile/100.0_dp,a,b,masknan=masknan)
    end function
    pure function score_scalar(data,percentile,method,masknan) result(q)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: percentile
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: masknan
        real(dp) :: q,tmp(1)
        tmp=score_vector(data,[percentile],method,masknan); q=tmp(1)
    end function
    pure function percentile_vector(data,score,method,masknan) result(p)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: score(:)
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: masknan
        real(dp) :: p(size(score)),a,b,den,f
        real(dp), allocatable :: v(:),r(:)
        integer, allocatable :: ind(:)
        integer :: n,i,j,k,m,h
        p=quiet_nan(0.0_dp); a=0.5_dp; b=a
        if (present(method)) call plotting_parameters(method,a,b)
        if (.not.valid_ab(a,b)) return
        ind=sorted_indices(data,masknan); n=size(ind)
        if (n==0) return
        allocate(v(n),r(n)); den=real(n,dp)+1.0_dp-a-b
        i=1; m=0
        do while(i<=n)
            j=i
            do while(j<n)
                if (data(ind(j+1))/=data(ind(i))) exit
                j=j+1
            end do
            m=m+1; v(m)=data(ind(i)); r(m)=(0.5_dp*(real(i,dp)+real(j,dp))-a)/den
            i=j+1
        end do
        do k=1,size(score)
            if (ieee_is_nan(score(k))) cycle
            if (score(k)<v(1)) then
                p(k)=0.0_dp
            else if (score(k)>v(m)) then
                p(k)=100.0_dp
            else if (score(k)==v(m)) then
                p(k)=100.0_dp*r(m)
            else
                h=lower_bin(v(:m),score(k)); f=fraction(v(h),v(h+1),score(k))
                p(k)=100.0_dp*lerp(r(h),r(h+1),f)
            end if
        end do
    end function
    pure function percentile_scalar(data,score,method,masknan) result(p)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in) :: score
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: masknan
        real(dp) :: p,tmp(1)
        tmp=percentile_vector(data,[score],method,masknan); p=tmp(1)
    end function
    pure function normal_scores_vector(data,alpha,beta,masknan,ties) result(z)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: beta
        logical, intent(in), optional :: masknan
        character(len=*), intent(in), optional :: ties
        real(dp) :: z(size(data)),a,b
        a=0.375_dp; b=a
        if (present(alpha)) a=alpha
        if (present(beta)) b=beta
        z=normal_ppf(positions_vector(data,a,b,masknan,ties))
    end function
    pure function normal_scores_matrix(data,alpha,beta,axis,masknan,ties) result(z)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: beta
        integer, intent(in), optional :: axis
        logical, intent(in), optional :: masknan
        character(len=*), intent(in), optional :: ties
        real(dp) :: z(size(data,1),size(data,2)),a,b
        a=0.375_dp; b=a
        if (present(alpha)) a=alpha
        if (present(beta)) b=beta
        z=normal_ppf(positions_matrix(data,a,b,axis,masknan,ties))
    end function
    pure elemental real(dp) function lerp(a,b,t) result(y)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: t
        if (t<=0.0_dp) then
            y=a
        else if (t>=1.0_dp) then
            y=b
        else if ((a>=0.0_dp .and. b>=0.0_dp) .or. (a<=0.0_dp .and. b<=0.0_dp)) then
            y=a+t*(b-a)
        else
            y=(1.0_dp-t)*a+t*b
        end if
    end function
    pure elemental real(dp) function fraction(a,b,x) result(y)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: x
        if (a<0.0_dp .and. b>0.0_dp .and. max(-a,b)>0.5_dp*huge(a)) then
            y=(0.5_dp*x-0.5_dp*a)/(0.5_dp*b-0.5_dp*a)
        else
            y=(x-a)/(b-a)
        end if
        y=max(0.0_dp,min(1.0_dp,y))
    end function
    pure integer function lower_bin(edges,x) result(i)
        real(dp), intent(in) :: edges(:)
        real(dp), intent(in) :: x
        integer :: lo,hi,m
        lo=1; hi=size(edges)
        do while(hi-lo>1)
            m=lo+(hi-lo)/2
            if (x>=edges(m)) then
                lo=m
            else
                hi=m
            end if
        end do
        i=lo
    end function
    pure integer function optimize_binning(data,method,max_bins) result(nb)
        real(dp), intent(in) :: data(:)
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: max_bins
        real(dp), allocatable :: x(:)
        real(dp) :: scale,r,w,q(2),m
        integer :: n,cap
        character(len=:), allocatable :: mode
        nb=0; n=size(data)
        if (n==0 .or. any(.not.ieee_is_finite(data))) return
        cap=max_hist_bins
        if (present(max_bins)) cap=min(cap,max_bins)
        if (cap<1) return
        mode='freedman'
        if (present(method)) mode=trim(lowercase(method))
        if (mode/='freedman' .and. mode/='fd' .and. mode/='scott') return
        scale=maxval(abs(data))
        if (scale==0.0_dp) then
            nb=1; return
        end if
        if (scale<=0.5_dp*huge(scale)) then
            x=(data-data(1))/scale
        else
            x=data/scale-data(1)/scale
        end if
        r=maxval(x)-minval(x)
        if (r==0.0_dp) then
            nb=1; return
        end if
        x=x/r
        if (mode/='scott') then
            q=quantiles_vector(x,[0.25_dp,0.75_dp],0.5_dp,0.5_dp); w=2.0_dp*(q(2)-q(1))
        else
            w=0.0_dp
        end if
        if (w<=0.0_dp) then
            m=sum(x)/real(n,dp); w=3.49_dp*sqrt(sum((x-m)**2)/real(n,dp))
        end if
        w=w/real(n,dp)**(1.0_dp/3.0_dp)
        if (w<=0.0_dp) then
            nb=1
        else if (w<=1.0_dp/real(cap,dp)) then
            nb=cap
        else
            nb=max(1,ceiling(1.0_dp/w))
        end if
    end function
    function histdist_from_counts(edges,counts) result(res)
        real(dp), intent(in) :: edges(:)
        real(dp), intent(in) :: counts(:)
        type(histogram_distribution) :: res
        real(dp) :: s,total
        integer :: n,i
        n=size(counts)
        res%message='Need finite increasing edges and nonnegative bin counts'
        if (n<1 .or. n>max_hist_bins .or. size(edges)/=n+1) return
        if (any(.not.ieee_is_finite(edges)) .or. any(.not.ieee_is_finite(counts))) return
        if (any(counts<0.0_dp) .or. any(edges(2:)<=edges(:n))) return
        s=maxval(counts)
        if (s<=0.0_dp) return
        res%edges=edges; res%mass=counts/s; total=sum(res%mass); res%mass=res%mass/total
        allocate(res%lower(0:n),res%upper(1:n+1))
        res%lower(0)=0.0_dp; res%upper(n+1)=0.0_dp
        do i=1,n
            res%lower(i)=res%lower(i-1)+res%mass(i)
            res%upper(n+1-i)=res%upper(n+2-i)+res%mass(n+1-i)
        end do
        res%lower=min(1.0_dp,res%lower); res%upper=min(1.0_dp,res%upper)
        res%lower(n)=1.0_dp; res%upper(1)=1.0_dp
        res%status=0; res%message='OK'
    end function
    function histdist(data,edges,bins,method,weights) result(res)
        real(dp), intent(in) :: data(:)
        real(dp), intent(in), optional :: edges(:)
        integer, intent(in), optional :: bins
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: weights(:)
        type(histogram_distribution) :: res
        real(dp), allocatable :: e(:),c(:),w(:)
        real(dp) :: lo,hi,delta
        integer :: n,b,i,j
        res%message='Invalid sample, binning, or weights'; n=size(data)
        if (n==0 .or. any(.not.ieee_is_finite(data))) return
        allocate(w(n)); w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            if (any(.not.ieee_is_finite(weights)) .or. any(weights<0.0_dp)) return
            if (maxval(weights)<=0.0_dp) return
            w=weights/maxval(weights)
        end if
        if (present(edges)) then
            if (present(bins) .or. present(method)) return
            b=size(edges)-1
            if (b<1 .or. b>max_hist_bins) return
            e=edges
        else
            if (present(bins)) then
                if (present(method)) return
                b=bins
            else
                b=optimize_binning(data,method)
            end if
            if (b<1 .or. b>max_hist_bins) return
            lo=minval(data); hi=maxval(data)
            if (lo==hi) then
                delta=max(0.5_dp,abs(lo)*1.0e-6_dp)
                if (lo>-huge(lo)+delta) lo=lo-delta
                if (hi<huge(hi)-delta) hi=hi+delta
            end if
            do
                allocate(e(b+1))
                do i=1,b+1
                    e(i)=lerp(lo,hi,real(i-1,dp)/real(b,dp))
                end do
                if (all(e(2:)>e(:b))) exit
                if (present(bins) .or. b==1) return
                deallocate(e); b=max(1,b/2)
            end do
        end if
        if (any(.not.ieee_is_finite(e)) .or. any(e(2:)<=e(:b))) return
        if (any((data<e(1) .or. data>e(b+1)) .and. w>0.0_dp)) return
        allocate(c(b)); c=0.0_dp
        do i=1,n
            if (w(i)==0.0_dp) cycle
            j=lower_bin(e,data(i)); c(j)=c(j)+w(i)
        end do
        res=histdist_from_counts(e,c)
    end function
    pure elemental real(dp) function hist_pdf(self,x) result(y)
        class(histogram_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        integer :: i
        real(dp) :: a,b
        y=quiet_nan(0.0_dp)
        if (self%status/=0 .or. ieee_is_nan(x)) return
        y=0.0_dp
        if (x<self%edges(1) .or. x>=self%edges(size(self%edges))) return
        i=lower_bin(self%edges,x); a=self%edges(i); b=self%edges(i+1)
        if (a<0.0_dp .and. b>0.0_dp .and. max(-a,b)>0.5_dp*huge(a)) then
            y=(0.5_dp*self%mass(i))/(0.5_dp*b-0.5_dp*a)
        else
            y=self%mass(i)/(b-a)
        end if
    end function
    pure elemental real(dp) function hist_cdf(self,x) result(y)
        class(histogram_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        integer :: i
        y=quiet_nan(0.0_dp)
        if (self%status/=0 .or. ieee_is_nan(x)) return
        if (x<=self%edges(1)) then
            y=0.0_dp
        else if (x>=self%edges(size(self%edges))) then
            y=1.0_dp
        else
            i=lower_bin(self%edges,x)
            y=min(1.0_dp,self%lower(i-1)+self%mass(i)*fraction(self%edges(i),self%edges(i+1),x))
        end if
    end function
    pure elemental real(dp) function hist_sf(self,x) result(y)
        class(histogram_distribution), intent(in) :: self
        real(dp), intent(in) :: x
        integer :: i
        y=quiet_nan(0.0_dp)
        if (self%status/=0 .or. ieee_is_nan(x)) return
        if (x<=self%edges(1)) then
            y=1.0_dp
        else if (x>=self%edges(size(self%edges))) then
            y=0.0_dp
        else
            i=lower_bin(self%edges,x)
            y=min(1.0_dp,self%upper(i+1)+self%mass(i)*fraction(-self%edges(i+1),-self%edges(i),-x))
        end if
    end function
    pure elemental real(dp) function hist_ppf(self,p) result(x)
        class(histogram_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        integer :: lo,hi,i,n
        real(dp) :: t
        x=quiet_nan(0.0_dp)
        if (self%status/=0 .or. .not.ieee_is_finite(p)) return
        if (p<0.0_dp .or. p>1.0_dp) return
        n=size(self%mass)
        if (p==0.0_dp) then
            x=self%edges(1); return
        else if (p==1.0_dp) then
            x=self%edges(n+1); return
        end if
        lo=1; hi=n
        do while(lo<hi)
            i=lo+(hi-lo)/2
            if (self%lower(i)>=p) then
                hi=i
            else
                lo=i+1
            end if
        end do
        i=lo
        if (self%mass(i)<=0.0_dp) then
            x=self%edges(i); return
        end if
        t=(p-self%lower(i-1))/self%mass(i); x=lerp(self%edges(i),self%edges(i+1),t)
    end function
    pure elemental real(dp) function hist_isf(self,p) result(x)
        class(histogram_distribution), intent(in) :: self
        real(dp), intent(in) :: p
        integer :: lo,hi,i,n
        real(dp) :: t
        x=quiet_nan(0.0_dp)
        if (self%status/=0 .or. .not.ieee_is_finite(p)) return
        if (p<0.0_dp .or. p>1.0_dp) return
        n=size(self%mass)
        if (p==0.0_dp) then
            x=self%edges(n+1); return
        else if (p==1.0_dp) then
            x=self%edges(1); return
        end if
        lo=1; hi=n
        do while(lo<hi)
            i=lo+(hi-lo)/2
            if (self%upper(i+1)<=p) then
                hi=i
            else
                lo=i+1
            end if
        end do
        i=lo
        if (self%mass(i)<=0.0_dp) then
            x=self%edges(i); return
        end if
        t=(p-self%upper(i+1))/self%mass(i); x=lerp(self%edges(i+1),self%edges(i),t)
    end function
    function hist_rvs(self,n) result(x)
        class(histogram_distribution), intent(in) :: self
        integer, intent(in) :: n
        real(dp), allocatable :: x(:)
        allocate(x(max(0,n))); call random_number(x); x=self%ppf(x)
    end function
    pure function hist_edges(self) result(e)
        class(histogram_distribution), intent(in) :: self
        real(dp), allocatable :: e(:)
        allocate(e(0))
        if (self%status==0) e=self%edges
    end function
    pure function hist_mass(self) result(m)
        class(histogram_distribution), intent(in) :: self
        real(dp), allocatable :: m(:)
        allocate(m(0))
        if (self%status==0) m=self%mass
    end function
end module statsmodels_empirical_histogram
