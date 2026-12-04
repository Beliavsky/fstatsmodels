! SPDX-License-Identifier: MIT
! Independent array-oriented port of the numerical LocalProjections API in
! statsmodels 0.15.0 (tsa.vector_ar.local_proj). Jorda (2005).
module statsmodels_local_projections
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : svd
    use scifort_normal, only : normal_isf
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: lp_success=0, lp_invalid=1, lp_rank_deficient=2, lp_numerical=3
    public :: local_projections_fit, local_projections_results

    type :: local_projections_results
        real(dp), allocatable :: irfs(:,:,:)      !! (0:H, response, shock)
        real(dp), allocatable :: stderr(:,:,:)    !! uncorrected Newey-West standard errors
        integer, allocatable :: shock_idx(:)      !! one-based endogenous column indices
        integer, allocatable :: nw_lags(:)        !! bandwidth for each horizon 0:H
        integer :: nobs=0, horizons=0, lags=0, rank=0, nregressors=0
        integer :: status=lp_invalid
        character(len=160) :: message='Not fitted'
    contains
        procedure :: conf_int => lp_conf_int
        procedure :: cumulative_effects => lp_cumulative_effects
    end type local_projections_results

    interface local_projections_fit
        module procedure lp_fit_matrix, lp_fit_matrix_single, lp_fit_vector
    end interface

contains

    function lp_fit_vector(endog, shock_idx, lags, horizons, exog, trend, nw_lags) result(out)
        real(dp), intent(in) :: endog(:)
        integer, optional, intent(in) :: shock_idx
        integer, optional, intent(in) :: lags
        integer, optional, intent(in) :: horizons
        real(dp), optional, intent(in) :: exog(:,:)
        character(len=*), optional, intent(in) :: trend
        integer, optional, intent(in) :: nw_lags
        type(local_projections_results) :: out
        integer :: j
        j=1
        if (present(shock_idx)) j=shock_idx
        out=lp_fit_matrix(reshape(endog,[size(endog),1]),[j],lags,horizons,exog,trend,nw_lags)
    end function lp_fit_vector

    function lp_fit_matrix_single(endog, shock_idx, lags, horizons, exog, trend, nw_lags) result(out)
        real(dp), intent(in) :: endog(:,:)
        integer, intent(in) :: shock_idx
        integer, optional, intent(in) :: lags
        integer, optional, intent(in) :: horizons
        real(dp), optional, intent(in) :: exog(:,:)
        character(len=*), optional, intent(in) :: trend
        integer, optional, intent(in) :: nw_lags
        type(local_projections_results) :: out
        out=lp_fit_matrix(endog,[shock_idx],lags,horizons,exog,trend,nw_lags)
    end function lp_fit_matrix_single

    function lp_fit_matrix(endog, shock_idx, lags, horizons, exog, trend, nw_lags) result(out)
        !! All regressions use t=lags+1,...,T-horizons, as in upstream.
        real(dp), intent(in) :: endog(:,:)
        integer, optional, intent(in) :: shock_idx(:)
        integer, optional, intent(in) :: lags
        integer, optional, intent(in) :: horizons
        real(dp), optional, intent(in) :: exog(:,:)
        character(len=*), optional, intent(in) :: trend
        integer, optional, intent(in) :: nw_lags
        type(local_projections_results) :: out
        integer :: t,p,hmax,nlag,n,k,ns,ne,nt,j,i,h,l,c,bw,info,first,last
        integer, allocatable :: shocks(:)
        real(dp), allocatable :: x(:,:),u(:,:),s(:),vt(:,:),xscale(:),invshock(:,:), &
            y(:),resid(:),proj(:),score(:),prefix(:)
        real(dp) :: tol,yscale,coef,se
        character(len=2) :: tr
        t=size(endog,1)
        p=size(endog,2)
        nlag=1
        hmax=12
        if (present(lags)) nlag=lags
        if (present(horizons)) hmax=horizons
        shocks=[1]
        if (present(shock_idx)) shocks=shock_idx
        ns=size(shocks)
        if (t<1 .or. p<1 .or. ns<1 .or. nlag<0 .or. hmax<0) then
            out%message='Require nonempty series, shocks and nonnegative lag and horizon counts'
            return
        end if
        if (int(nlag,int64)+int(hmax,int64)>=int(t,int64)) then
            out%message='Not enough observations for the common estimation sample'
            return
        end if
        if (any(shocks<1) .or. any(shocks>p)) then
            out%message='Shock indices must identify endogenous columns (one-based)'
            return
        end if
        do j=1,ns
            if (count(shocks==shocks(j))/=1) then
                out%message='Shock indices must be distinct'
                return
            end if
        end do
        if (.not.all(ieee_is_finite(endog))) then
            out%message='Endogenous observations must be finite'
            return
        end if
        ne=0
        if (present(exog)) then
            if (size(exog,1)/=t .or. .not.all(ieee_is_finite(exog))) then
                out%message='Exogenous controls must be finite with T rows'
                return
            end if
            ne=size(exog,2)
        end if
        tr='c'
        if (present(trend)) then
            select case(trim(trend))
            case('n','c','ct')
                tr=trend
            case default
                out%message='Trend must be n, c or ct'
                return
            end select
        end if
        nt=0
        if (tr=='c') nt=1
        if (tr=='ct') nt=2
        if (present(nw_lags)) then
            if (nw_lags<0) then
                out%message='Newey-West bandwidth must be nonnegative'
                return
            end if
        end if
        n=t-nlag-hmax
        if (int(ns,int64)+int(nlag,int64)*int(p,int64)+int(ne,int64)+nt>int(n,int64)) then
            out%message='Common sample has fewer observations than regressors'
            return
        end if
        k=ns+nlag*p+ne+nt
        out%nobs=n
        out%nregressors=k
        out%horizons=hmax
        out%lags=nlag
        out%shock_idx=shocks
        first=nlag+1
        last=t-hmax
        allocate(x(n,k),u(n,k),s(k),vt(k,k),xscale(k),invshock(n,ns), &
            y(n),resid(n),proj(k),score(n),prefix(0:n))
        do j=1,ns
            x(:,j)=endog(first:last,shocks(j))
        end do
        c=ns
        do l=1,nlag
            x(:,c+1:c+p)=endog(first-l:last-l,:)
            c=c+p
        end do
        if (present(exog)) then
            x(:,c+1:c+ne)=exog(first:last,:)
            c=c+ne
        end if
        if (nt>=1) x(:,c+1)=1.0_dp
        if (nt==2) then
            do i=1,n
                x(i,c+2)=real(i-1,dp)-0.5_dp*real(n-1,dp)
            end do
        end if
        ! Column scaling preserves the fitted model when the design has full rank.
        do j=1,k
            xscale(j)=maxval(abs(x(:,j)))
            if (xscale(j)==0.0_dp) then
                out%status=lp_rank_deficient
                out%message='Design contains an all-zero regressor'
                return
            end if
            x(:,j)=x(:,j)/xscale(j)
        end do
        call svd(x,u,s,vt,info)
        if (info/=linalg_status_success) then
            out%status=lp_numerical
            out%message='Design SVD failed'
            return
        end if
        tol=real(max(n,k),dp)*epsilon(1.0_dp)*s(1)
        out%rank=count(s>tol)
        if (out%rank/=k) then
            out%status=lp_rank_deficient
            out%message='Rank-deficient design: shock coefficients or HAC covariance not uniquely determined'
            return
        end if
        ! Rows of the scaled design pseudoinverse for only the shock coefficients.
        do j=1,ns
            invshock(:,j)=matmul(u,vt(:,j)/s)
        end do
        allocate(out%irfs(0:hmax,p,ns),out%stderr(0:hmax,p,ns),out%nw_lags(0:hmax))
        do h=0,hmax
            bw=max(h,ceiling(4.0_dp*(real(max(h,1),dp)/100.0_dp)**(2.0_dp/9.0_dp)))
            if (present(nw_lags)) bw=nw_lags
            out%nw_lags(h)=bw
            do i=1,p
                ! Horizon zero for an included shock is an exact regression identity.
                if (h==0 .and. any(shocks==i)) then
                    out%irfs(h,i,:)=0.0_dp
                    out%stderr(h,i,:)=0.0_dp
                    where (shocks==i) out%irfs(h,i,:)=1.0_dp
                    cycle
                end if
                y=endog(first+h:last+h,i)
                yscale=maxval(abs(y))
                if (yscale==0.0_dp) then
                    out%irfs(h,i,:)=0.0_dp
                    out%stderr(h,i,:)=0.0_dp
                    cycle
                end if
                y=y/yscale
                proj=matmul(transpose(u),y)
                resid=y-matmul(u,proj)
                do j=1,ns
                    coef=dot_product(vt(:,j),proj/s)
                    ! The diagonal of the HAC sandwich is a Bartlett quadratic
                    ! form in residual times the corresponding pseudoinverse row.
                    score=invshock(:,j)*resid
                    se=bartlett_se(score,bw,prefix)
                    out%irfs(h,i,j)=restore_scale(coef,yscale,xscale(j))
                    out%stderr(h,i,j)=restore_scale(se,yscale,xscale(j))
                end do
            end do
        end do
        if (.not.all(ieee_is_finite(out%irfs)) .or. .not.all(ieee_is_finite(out%stderr))) then
            out%status=lp_numerical
            out%message='Impulse response or standard error is outside representable range'
            return
        end if
        out%status=lp_success
        out%message='OK'
    end function lp_fit_matrix

    function bartlett_se(score,bw,prefix) result(se)
        !! Sum of squared zero-padded moving-window totals divided by width.
        !! For width>n, repeated full windows are counted algebraically.
        real(dp), intent(in) :: score(:)
        integer, intent(in) :: bw
        real(dp), intent(out) :: prefix(0:)
        real(dp) :: se,ss,width
        integer :: n,i,m,w
        n=size(score)
        if (bw==0) then
            se=norm2(score)
            return
        end if
        width=real(bw,dp)+1.0_dp
        m=min(n-1,bw)
        prefix(0)=0.0_dp
        do i=1,n
            prefix(i)=prefix(i-1)+score(i)
        end do
        ss=0.0_dp
        do i=1,m
            ss=ss+prefix(i)**2+(prefix(n)-prefix(n-i))**2
        end do
        if (bw<n) then
            w=bw+1
            do i=w,n
                ss=ss+(prefix(i)-prefix(i-w))**2
            end do
        else
            ss=ss+(width-real(n,dp)+1.0_dp)*prefix(n)**2
        end if
        se=sqrt(ss/width)
    end function bartlett_se

    elemental function restore_scale(v,yscale,xscale) result(value)
        !! Avoid intermediate overflow from yscale/xscale or v*yscale.
        real(dp), intent(in) :: v
        real(dp), intent(in) :: yscale
        real(dp), intent(in) :: xscale
        real(dp) :: value,f
        integer :: e
        value=0.0_dp
        if (v==0.0_dp) return
        if (.not.ieee_is_finite(v)) then
            value=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        f=fraction(v)*fraction(yscale)/fraction(xscale)
        e=exponent(v)+exponent(yscale)-exponent(xscale)+exponent(f)
        if (e>maxexponent(1.0_dp)) then
            value=ieee_value(0.0_dp,ieee_quiet_nan)
        else
            value=scale(fraction(f),e)
        end if
    end function restore_scale

    function lp_conf_int(self,alpha) result(ci)
        class(local_projections_results), intent(in) :: self
        real(dp), optional, intent(in) :: alpha
        real(dp), allocatable :: ci(:,:,:,:)
        real(dp) :: a,z
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (self%status/=lp_success .or. .not.ieee_is_finite(a) .or. a<=0.0_dp .or. a>=1.0_dp) then
            allocate(ci(0,0,0,0))
            return
        end if
        z=normal_isf(0.5_dp*a)
        allocate(ci(0:self%horizons,size(self%irfs,2),size(self%irfs,3),2))
        ci(:,:,:,1)=self%irfs-z*self%stderr
        ci(:,:,:,2)=self%irfs+z*self%stderr
    end function lp_conf_int

    function lp_cumulative_effects(self) result(cumulative)
        class(local_projections_results), intent(in) :: self
        real(dp), allocatable :: cumulative(:,:,:)
        integer :: h
        if (self%status/=lp_success) then
            allocate(cumulative(0,0,0))
            return
        end if
        allocate(cumulative(0:self%horizons,size(self%irfs,2),size(self%irfs,3)))
        cumulative(0,:,:)=self%irfs(0,:,:)
        do h=1,self%horizons
            cumulative(h,:,:)=cumulative(h-1,:,:)+self%irfs(h,:,:)
        end do
    end function lp_cumulative_effects
end module statsmodels_local_projections
