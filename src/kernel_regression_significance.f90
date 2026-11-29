! SPDX-License-Identifier: MIT
! Fixed-design kernel regression significance tests, inspired by
! statsmodels.nonparametric.kernel_regression.TestRegCoefC and TestRegCoefD.
module statsmodels_kernel_regression_significance
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_kernel_regression, only : psd_pseudoinverse_solve
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: regcoef_success=0, regcoef_invalid=1, regcoef_degenerate=2, regcoef_budget=3
    real(dp), parameter :: sqrt5=sqrt(5.0_dp)
    public :: test_regcoef, test_regcoef_c, test_regcoef_d, regcoef_results

    type :: regcoef_results
        integer :: status=regcoef_invalid, nobs=0, ncontrasts=0, nboot=0, failed_replication=0
        character(len=180) :: message='Not evaluated'
        character(len=16) :: bandwidth_method='fixed', bootstrap_method='wild'
        real(dp) :: statistic=0.0_dp, raw_statistic=0.0_dp, standard_error=0.0_dp
        real(dp) :: pvalue=-1.0_dp, mc_se=0.0_dp, bandwidth_score=0.0_dp
        real(dp), allocatable :: bandwidth(:), null_mean(:), effects(:,:), component_statistics(:), bootstrap_statistics(:)
        integer, allocatable :: component_variable(:)
        real(dp), allocatable :: component_level(:), reference_level(:)
    end type
contains
    ! Category levels in sorted order, exact matching of supplied numeric labels.
    function unique_levels(x) result(levels)
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: levels(:), a(:)
        real(dp) :: v
        integer :: i,j,m
        allocate(a(size(x)))
        m=0
        do i=1,size(x)
            if (any(a(:m)==x(i))) cycle
            m=m+1
            a(m)=x(i)
        end do
        do i=2,m
            v=a(i); j=i-1
            do while(j>=1)
                if (a(j)<=v) exit
                a(j+1)=a(j); j=j-1
            end do
            a(j+1)=v
        end do
        levels=a(:m)
    end function

    ! Weights for the fitted mean and genuine continuous derivatives.
    ! Normalize kernel weights before constructing local-linear normal equations.
    subroutine smoother_row(x,q,bw,types,levels,method,numeric_categories,skip,meanrow,deriv,ok)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(in) :: bw(:)
        character(len=*), intent(in) :: types
        integer, intent(in) :: levels(:)
        character(len=*), intent(in) :: method
        logical, intent(in) :: numeric_categories
        integer, intent(in) :: skip
        real(dp), intent(out) :: meanrow(:)
        real(dp), intent(out) :: deriv(:,:)
        logical, intent(out) :: ok
        real(dp) :: lw(size(x,1)),w(size(x,1)),d(size(x,1)),mx,fac,sw,avg
        real(dp), allocatable :: a(:,:),gram(:,:),rhs(:),coef(:),scales(:)
        integer, allocatable :: cols(:)
        integer :: n,k,i,j,h,p,st
        n=size(x,1); k=size(x,2)
        ok=.false.; meanrow=0.0_dp; deriv=0.0_dp
        lw=0.0_dp
        do j=1,k
            do i=1,n
                if (lw(i)<=-huge(1.0_dp)/4) cycle
                select case(types(j:j))
                case('c')
                    fac=(x(i,j)-q(j))/bw(j)
                    if (.not.ieee_is_finite(fac)) then
                        lw(i)=-huge(1.0_dp); cycle
                    end if
                    if (abs(fac)>sqrt(huge(1.0_dp)/real(max(1,k),dp))) then
                        lw(i)=-huge(1.0_dp); cycle
                    end if
                    lw(i)=lw(i)-0.5_dp*fac*fac
                case('u')
                    if (x(i,j)==q(j)) then
                        lw(i)=lw(i)+log(1.0_dp-bw(j))
                    else if (bw(j)>0.0_dp) then
                        lw(i)=lw(i)+log(bw(j))-log(real(levels(j)-1,dp))
                    else
                        lw(i)=-huge(1.0_dp)
                    end if
                case('o')
                    if (x(i,j)==q(j)) cycle
                    if (bw(j)>0.0_dp) then
                        lw(i)=lw(i)+log(0.5_dp)+abs(x(i,j)-q(j))*log(bw(j))
                    else
                        lw(i)=-huge(1.0_dp)
                    end if
                end select
            end do
        end do
        if (skip>0) lw(skip)=-huge(1.0_dp)
        mx=maxval(lw)
        if (mx<=-huge(1.0_dp)/4 .or. .not.ieee_is_finite(mx)) return
        w=0.0_dp
        where(lw>-huge(1.0_dp)/4) w=exp(lw-mx)
        sw=sum(w)
        if (sw<=0.0_dp .or. .not.ieee_is_finite(sw)) return
        w=w/sw
        meanrow=w
        if (method=='lc') then
            do j=1,k
                if (types(j:j)/='c') cycle
                d=0.0_dp
                do i=1,n
                    if (w(i)>0.0_dp) d(i)=(x(i,j)-q(j))/bw(j)
                end do
                avg=dot_product(w,d)
                deriv(:,j)=w*(d-avg)/bw(j)
            end do
        else
            cols=pack([(j,j=1,k)],[(types(j:j)=='c' .or. numeric_categories,j=1,k)])
            p=1+size(cols)
            allocate(a(n,p),gram(p,p),rhs(p),coef(p),scales(p))
            a=0.0_dp; a(:,1)=1.0_dp; scales=1.0_dp
            do h=2,p
                j=cols(h-1)
                do i=1,n
                    if (w(i)>0.0_dp) a(i,h)=x(i,j)-q(j)
                end do
                if (.not.all(ieee_is_finite(a(:,h)))) return
                ! Scale only the active rows, to protect the normal equations.
                scales(h)=maxval(abs(a(:,h)))
                if (scales(h)==0.0_dp) scales(h)=1.0_dp
                a(:,h)=a(:,h)/scales(h)
            end do
            do h=1,p
                do j=1,p
                    gram(j,h)=dot_product(w*a(:,j),a(:,h))
                end do
            end do
            rhs=0.0_dp; rhs(1)=1.0_dp
            call psd_pseudoinverse_solve(gram,rhs,coef,st)
            if (st/=0) return
            meanrow=w*matmul(a,coef)
            ! Preserve constants even in a rank-deficient local design.
            sw=sum(meanrow)
            if (abs(sw)<sqrt(epsilon(sw))) return
            meanrow=meanrow/sw
            do h=2,p
                j=cols(h-1)
                if (types(j:j)/='c') cycle
                rhs=0.0_dp; rhs(h)=1.0_dp
                call psd_pseudoinverse_solve(gram,rhs,coef,st)
                if (st/=0) return
                deriv(:,j)=w*matmul(a,coef)/scales(h)
                deriv(:,j)=deriv(:,j)-sum(deriv(:,j))*meanrow
            end do
        end if
        ok=all(ieee_is_finite(meanrow)) .and. all(ieee_is_finite(deriv))
    end subroutine

    function next_uniform(state) result(u)
        integer(int64), intent(inout) :: state
        real(dp) :: u
        state=modulo(16807_int64*state,2147483647_int64)
        u=real(state,dp)/2147483647.0_dp
    end function

    ! Optional studentization: Gaussian working SD of a fixed quadratic form,
    ! plugging in squared centered restricted residuals as variance estimates.
    subroutine evaluate(y,op,restricted,student,amat,raw,se,t,ok)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: op(:,:)
        real(dp), intent(in) :: restricted(:,:)
        logical, intent(in) :: student
        real(dp), intent(in) :: amat(:,:)
        real(dp), intent(out) :: raw
        real(dp), intent(out) :: se
        real(dp), intent(out) :: t
        logical, intent(out) :: ok
        real(dp) :: centered(size(y)),e(size(y)),v(size(y)),eff(size(op,2)),scale,sv
        integer :: n,i
        n=size(y)
        ok=.false.; raw=0.0_dp; se=0.0_dp; t=0.0_dp
        centered=y-sum(y)/real(n,dp)
        eff=matmul(centered,op)
        raw=sum(eff**2)/real(n,dp)
        t=raw
        if (.not.ieee_is_finite(raw)) return
        if (student) then
            e=centered-matmul(centered,restricted)
            e=e-sum(e)/real(n,dp)
            scale=maxval(abs(e))
            if (scale<=0.0_dp .or. .not.ieee_is_finite(scale)) return
            v=(e/scale)**2
            sv=0.0_dp
            do i=1,n
                sv=sv+v(i)*dot_product(amat(:,i)**2,v)
            end do
            se=sqrt(2.0_dp*sv)*scale**2
            if (se<=0.0_dp .or. .not.ieee_is_finite(se)) return
            t=raw/se
        end if
        ok=ieee_is_finite(t)
    end subroutine

    function test_regcoef(y,x,test_vars,bw,var_type,reg_type,nboot,seed,uniforms,pivot,bootstrap_method, &
                          bw_method,cv_factors,numeric_categories,max_elements) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: test_vars(:)
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), optional, intent(in) :: var_type
        character(len=*), optional, intent(in) :: reg_type
        integer, optional, intent(in) :: nboot
        integer, optional, intent(in) :: seed
        real(dp), optional, intent(in) :: uniforms(:,:)
        logical, optional, intent(in) :: pivot
        character(len=*), optional, intent(in) :: bootstrap_method
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        logical, optional, intent(in) :: numeric_categories
        integer(int64), optional, intent(in) :: max_elements
        type(regcoef_results) :: out
        character(len=:), allocatable :: types,method,boot,criterion,rtypes
        integer :: n,k,b,i,j,h,c,nc,nb,st,idx,rep,m,limitseed,ngood
        integer(int64) :: state,budget,nn
        logical :: student,numcat,ok,selected(size(x,2))
        integer, allocatable :: levels(:),keep(:),rlevels(:)
        real(dp), allocatable :: lev(:),band(:),base(:),factors(:),cap(:),candidate(:),q(:), &
            row(:),row0(:),deriv(:,:),op(:,:),restricted(:,:),amat(:,:),rx(:,:),rbw(:),rderiv(:,:), &
            e(:),yb(:),draw(:),mean_center(:)
        real(dp) :: avg,sd,score,best,s,raw,se,u
        real(dp), parameter :: low=(1.0_dp-sqrt5)/2.0_dp, high=(1.0_dp+sqrt5)/2.0_dp, prob=high/sqrt5
        n=size(y); k=size(x,2); out%nobs=n
        out%message='Need at least three observations, predictors and unique valid test indices'
        if (n<3 .or. k<1 .or. size(x,1)/=n .or. size(test_vars)<1) return
        if (any(test_vars<1) .or. any(test_vars>k)) return
        selected=.false.
        do j=1,size(test_vars)
            if (selected(test_vars(j))) return
            selected(test_vars(j))=.true.
        end do
        out%message='Data must be finite'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        types=repeat('c',k); if (present(var_type)) types=trim(var_type)
        method='ll'; if (present(reg_type)) method=trim(reg_type)
        boot='wild'; if (present(bootstrap_method)) boot=trim(bootstrap_method)
        criterion='cv_ls'; if (present(bw_method)) criterion=trim(bw_method)
        student=.false.; if (present(pivot)) student=pivot
        numcat=.false.; if (present(numeric_categories)) numcat=numeric_categories
        out%message='Invalid predictor codes, regression, bandwidth or bootstrap method'
        if (len(types)/=k .or. (method/='ll' .and. method/='lc')) return
        if (boot/='wild' .and. boot/='residual') return
        if (criterion/='cv_ls' .and. criterion/='normal_reference') return
        out%bootstrap_method=boot
        allocate(levels(k),cap(k),base(k),band(k),candidate(k),q(k),row(n),row0(n),deriv(n,k))
        levels=0; cap=huge(1.0_dp); nc=0
        do j=1,k
            if (index('cuo',types(j:j))==0) return
            lev=unique_levels(x(:,j)); levels(j)=size(lev)
            out%message='Remove constant predictors before testing'
            if (levels(j)<2) return
            if (types(j:j)=='u') cap(j)=real(levels(j)-1,dp)/real(levels(j),dp)
            if (types(j:j)=='o') cap(j)=0.999999_dp
            if (selected(j)) then
                if (types(j:j)=='c') then
                    nc=nc+1
                else
                    nc=nc+levels(j)-1
                end if
            end if
        end do
        nb=199
        if (present(uniforms)) nb=size(uniforms,2)
        if (present(nboot)) nb=nboot
        out%message='Invalid bootstrap count or supplied uniform draws'
        if (nb<0) return
        if (present(uniforms)) then
            if (size(uniforms,1)/=n .or. size(uniforms,2)/=nb) return
            if (.not.all(ieee_is_finite(uniforms))) return
            if (any(uniforms<0.0_dp) .or. any(uniforms>=1.0_dp)) return
        end if
        budget=10000000_int64; if (present(max_elements)) budget=max_elements
        nn=int(n,int64)*int(n,int64)
        out%message='Smoother memory budget exceeded'
        out%status=regcoef_budget
        if (budget<=0) return
        if (nn>budget/(int(nc,int64)+1_int64+merge(1_int64,0_int64,student))) return
        out%status=regcoef_invalid
        out%ncontrasts=nc; out%nboot=nb
        out%message='Invalid bandwidths'
        if (present(bw)) then
            if (size(bw)/=k .or. .not.all(ieee_is_finite(bw))) return
            band=bw
            do j=1,k
                if (types(j:j)=='c') then
                    if (band(j)<=0.0_dp) return
                else if (types(j:j)=='u') then
                    if (band(j)<0.0_dp .or. band(j)>cap(j)) return
                else
                    if (band(j)<0.0_dp .or. band(j)>=1.0_dp) return
                end if
            end do
        else
            do j=1,k
                if (types(j:j)=='u') then
                    base(j)=cap(j)*real(n,dp)**(-1.0_dp/real(4+k,dp))
                else
                    s=maxval(abs(x(:,j)))
                    avg=sum(x(:,j)/s)/real(n,dp)
                    sd=s*sqrt(sum((x(:,j)/s-avg)**2)/real(n,dp))
                    base(j)=min(cap(j),1.06_dp*sd*real(n,dp)**(-1.0_dp/real(4+k,dp)))
                end if
            end do
            if (any(base<=0.0_dp) .or. .not.all(ieee_is_finite(base))) return
            band=base; out%bandwidth_method=criterion
            if (criterion=='cv_ls') then
                factors=[0.5_dp,0.75_dp,1.0_dp,1.5_dp,2.0_dp]
                if (present(cv_factors)) factors=cv_factors
                if (size(factors)<1 .or. .not.all(ieee_is_finite(factors))) return
                if (any(factors<=0.0_dp)) return
                best=huge(1.0_dp); ngood=0
                mean_center=y-sum(y)/real(n,dp)
                do h=1,size(factors)
                    candidate=min(cap,base*factors(h))
                    if (any(candidate<=0.0_dp) .or. .not.all(ieee_is_finite(candidate))) cycle
                    score=0.0_dp
                    do i=1,n
                        call smoother_row(x,x(i,:),candidate,types,levels,method,numcat,i,row,deriv,ok)
                        if (.not.ok) exit
                        score=score+(mean_center(i)-dot_product(mean_center,row))**2/real(n,dp)
                    end do
                    if (.not.ok .or. .not.ieee_is_finite(score)) cycle
                    if (score<best) then
                        best=score; band=candidate; ngood=ngood+1
                    end if
                end do
                out%message='No usable bandwidth candidate'
                if (ngood==0) return
                out%bandwidth_score=best
            end if
        end if
        out%bandwidth=band
        allocate(op(n,n*nc),restricted(n,n),out%component_variable(nc),out%component_level(nc),out%reference_level(nc))
        out%status=regcoef_degenerate; out%message='No usable local regression weights'
        c=0
        do h=1,size(test_vars)
            j=test_vars(h)
            if (types(j:j)=='c') then
                c=c+1
                out%component_variable(c)=j; out%component_level(c)=0.0_dp; out%reference_level(c)=0.0_dp
                do i=1,n
                    call smoother_row(x,x(i,:),band,types,levels,method,numcat,0,row,deriv,ok)
                    if (.not.ok) return
                    op(:,(c-1)*n+i)=deriv(:,j)
                end do
            else
                lev=unique_levels(x(:,j))
                do b=2,size(lev)
                    c=c+1
                    out%component_variable(c)=j; out%component_level(c)=lev(b); out%reference_level(c)=lev(1)
                    do i=1,n
                        q=x(i,:); q(j)=lev(1)
                        call smoother_row(x,q,band,types,levels,method,numcat,0,row0,deriv,ok)
                        if (.not.ok) return
                        q(j)=lev(b)
                        call smoother_row(x,q,band,types,levels,method,numcat,0,row,deriv,ok)
                        if (.not.ok) return
                        op(:,(c-1)*n+i)=row-row0
                    end do
                end do
            end if
        end do
        ! Restricted model omits all tested variables. Its bandwidths are held fixed.
        keep=pack([(j,j=1,k)],.not.selected)
        m=size(keep)
        if (m==0) then
            restricted=1.0_dp/real(n,dp)
        else
            rx=x(:,keep); rbw=band(keep); rlevels=levels(keep); rtypes=''
            do h=1,m
                j=keep(h); rtypes=rtypes//types(j:j)
            end do
            allocate(rderiv(n,m))
            do i=1,n
                call smoother_row(rx,rx(i,:),rbw,rtypes,rlevels,method,numcat,0,row,rderiv,ok)
                if (.not.ok) return
                restricted(:,i)=row
            end do
        end if
        if (student) then
            amat=matmul(op,transpose(op))/real(n,dp)
        else
            allocate(amat(0,0))
        end if
        mean_center=y-sum(y)/real(n,dp)
        out%effects=reshape(matmul(mean_center,op),[n,nc])
        out%component_statistics=sum(out%effects**2,dim=1)/real(n,dp)
        out%null_mean=matmul(y,restricted)
        call evaluate(y,op,restricted,student,amat,out%raw_statistic,out%standard_error,out%statistic,ok)
        out%message='Undefined or nonfinite observed statistic'
        if (.not.ok) return
        allocate(out%bootstrap_statistics(nb))
        out%bootstrap_statistics=0.0_dp
        e=y-out%null_mean; e=e-sum(e)/real(n,dp)
        allocate(yb(n),draw(n))
        limitseed=104729; if (present(seed)) limitseed=seed
        state=modulo(int(limitseed,int64)-1_int64,2147483646_int64)+1_int64
        idx=0
        do rep=1,nb
            do i=1,n
                if (present(uniforms)) then
                    u=uniforms(i,rep)
                else
                    u=next_uniform(state)
                end if
                if (boot=='wild') then
                    draw(i)=e(i)*merge(low,high,u<prob)
                else
                    st=min(n,1+int(u*real(n,dp))); draw(i)=e(st)
                end if
            end do
            yb=out%null_mean+draw
            call evaluate(yb,op,restricted,student,amat,raw,se,s,ok)
            if (.not.ok) then
                out%message='Undefined bootstrap statistic'; out%failed_replication=rep; return
            end if
            out%bootstrap_statistics(rep)=s
            if (s>=out%statistic) idx=idx+1
        end do
        if (nb>0) then
            out%pvalue=real(1+idx,dp)/real(nb+1,dp)
            out%mc_se=sqrt(out%pvalue*(1.0_dp-out%pvalue)/real(nb+1,dp))
        end if
        out%status=regcoef_success; out%message='OK'
    end function

    function test_regcoef_c(y,x,test_vars,bw,var_type,reg_type,nboot,seed,uniforms,pivot, &
                            bootstrap_method,bw_method,cv_factors,numeric_categories,max_elements) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: test_vars(:)
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), optional, intent(in) :: var_type
        character(len=*), optional, intent(in) :: reg_type
        integer, optional, intent(in) :: nboot
        integer, optional, intent(in) :: seed
        real(dp), optional, intent(in) :: uniforms(:,:)
        logical, optional, intent(in) :: pivot
        character(len=*), optional, intent(in) :: bootstrap_method
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        logical, optional, intent(in) :: numeric_categories
        integer(int64), optional, intent(in) :: max_elements
        type(regcoef_results) :: out
        integer :: j
        if (present(var_type)) then
            do j=1,size(test_vars)
                if (test_vars(j)<1 .or. test_vars(j)>len_trim(var_type)) return
                if (var_type(test_vars(j):test_vars(j))/='c') then
                    out%message='test_regcoef_c requires continuous tested predictors'; return
                end if
            end do
        end if
        out=test_regcoef(y,x,test_vars,bw,var_type,reg_type,nboot,seed,uniforms,pivot,bootstrap_method, &
                         bw_method,cv_factors,numeric_categories,max_elements)
    end function

    function test_regcoef_d(y,x,test_var,bw,var_type,reg_type,nboot,seed,uniforms,pivot, &
                            bootstrap_method,bw_method,cv_factors,numeric_categories,max_elements) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: test_var
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), intent(in) :: var_type
        character(len=*), optional, intent(in) :: reg_type
        integer, optional, intent(in) :: nboot
        integer, optional, intent(in) :: seed
        real(dp), optional, intent(in) :: uniforms(:,:)
        logical, optional, intent(in) :: pivot
        character(len=*), optional, intent(in) :: bootstrap_method
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        logical, optional, intent(in) :: numeric_categories
        integer(int64), optional, intent(in) :: max_elements
        type(regcoef_results) :: out
        if (test_var<1 .or. test_var>len_trim(var_type)) return
        if (index('uo',var_type(test_var:test_var))==0) then
            out%message='test_regcoef_d requires a categorical tested predictor'; return
        end if
        out=test_regcoef(y,x,[test_var],bw,var_type,reg_type,nboot,seed,uniforms,pivot,bootstrap_method, &
                         bw_method,cv_factors,numeric_categories,max_elements)
    end function
end module statsmodels_kernel_regression_significance
