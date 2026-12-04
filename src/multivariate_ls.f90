! SPDX-License-Identifier: MIT
! Array-oriented numerical translation of statsmodels MultivariateLS.
module statsmodels_multivariate_ls
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only: linalg_status_success
    use scifort_linalg_svd, only: svd
    use scifort_student_t, only: t_sf, t_isf
    use scifort_normal, only: normal_isf, normal_sf
    use statsmodels_regression, only: regression_results, hypothesis_results
    use statsmodels_manova, only: manova_results, manova_from_fit
    implicit none
    private
    integer, parameter :: dp=real64
    public :: multivariate_ls_fit, multivariate_ls_results
    type :: multivariate_ls_results
        real(dp), allocatable :: params(:,:), bse(:,:), tvalues(:,:), pvalues(:,:)
        real(dp), allocatable :: fittedvalues(:,:), resid(:,:), cov_resid(:,:), residual_sscp(:,:)
        real(dp), allocatable :: cov_params(:,:), inv_xtx(:,:)  !! response-major coefficient order
        real(dp), allocatable :: resid_distance(:), hat_matrix_diag(:)
        logical, allocatable :: constant_column(:)
        integer :: nobs=0, nregressors=0, nresponses=0, rank=0, df_resid=0, df_model=0
        logical :: use_t=.true., resid_distance_valid=.false.
        integer :: status=1
        character(len=160) :: message='Not fitted'
    contains
        procedure :: predict => mls_predict
        procedure :: conf_int => mls_conf_int
        procedure :: t_test => mls_t_test
        procedure :: f_test => mls_f_test
        procedure :: wald_test => mls_wald_test
        procedure, private :: mls_mv_test
        procedure, private :: mls_mv_test_terms
        generic :: mv_test => mls_mv_test, mls_mv_test_terms
    end type multivariate_ls_results
contains
    function multivariate_ls_fit(y,x,use_t) result(out)
        !! Full-column-rank least squares; X contains the explicit intercept if wanted.
        real(dp), intent(in) :: y(:,:), x(:,:)
        logical, intent(in), optional :: use_t
        type(multivariate_ls_results) :: out
        real(dp), allocatable :: xs(:,:), u(:,:), s(:), vt(:,:), v(:,:), xscale(:), yscale(:), &
            es(:,:), er(:,:), sr(:), vr(:,:)
        real(dp) :: tol, df, nan, sd
        integer :: n,p,k,i,j,h,info,r,lo,hi,lo2,hi2
        n=size(y,1); k=size(y,2); p=size(x,2)
        if (present(use_t)) out%use_t=use_t
        out%message='Require nonempty full-rank design with positive residual degrees of freedom'
        if (p<1.or.k<1.or.n<=p.or.size(x,1)/=n) return
        out%message='Coefficient covariance exceeds 2048 parameters'
        if (int(p,int64)*int(k,int64)>2048_int64) return
        out%message='Nonfinite design or response'
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y))) return
        out%nobs=n; out%nresponses=k; out%nregressors=p
        out%df_resid=n-p; out%df_model=k*(p-1) ! upstream summary convention
        df=real(out%df_resid,dp)
        allocate(xs(n,p),u(n,p),s(p),vt(p,p),v(p,p),xscale(p),yscale(k),es(n,k))
        allocate(out%constant_column(p))
        do i=1,p
            xscale(i)=maxval(abs(x(:,i)))
            if (xscale(i)==0.0_dp) then
                out%message='Design contains an all-zero column'
                return
            end if
            xs(:,i)=x(:,i)/xscale(i)
            out%constant_column(i)=all(x(:,i)==x(1,i))
        end do
        call svd(xs,u,s,vt,info)
        out%message='Design SVD did not converge'
        if (info/=linalg_status_success) return
        tol=real(max(n,p),dp)*epsilon(1.0_dp)*s(1)
        out%rank=count(s>tol)
        out%message='Design is numerically rank deficient'
        if (out%rank/=p) return
        allocate(out%params(p,k),out%resid(n,k),out%fittedvalues(n,k))
        do i=1,p
            v(i,:)=vt(:,i)/s
        end do
        do j=1,k
            yscale(j)=maxval(abs(y(:,j)))
            if (yscale(j)==0.0_dp) yscale(j)=1.0_dp
            es(:,j)=y(:,j)/yscale(j)
            out%params(:,j)=matmul(v,matmul(transpose(u),es(:,j)))
            es(:,j)=es(:,j)-matmul(xs,out%params(:,j))
            out%params(:,j)=out%params(:,j)/xscale*yscale(j)
            out%resid(:,j)=es(:,j)*yscale(j)
        end do
        out%fittedvalues=y-out%resid
        out%hat_matrix_diag=sum(u*u,dim=2)
        do i=1,p
            v(i,:)=v(i,:)/xscale(i)
        end do
        out%inv_xtx=matmul(v,transpose(v))
        out%residual_sscp=matmul(transpose(out%resid),out%resid)
        out%cov_resid=out%residual_sscp/df
        allocate(out%cov_params(p*k,p*k),out%bse(p,k),out%tvalues(p,k),out%pvalues(p,k))
        do j=1,k
            lo=(j-1)*p+1; hi=j*p
            do h=1,k
                lo2=(h-1)*p+1; hi2=h*p
                out%cov_params(lo:hi,lo2:hi2)=out%cov_resid(j,h)*out%inv_xtx
            end do
        end do
        out%message='Nonrepresentable regression estimate or covariance'
        if (.not.all(ieee_is_finite(out%params)).or..not.all(ieee_is_finite(out%cov_params))) return
        if (.not.all(ieee_is_finite(out%cov_resid)).or..not.all(ieee_is_finite(out%inv_xtx))) return
        if (.not.all(ieee_is_finite(out%fittedvalues)).or..not.all(ieee_is_finite(out%resid))) return
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%tvalues=nan; out%pvalues=nan
        do j=1,k
            do i=1,p
                h=(j-1)*p+i
                sd=sqrt(max(0.0_dp,out%cov_params(h,h)))
                out%bse(i,j)=sd
                if (sd==0.0_dp) cycle
                out%tvalues(i,j)=out%params(i,j)/sd
                if (out%use_t) then
                    out%pvalues(i,j)=2.0_dp*t_sf(abs(out%tvalues(i,j)),df)
                else
                    out%pvalues(i,j)=2.0_dp*normal_sf(abs(out%tvalues(i,j)))
                end if
            end do
        end do
        ! Mahalanobis distances via residual SVD; do not invert residual covariance.
        allocate(out%resid_distance(n)); out%resid_distance=nan
        if (k<=out%df_resid) then
            do j=1,k
                sd=norm2(es(:,j))
                if (sd>0.0_dp) es(:,j)=es(:,j)/sd
            end do
            r=min(n,k)
            allocate(er(n,r),sr(r),vr(r,k))
            call svd(es,er,sr,vr,info)
            if (info==linalg_status_success) then
                tol=real(max(n,k),dp)*epsilon(1.0_dp)*sr(1)
                if (all(sr>tol)) then
                    out%resid_distance=df*sum(er*er,dim=2)
                    out%resid_distance_valid=.true.
                end if
            end if
        end if
        out%status=0; out%message='OK'
    end function multivariate_ls_fit

    function mls_predict(self,x) result(yhat)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:)
        real(dp), allocatable :: yhat(:,:)
        if (self%status/=0) then
            allocate(yhat(0,0)); return
        end if
        if (present(x)) then
            if (size(x,2)/=self%nregressors.or..not.all(ieee_is_finite(x))) then
                allocate(yhat(0,0)); return
            end if
            yhat=matmul(x,self%params)
        else
            yhat=self%fittedvalues
        end if
    end function mls_predict

    function mls_conf_int(self,alpha) result(ci)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:,:)
        real(dp) :: a,z
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (self%status/=0.or..not.ieee_is_finite(a)) then
            allocate(ci(0,0,0)); return
        end if
        if (a<=0.0_dp.or.a>=1.0_dp) then
            allocate(ci(0,0,0)); return
        end if
        if (self%use_t) then
            z=t_isf(a/2.0_dp,real(self%df_resid,dp))
        else
            z=normal_isf(a/2.0_dp)
        end if
        allocate(ci(self%nregressors,self%nresponses,2))
        ci(:,:,1)=self%params-z*self%bse; ci(:,:,2)=self%params+z*self%bse
    end function mls_conf_int

    function as_regression(self) result(flat)
        class(multivariate_ls_results), intent(in) :: self
        type(regression_results) :: flat
        if (self%status/=0) return
        flat%status=0; flat%df_resid=self%df_resid; flat%use_t=self%use_t
        flat%params=reshape(self%params,[size(self%params)])
        flat%cov_params=self%cov_params
    end function as_regression

    function mls_t_test(self,r,q) result(test)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in) :: r(:)
        real(dp), intent(in), optional :: q
        type(hypothesis_results) :: test
        type(regression_results) :: flat
        flat=as_regression(self); test=flat%t_test(r,q)
    end function mls_t_test

    function mls_f_test(self,r,q) result(test)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(hypothesis_results) :: test
        type(regression_results) :: flat
        flat=as_regression(self); test=flat%f_test(r,q)
    end function mls_f_test

    function mls_wald_test(self,r,q) result(test)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(hypothesis_results) :: test
        type(regression_results) :: flat
        flat=as_regression(self); test=flat%wald_test(r,q)
    end function mls_wald_test
    function mls_mv_test(self,l,m,c) result(test)
        class(multivariate_ls_results), intent(in) :: self
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(in), optional :: m(:,:), c(:,:)
        type(manova_results) :: test
        if (self%status/=0) then
            test%message='Multivariate least squares fit was unsuccessful'
            return
        end if
        test=manova_from_fit(self%params,self%inv_xtx,self%residual_sscp,self%df_resid,l,m,c)
    end function mls_mv_test

    function mls_mv_test_terms(self,skip_intercept_test) result(tests)
        !! Default hypothesis for every numeric design column, in design order.
        class(multivariate_ls_results), intent(in) :: self
        logical, intent(in), optional :: skip_intercept_test
        type(manova_results), allocatable :: tests(:)
        real(dp), allocatable :: l(:,:)
        logical :: skip
        integer :: p,i,j,n
        if (self%status/=0) then
            allocate(tests(0)); return
        end if
        skip=.false.
        if (present(skip_intercept_test)) skip=skip_intercept_test
        p=self%nregressors; n=p
        if (skip) n=p-count(self%constant_column)
        allocate(tests(n),l(1,p))
        j=0
        do i=1,p
            if (skip.and.self%constant_column(i)) cycle
            j=j+1; l=0.0_dp; l(1,i)=1.0_dp
            tests(j)=self%mls_mv_test(l)
            tests(j)%coefficient_index=i
        end do
    end function mls_mv_test_terms
end module statsmodels_multivariate_ls
