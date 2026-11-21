! SPDX-License-Identifier: MIT
! Conditional product-kernel density and distribution estimation.
module statsmodels_conditional_kde
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_kernel, only: product_kernel, product_cdf, count_levels, &
        valid_var_type, valid_categories, valid_bandwidths, optimize_cv_bandwidth
    implicit none
    private
    integer, parameter :: dp=real64
    public :: kde_conditional_fit, kde_conditional_results

    type :: kde_conditional_results
        real(dp), allocatable :: endog(:,:)     !! response training data (n,ndep)
        real(dp), allocatable :: exog(:,:)      !! conditioning training data (n,nind)
        real(dp), allocatable :: bw(:)          !! bandwidths: response first, then conditioning
        integer, allocatable :: nlevels(:)     !! distinct observed levels, response first
        character(len=:), allocatable :: dep_type    !! c, u, or o for each response dimension
        character(len=:), allocatable :: indep_type  !! c, u, or o for each conditioning dimension
        character(len=24) :: bw_method='normal_reference' !! fixed, reference or CV method
        real(dp) :: cv_score=huge(1.0_dp)     !! selected CV objective, when used
        integer :: cv_iterations=0           !! iterations of bandwidth search
        integer :: nobs=0, k_dep=0, k_indep=0, status=1
        character(len=160) :: message='Not fitted'
    contains
        procedure :: pdf => conditional_pdf
        procedure :: cdf_at => conditional_cdf
    end type kde_conditional_results
contains
    function kde_conditional_fit(endog, exog, dep_type, indep_type, bw, bw_method) result(fit)
        !! Estimate f(Y|X) with Gaussian and discrete product kernels.
        real(dp), intent(in) :: endog(:,:)     !! responses, shape (n,k_dep)
        real(dp), intent(in) :: exog(:,:)      !! conditioning variables, shape (n,k_indep)
        character(len=*), intent(in) :: dep_type   !! variable codes, e.g. 'cu'
        character(len=*), intent(in) :: indep_type !! variable codes, e.g. 'co'
        real(dp), optional, intent(in) :: bw(:)  !! fixed bandwidths (dep then indep)
        character(len=*), optional, intent(in) :: bw_method !! normal_reference/cv_ml/cv_ls
        type(kde_conditional_results) :: fit
        real(dp), allocatable :: joint(:,:), start_bw(:)
        real(dp) :: mean, sd, cap
        integer :: n,nd,ni,k,j,cv_status
        character(len=24) :: method
        character(len=:), allocatable :: codes
        n=size(endog,1)
        nd=size(endog,2)
        ni=size(exog,2)
        k=nd+ni
        fit%nobs=n
        fit%k_dep=nd
        fit%k_indep=ni
        if (nd<1 .or. ni<1 .or. n<=k .or. size(exog,1)/=n) then
            fit%message='Conditional KDE requires n>k_dep+k_indep and equal row counts'
            return
        end if
        fit%dep_type=trim(dep_type)
        fit%indep_type=trim(indep_type)
        if (.not.valid_var_type(fit%dep_type,nd) .or. &
            .not.valid_var_type(fit%indep_type,ni)) then
            fit%message='Conditional KDE: dep_type and indep_type must contain c/u/o codes'
            return
        end if
        if (.not.all(ieee_is_finite(endog)) .or. .not.all(ieee_is_finite(exog))) then
            fit%message='Conditional KDE requires finite data'
            return
        end if
        if (.not.valid_categories(endog,fit%dep_type) .or. &
            .not.valid_categories(exog,fit%indep_type)) then
            fit%message='Conditional KDE ordered variables require integer category codes'
            return
        end if
        joint=reshape([endog,exog],[n,k])
        codes=fit%dep_type//fit%indep_type
        fit%nlevels=count_levels(joint,codes)
        method='normal_reference'
        if (present(bw_method)) method=trim(bw_method)
        if (method/='normal_reference' .and. method/='cv_ml' .and. method/='cv_ls') then
            fit%message='Conditional KDE bandwidth method must be normal_reference, cv_ml or cv_ls'
            return
        end if
        if (present(bw) .and. method/='normal_reference') then
            fit%message='Conditional KDE: supply either fixed bw or CV bandwidth method'
            return
        end if
        if (present(bw)) then
            if (size(bw)/=k) then
                fit%message='Conditional KDE: bw length must equal k_dep+k_indep'
                return
            end if
            fit%bw=bw
        else
            allocate(fit%bw(k))
            do j=1,k
                mean=sum(joint(:,j))/real(n,dp)
                sd=sqrt(sum((joint(:,j)-mean)**2)/real(n,dp))
                fit%bw(j)=1.06_dp*sd*real(n,dp)**(-1.0_dp/real(k+4,dp))
                if (method/='normal_reference') then
                    if (codes(j:j)=='u') then
                        cap=real(fit%nlevels(j)-1,dp)/real(max(1,fit%nlevels(j)),dp)
                        fit%bw(j)=min(max(fit%bw(j),1.0e-6_dp),cap-1.0e-6_dp)
                    else if (codes(j:j)=='o') then
                        fit%bw(j)=min(max(fit%bw(j),1.0e-6_dp),0.99_dp)
                    end if
                end if
            end do
        end if
        if (.not.valid_bandwidths(fit%bw,fit%dep_type//fit%indep_type,fit%nlevels,.false.)) then
            fit%message='Conditional KDE: invalid continuous or categorical bandwidth'
            return
        end if
        fit%bw_method=method
        if (present(bw)) fit%bw_method='user-specified'
        if (method=='cv_ml' .or. method=='cv_ls') then
            start_bw=fit%bw
            if (method=='cv_ml') then
                call optimize_cv_bandwidth(joint,start_bw,4,fit%bw,fit%cv_score, &
                    fit%cv_iterations,cv_status,var_type=fit%dep_type//fit%indep_type,n_dependent=nd)
            else
                call optimize_cv_bandwidth(joint,start_bw,5,fit%bw,fit%cv_score, &
                    fit%cv_iterations,cv_status,var_type=fit%dep_type//fit%indep_type,n_dependent=nd)
            end if
            if (cv_status/=0) then
                fit%message='Conditional KDE cross-validation did not reach a finite minimum'
                return
            end if
        end if
        fit%endog=endog
        fit%exog=exog
        fit%status=0
        fit%message='OK'
    end function kde_conditional_fit

    function conditional_pdf(self, endog_predict, exog_predict) result(values)
        !! Evaluate product-kernel conditional density at corresponding pairs of points.
        class(kde_conditional_results), intent(in) :: self  !! fitted model
        real(dp), optional, intent(in) :: endog_predict(:,:) !! response evaluation (m,k_dep)
        real(dp), optional, intent(in) :: exog_predict(:,:) !! conditioning evaluation (m,k_indep)
        real(dp), allocatable :: values(:)       !! density, length m; empty on invalid input
        values=conditional_evaluate(self,endog_predict,exog_predict,.false.)
    end function conditional_pdf

    function conditional_cdf(self, endog_predict, exog_predict) result(values)
        !! Estimate P(Y_1<=y_1,...,Y_k<=y_k | X=x); categorical support is observed support.
        class(kde_conditional_results), intent(in) :: self  !! fitted model
        real(dp), optional, intent(in) :: endog_predict(:,:) !! response evaluation (m,k_dep)
        real(dp), optional, intent(in) :: exog_predict(:,:) !! conditioning evaluation (m,k_indep)
        real(dp), allocatable :: values(:)       !! conditional cumulative probabilities
        values=conditional_evaluate(self,endog_predict,exog_predict,.true.)
    end function conditional_cdf

    function conditional_evaluate(self, endog_predict, exog_predict, cdf) result(values)
        !! Stable conditional mixture for moderate-dimensional designs; no joint-density division.
        class(kde_conditional_results), intent(in) :: self !! training model
        real(dp), optional, intent(in) :: endog_predict(:,:) !! dependent evaluation rows
        real(dp), optional, intent(in) :: exog_predict(:,:) !! conditioning evaluation rows
        logical, intent(in) :: cdf   !! true for conditional CDF, false for density
        real(dp), allocatable :: values(:) !! results (m), or empty for invalid inputs
        real(dp), allocatable :: yp(:,:),xp(:,:)
        real(dp) :: numerator,denominator,weight,ky
        integer :: i,j,m
        allocate(values(0))
        if (self%status/=0) return
        yp=self%endog
        xp=self%exog
        if (present(endog_predict)) yp=endog_predict
        if (present(exog_predict)) xp=exog_predict
        m=size(yp,1)
        if (size(yp,2)/=self%k_dep .or. size(xp,2)/=self%k_indep .or. &
            size(xp,1)/=m) return
        if (.not.all(ieee_is_finite(yp)) .or. .not.all(ieee_is_finite(xp))) return
        if (.not.valid_categories(yp,self%dep_type) .or. &
            .not.valid_categories(xp,self%indep_type)) return
        deallocate(values)
        allocate(values(m))
        do i=1,m
            numerator=0.0_dp
            denominator=0.0_dp
            do j=1,self%nobs
                weight=product_kernel(self%exog(j,:),xp(i,:),self%bw(self%k_dep+1:), &
                    self%indep_type,self%nlevels(self%k_dep+1:),.false.)
                if (cdf) then
                    ky=product_cdf(self%endog(j,:),yp(i,:),self%endog, &
                        self%bw(:self%k_dep),self%dep_type,self%nlevels(:self%k_dep))
                else
                    ky=product_kernel(self%endog(j,:),yp(i,:),self%bw(:self%k_dep), &
                        self%dep_type,self%nlevels(:self%k_dep),.false.)
                end if
                numerator=numerator+weight*ky
                denominator=denominator+weight
            end do
            if (denominator<=tiny(1.0_dp)) then
                deallocate(values)
                allocate(values(0))
                return
            end if
            values(i)=numerator/denominator
        end do
    end function conditional_evaluate
end module statsmodels_conditional_kde
