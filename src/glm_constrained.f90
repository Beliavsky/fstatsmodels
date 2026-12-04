! SPDX-License-Identifier: MIT
! Equality-constrained canonical GLMs, using a null-space parameterization.
module statsmodels_glm_constrained
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm, only: glm_results, glm_binomial, glm_poisson
    use statsmodels_glm_power, only: glm_power_results, glm_gaussian, glm_gamma, glm_inverse_gaussian, glm_tweedie
    use statsmodels_glm_negative_binomial, only: glm_negative_binomial, glm_negative_binomial_results
    use statsmodels_regression, only: add_constant
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_normal, only: normal_isf
    use statsmodels_binary_margins, only: glm_mean_marginal_effects, binary_marginal_effects_results
    use statsmodels_glm_prediction, only: glm_prediction_mean, glm_set_inference, &
        glm_coefficient_intervals, glm_inference_critical, glm_prediction_results, glm_prediction_from_params
    use statsmodels_glm_influence, only: glm_influence, glm_influence_results
    use statsmodels_glm_score_core, only: glm_score_test_result, glm_score_test_from_eta
    use statsmodels_glm_wald, only: glm_contrast_results, glm_wald_results, &
        contrast_test => glm_t_test, joint_test => glm_wald_test, &
        glm_wald_term_results, glm_wald_constraint, term_test => glm_wald_test_terms
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: rank_tol=1.0e-12_dp
    public :: glm_fit_constrained, glm_constrained_results
    public :: glm_fit_constrained_general, glm_general_constrained_results, glm_constrained_prediction_results
    public :: glm_constrained_influence_results
    public :: constraint_basis ! Shared internal null-space helper; caller normalizes restriction rows.

    type, extends(glm_results) :: glm_constrained_results
        integer :: constraint_rank=0, lr_df=0, unrestricted_status=-1
        logical :: lr_available=.false.
        real(dp) :: constraint_error=0.0_dp ! maximum scaled equality residual
        real(dp) :: lr_statistic=0.0_dp, lr_pvalue=1.0_dp, unrestricted_llf=0.0_dp
        real(dp), allocatable :: particular_params(:), null_basis(:,:)
        logical, allocatable :: fixed_params(:)
    end type
    type :: glm_constrained_prediction_results
        integer :: status=1
        character(len=180) :: message='Not evaluated'
        real(dp) :: alpha=0.05_dp, df_resid_inference=-1.0_dp
        logical :: use_t=.false.
        real(dp), allocatable :: linear(:), linear_se(:), linear_lower(:), linear_upper(:)
        real(dp), allocatable :: mean(:), mean_se(:), delta_lower(:), delta_upper(:), lower(:), upper(:)
        logical, allocatable :: endpoint_valid(:) ! Inverse-link CI exists on the fitted domain.
    end type
    type, extends(glm_influence_results) :: glm_constrained_influence_results
        !! k_vars counts free coefficients (Cook's distance df); inherited
        !! parameter arrays are in original coordinates, of size k_full.
        integer :: k_full=0
        type(glm_influence_results) :: free
        logical, allocatable :: fixed_params(:), fixed_predictions(:)
    end type
    ! Separate type: diagnostics operate in the free coefficient space.
    type :: glm_general_constrained_results
        real(dp), allocatable :: params(:), cov_params(:,:), bse(:), zvalues(:), pvalues(:)
        real(dp), allocatable :: fittedvalues(:), linear_predictor(:), exog(:,:), offset(:)
        real(dp), allocatable :: endog(:), freq_weights(:), var_weights(:), n_trials(:)
        real(dp), allocatable :: particular_params(:), null_basis(:,:), free_params(:), free_cov_params(:,:)
        real(dp) :: nb_alpha=1.0_dp, link_power=0.0_dp, variance_power=0.0_dp
        logical, allocatable :: fixed_params(:)
        real(dp) :: scale=0.0_dp, llf=0.0_dp, aic=0.0_dp, bic_llf=0.0_dp
        real(dp) :: deviance=0.0_dp, pearson_chi2=0.0_dp, df_resid=0.0_dp, nobs_effective=0.0_dp
        real(dp) :: constraint_error=0.0_dp, lr_statistic=0.0_dp, lr_pvalue=0.0_dp, unrestricted_llf=0.0_dp
        integer :: nobs=0, status=1, iterations=0, constraint_rank=0, df_free=0, lr_df=0, unrestricted_status=-1
        integer :: n_clusters=0, hac_lags=0
        logical :: use_t=.false.
        real(dp) :: df_resid_inference=-1.0_dp
        logical :: converged=.false., inserted_intercept=.false., lr_available=.false., lr_approximate=.false.
        character(len=24) :: family='', link='', cov_type='nonrobust'
        real(dp) :: scaling_factor=1.0_dp
        character(len=180) :: message='Not fitted'
    contains
        procedure :: conf_int => general_constrained_conf_int
        procedure, private :: general_constrained_t_vector, general_constrained_t_matrix
        generic :: t_test => general_constrained_t_vector, general_constrained_t_matrix
        procedure :: wald_test => general_constrained_wald_test
        procedure :: f_test => general_constrained_f_test
        procedure :: wald_test_terms => general_constrained_wald_test_terms
        procedure :: predict => general_constrained_predict
        procedure :: get_prediction => general_constrained_get_prediction
        procedure :: get_prediction_statistic => general_constrained_prediction_statistic
        procedure :: get_margeff => general_constrained_margins
        procedure :: score_test => general_constrained_score_test
        procedure :: get_influence => general_constrained_influence
    end type
contains
    function general_constrained_score_test(self,exog_extra,cov_type,observed,hypothesis,statsmodels_compat, &
            scale) result(out)
        !! Test the original restrictions, optionally jointly with additional regressors.
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: exog_extra(:,:),scale
        character(len=*), intent(in), optional :: cov_type,hypothesis
        logical, intent(in), optional :: observed,statsmodels_compat
        type(glm_score_test_result) :: out
        real(dp), allocatable :: red(:,:),full(:,:),bound(:,:)
        real(dp) :: phi
        integer :: n,k
        character(len=:), allocatable :: ct
        out%message='Score test requires a successful constrained fit with stored data'
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%endog).or..not.allocated(self%exog).or. &
            .not.allocated(self%null_basis).or..not.allocated(self%linear_predictor).or. &
            .not.allocated(self%params)) return
        n=size(self%endog); k=size(self%exog,2)
        red=matmul(self%exog,self%null_basis)
        bound=matmul(abs(self%exog),abs(self%null_basis))
        where(abs(red)<=32.0_dp*epsilon(1.0_dp)*bound) red=0.0_dp
        full=self%exog
        if (present(exog_extra)) then
            if (size(exog_extra,1)/=n) return
            deallocate(full)
            allocate(full(n,k+size(exog_extra,2)))
            full(:,:k)=self%exog; full(:,k+1:)=exog_extra
        end if
        phi=self%scale
        if (present(scale)) phi=scale
        ct=trim(self%cov_type)
        if (present(cov_type)) ct=cov_type
        out=glm_score_test_from_eta(self%endog,self%linear_predictor,red,full,trim(self%family),trim(self%link),phi, &
            freq_weights=self%freq_weights,var_weights=self%var_weights,n_trials=self%n_trials, &
            variance_power=self%variance_power,link_power=self%link_power,nb_alpha=self%nb_alpha, &
            cov_type=ct,observed=observed,statsmodels_compat=statsmodels_compat,hypothesis=hypothesis,separate_design=full)
        out%null_fit_status=self%status
        out%null_params=self%params
    end function general_constrained_score_test

    function general_constrained_influence(self,observed) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        logical, intent(in), optional :: observed
        type(glm_constrained_influence_results) :: out
        real(dp), allocatable :: red(:,:), off(:), bound(:,:)
        real(dp) :: nan
        integer :: k,j
        out%message='Influence requires a successful constrained fit with stored data'
        if (self%status/=0.or..not.allocated(self%endog).or..not.allocated(self%exog).or. &
            .not.allocated(self%null_basis).or..not.allocated(self%free_params).or. &
            .not.allocated(self%free_cov_params)) return
        k=size(self%params); out%k_full=k
        red=matmul(self%exog,self%null_basis)
        bound=matmul(abs(self%exog),abs(self%null_basis))
        where(abs(red)<=32.0_dp*epsilon(1.0_dp)*bound) red=0.0_dp
        off=self%offset+matmul(self%exog,self%particular_params)
        out%free=glm_influence(self%endog,red,self%free_params,trim(self%family), &
            scale=self%scale,observed=observed,offset=off,variance_power=self%variance_power, &
            cov_params=self%free_cov_params,link=trim(self%link),link_power=self%link_power,nb_alpha=self%nb_alpha, &
            freq_weights=self%freq_weights,var_weights=self%var_weights,n_trials=self%n_trials,restricted=.true.)
        out%glm_influence_results=out%free
        if (out%status/=0) return
        out%fixed_params=self%fixed_params
        out%fixed_predictions=all(red==0.0_dp,dim=2)
        out%cov_params=self%cov_params; out%bse=self%bse
        out%d_params=matmul(out%free%d_params,transpose(self%null_basis))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        deallocate(out%dfbetas,out%params_one)
        allocate(out%dfbetas(self%nobs,k),out%params_one(self%nobs,k))
        out%dfbetas=nan
        do j=1,k
            if (self%fixed_params(j)) out%d_params(:,j)=0.0_dp
            if (self%bse(j)>0.0_dp) out%dfbetas(:,j)=out%d_params(:,j)/self%bse(j)
            out%params_one(:,j)=self%params(j)-out%d_params(:,j)
        end do
    end function general_constrained_influence

    subroutine prediction_design(self,x,offset,exposure,design,eta,ok)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:)
        real(dp), allocatable, intent(out) :: design(:,:),eta(:)
        logical, intent(out) :: ok
        integer :: n,k
        ok=.false.
        if (self%status/=0.or..not.allocated(self%params)) return
        k=size(self%params)
        if (present(x)) then
            n=size(x,1)
            if (size(x,2)==k) then
                design=x
            else if (self%inserted_intercept.and.size(x,2)==k-1) then
                allocate(design(n,k)); design(:,1)=1.0_dp; design(:,2:)=x
            else
                return
            end if
        else if (allocated(self%exog)) then
            design=self%exog
        else
            return
        end if
        n=size(design,1)
        if (n<1.or.size(design,2)/=k.or..not.all(ieee_is_finite(design))) return
        eta=matmul(design,self%params)
        if (present(offset)) then
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            eta=eta+offset
        else if (.not.present(x).and..not.present(exposure)) then
            if (allocated(self%offset)) eta=eta+self%offset
        end if
        if (present(exposure)) then
            if (self%family=='binomial'.or.self%link/='log'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            eta=eta+log(exposure)
        end if
        ok=all(ieee_is_finite(eta))
    end subroutine

    pure subroutine constrained_mean(self,eta,mu,der,ok)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: eta
        real(dp), intent(out) :: mu,der
        logical, intent(out) :: ok
        call glm_prediction_mean(trim(self%family),trim(self%link),self%nb_alpha,self%link_power,eta,mu,der,ok)
    end subroutine

    function general_constrained_predict(self,x,offset,exposure,valid,linear) result(pred)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:)
        logical, intent(out), optional :: valid
        logical, intent(in), optional :: linear
        real(dp), allocatable :: pred(:),design(:,:),eta(:)
        real(dp) :: der
        integer :: i
        logical :: ok
        allocate(pred(0)); if (present(valid)) valid=.false.
        call prediction_design(self,x,offset,exposure,design,eta,ok)
        if (.not.ok) return
        if (present(linear)) then
            if (linear) then
                pred=eta; if (present(valid)) valid=.true.
                return
            end if
        end if
        deallocate(pred); allocate(pred(size(eta)))
        do i=1,size(eta)
            call constrained_mean(self,eta(i),pred(i),der,ok)
            if (.not.ok) then
                deallocate(pred); allocate(pred(0)); return
            end if
        end do
        if (present(valid)) valid=.true.
    end function

    subroutine projected_covariance(self,jac,cov,ok)
        !! Work in the free coefficient coordinates, avoiding cancellation
        !! in predictions/contrasts that are fixed by the restrictions.
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: jac(:,:)
        real(dp), allocatable, intent(out) :: cov(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: jz(:,:),work(:,:),bound(:,:)
        real(dp) :: roundoff
        integer :: i,n,k
        ok=.false.; n=size(jac,1); k=size(jac,2)
        if (.not.allocated(self%null_basis).or..not.allocated(self%free_cov_params)) return
        if (size(self%null_basis,1)/=k) return
        jz=matmul(jac,self%null_basis)
        bound=matmul(abs(jac),abs(self%null_basis))
        where(abs(jz)<=32.0_dp*epsilon(1.0_dp)*bound) jz=0.0_dp
        work=matmul(jz,self%free_cov_params)
        cov=matmul(work,transpose(jz)); cov=0.5_dp*cov+0.5_dp*transpose(cov)
        if (.not.all(ieee_is_finite(cov))) return
        do i=1,n
            roundoff=128.0_dp*epsilon(1.0_dp)*sum(abs(work(i,:)*jz(i,:)))
            if (cov(i,i)<-roundoff) return
            cov(i,i)=max(0.0_dp,cov(i,i))
        end do
        ok=.true.
    end subroutine

    function general_constrained_t_vector(self,r,q,use_t,alpha) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: r(:)
        real(dp), intent(in), optional :: q,alpha
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        logical :: student
        real(dp) :: df
        out%message='Contrast inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        if(.not.allocated(self%null_basis).or..not.allocated(self%free_cov_params)) return
        student=self%use_t
        if(present(use_t)) student=use_t
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=contrast_test(self%params,self%free_cov_params,r,q,student,df,alpha,basis=self%null_basis)
    end function

    function general_constrained_t_matrix(self,r,q,use_t,alpha) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:),alpha
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        logical :: student
        real(dp) :: df
        out%message='Contrast inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        if(.not.allocated(self%null_basis).or..not.allocated(self%free_cov_params)) return
        student=self%use_t
        if(present(use_t)) student=use_t
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=contrast_test(self%params,self%free_cov_params,r,q,student,df,alpha,basis=self%null_basis)
    end function

    function general_constrained_wald_test(self,r,q,use_f) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        logical, intent(in), optional :: use_f
        type(glm_wald_results) :: out
        logical :: ftest
        real(dp) :: df
        out%message='Wald inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        if(.not.allocated(self%null_basis).or..not.allocated(self%free_cov_params)) return
        ftest=self%use_t
        if(present(use_f)) ftest=use_f
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=joint_test(self%params,self%free_cov_params,r,q,ftest,df,basis=self%null_basis)
    end function

    function general_constrained_wald_test_terms(self,term_names,skip_single,combine_terms,extra_constraints,use_f) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        character(*), intent(in), optional :: term_names(:),combine_terms(:)
        logical, intent(in), optional :: skip_single,use_f
        type(glm_wald_constraint), intent(in), optional :: extra_constraints(:)
        type(glm_wald_term_results) :: out
        logical :: ftest
        real(dp) :: df
        out%message='Wald inference requires a successful fit with covariance'
        if(self%status/=0.or..not.allocated(self%params).or..not.allocated(self%cov_params)) return
        if(.not.allocated(self%null_basis).or..not.allocated(self%free_cov_params)) return
        ftest=self%use_t
        if(present(use_f)) ftest=use_f
        df=self%df_resid_inference
        if(df<0.0_dp) df=self%df_resid
        out=term_test(self%params,self%free_cov_params,term_names,skip_single, &
            combine_terms,extra_constraints,ftest,df,basis=self%null_basis)
    end function

    function general_constrained_f_test(self,r,q) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(glm_wald_results) :: out
        out=self%wald_test(r,q,use_f=.true.)
    end function

    function general_constrained_conf_int(self,alpha) result(ci)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        ci=glm_coefficient_intervals(self%params,self%bse,self%status,self%use_t,self%df_resid_inference,alpha)
    end function

    function general_constrained_get_prediction(self,x,offset,exposure,alpha,statsmodels_compat) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:),alpha
        type(glm_constrained_prediction_results) :: out
        real(dp), allocatable :: design(:,:),eta(:),row_cov(:,:)
        real(dp) :: crit,der,a,b,unused,nan
        logical :: ok,lo_ok,hi_ok,compat
        logical, intent(in), optional :: statsmodels_compat
        integer :: n,i
        if (present(alpha)) out%alpha=alpha
        out%message='alpha must be strictly between zero and one'
        if (.not.ieee_is_finite(out%alpha)) return
        if (out%alpha<=0.0_dp.or.out%alpha>=1.0_dp.or.0.5_dp*out%alpha<=0.0_dp) return
        out%use_t=self%use_t; out%df_resid_inference=self%df_resid_inference
        compat=.true.; if (present(statsmodels_compat)) compat=statsmodels_compat
        if (compat) out%df_resid_inference=self%df_resid
        crit=glm_inference_critical(out%alpha,out%use_t,out%df_resid_inference)
        if (.not.ieee_is_finite(crit)) return
        out%message='Invalid prediction design, offset, exposure or unsuccessful fit'
        call prediction_design(self,x,offset,exposure,design,eta,ok)
        if (.not.ok) return
        n=size(eta); nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%linear=eta
        allocate(out%linear_se(n),out%linear_lower(n),out%linear_upper(n),out%mean(n),out%mean_se(n), &
            out%lower(n),out%upper(n),out%delta_lower(n),out%delta_upper(n),out%endpoint_valid(n))
        out%lower=nan; out%upper=nan; out%endpoint_valid=.false.
        do i=1,n
            out%message='Invalid inverse-link predictor'
            call constrained_mean(self,eta(i),out%mean(i),der,ok)
            if (.not.ok) return
            ! Only a scalar quadratic form per row; no n-by-n prediction matrix.
            out%message='Invalid prediction covariance'; out%status=2
            call projected_covariance(self,design(i:i,:),row_cov,ok)
            if (.not.ok) return
            out%linear_se(i)=sqrt(row_cov(1,1)); out%mean_se(i)=abs(der)*out%linear_se(i)
            if (.not.ieee_is_finite(out%mean_se(i))) return
            out%linear_lower(i)=eta(i)-crit*out%linear_se(i); out%linear_upper(i)=eta(i)+crit*out%linear_se(i)
            out%delta_lower(i)=out%mean(i)-crit*out%mean_se(i); out%delta_upper(i)=out%mean(i)+crit*out%mean_se(i)
            if (.not.all(ieee_is_finite([out%linear_lower(i),out%linear_upper(i), &
                out%delta_lower(i),out%delta_upper(i)]))) return
            call constrained_mean(self,out%linear_lower(i),a,unused,lo_ok)
            call constrained_mean(self,out%linear_upper(i),b,unused,hi_ok)
            ! A signed Gaussian inverse interval cannot cross its pole.
            if (self%link=='inverse') then
                if (out%linear_lower(i)<=0.0_dp.and.out%linear_upper(i)>=0.0_dp) lo_ok=.false.
            end if
            if (lo_ok.and.hi_ok) then
                out%lower(i)=min(a,b); out%upper(i)=max(a,b); out%endpoint_valid(i)=.true.
            end if
        end do
        out%status=0; out%message='OK'
    end function

    function general_constrained_prediction_statistic(self,x,offset,exposure,alpha,which,average, &
            agg_weights,statsmodels_compat) result(out)
        !! Generic prediction statistics, with Jacobians in free coordinates.
        !! Keep the original full predictor, including the particular solution,
        !! while projecting the derivative design onto the restriction null space.
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),offset(:),exposure(:),alpha,agg_weights(:)
        character(len=*), intent(in), optional :: which
        logical, intent(in), optional :: average,statsmodels_compat
        type(glm_prediction_results) :: out
        real(dp), allocatable :: design(:,:),eta(:),red(:,:),bound(:,:)
        real(dp) :: df
        logical :: ok,student,compat,avg
        character(len=:), allocatable :: statistic
        out%message='Prediction inference requires a successful constrained fit with stored free covariance'
        if (.not.allocated(self%null_basis).or..not.allocated(self%free_params).or. &
            .not.allocated(self%free_cov_params)) return
        call prediction_design(self,x,offset,exposure,design,eta,ok)
        if (.not.ok) return
        if (size(self%null_basis,1)/=size(design,2)) return
        red=matmul(design,self%null_basis)
        bound=matmul(abs(design),abs(self%null_basis))
        where(abs(red)<=32.0_dp*epsilon(1.0_dp)*bound) red=0.0_dp
        student=self%use_t; df=self%df_resid_inference
        compat=.true.; if (present(statsmodels_compat)) compat=statsmodels_compat
        avg=.false.; if (present(average)) avg=average
        statistic='mean'; if (present(which)) statistic=which
        if (compat) then
            df=self%df_resid
            if (statistic=='var_unscaled'.or.(avg.and.statistic/='linear')) student=.false.
        end if
        out=glm_prediction_from_params(self%free_params,self%free_cov_params,red,trim(self%family), &
            trim(self%link),alpha=alpha,which=which,average=average,agg_weights=agg_weights, &
            variance_power=self%variance_power,link_power=self%link_power,nb_alpha=self%nb_alpha, &
            use_t=student,df_resid_inference=df,linear_predictor=eta)
    end function general_constrained_prediction_statistic

    function general_constrained_margins(self,x,at,method,dummy,count,atexog,alpha,offset,exposure) result(out)
        class(glm_general_constrained_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:),atexog(:,:),alpha,offset(:),exposure(:)
        character(len=*), intent(in), optional :: at,method
        logical, intent(in), optional :: dummy,count
        type(binary_marginal_effects_results) :: out
        real(dp), allocatable :: design(:,:),fixed(:),cov(:,:)
        real(dp) :: crit,nan
        integer :: i,n
        logical :: ok,positive,probability,signed_inverse
        out%message='Need successful constrained fit and reference design'
        if (self%status/=0.or..not.allocated(self%params)) return
        if (present(x)) then
            design=x
        else if (allocated(self%exog)) then
            design=self%exog
        else
            return
        end if
        if (present(offset)) then
            fixed=offset
        else if (.not.present(exposure).and..not.present(x).and..not.present(atexog)) then
            if (allocated(self%offset)) fixed=self%offset
        end if
        probability=self%family=='binomial'
        positive=self%family/='gaussian'.and..not.probability
        signed_inverse=self%family=='gaussian'
        out=glm_mean_marginal_effects(self%params,design,self%link,inserted_intercept=self%inserted_intercept, &
            at=at,method=method,dummy=dummy,count=count,atexog=atexog,alpha=alpha,offset=fixed,exposure=exposure, &
            positive_mean=positive,probability_mean=probability,nb_alpha=self%nb_alpha, &
            link_power=self%link_power,signed_inverse=signed_inverse)
        if (out%status/=0.or..not.allocated(out%jacobian)) return
        out%status=2; out%message='Invalid constrained marginal-effect covariance'
        call projected_covariance(self,out%jacobian,cov,ok)
        if (.not.ok) return
        out%margeff_cov=cov; n=size(out%margeff)
        allocate(out%margeff_se(n),out%zvalues(n),out%pvalues(n),out%lower(n),out%upper(n))
        nan=ieee_value(0.0_dp,ieee_quiet_nan); crit=normal_isf(0.5_dp*out%alpha)
        out%zvalues=nan; out%pvalues=nan
        do i=1,n
            out%margeff_se(i)=sqrt(cov(i,i))
            if (out%margeff_se(i)>0.0_dp) then
                out%zvalues(i)=out%margeff(i)/out%margeff_se(i)
                out%pvalues(i)=erfc(abs(out%zvalues(i))/sqrt(2.0_dp))
            end if
        end do
        out%lower=out%margeff-crit*out%margeff_se; out%upper=out%margeff+crit*out%margeff_se
        out%status=0; out%message='OK'; out%has_inference=.true.
    end function

    function glm_fit_constrained(y,x,r,q,family,add_intercept,offset,max_iter,tol,lr_test) result(res)
        !! R*beta=q. R columns follow the full design, including a possible inserted intercept.
        !! The reduced GLM has design X*Z and offset offset+X*beta0, where R*Z=0.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: lr_test
        type(glm_constrained_results) :: res
        type(glm_results) :: fit, unrestricted
        real(dp), allocatable :: design(:,:), beta0(:), z(:,:), fixed(:), reduced_offset(:), beta(:), cov(:,:)
        real(dp), allocatable :: rs(:,:), qs(:)
        real(dp) :: nan, scale, rownorm, error_bound
        integer :: n,k,m,j,rank,status
        logical :: inserted, make_const, compare

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%lr_statistic=nan
        res%lr_pvalue=nan
        res%unrestricted_llf=nan
        n=size(y)
        res%nobs=n
        res%family=family
        res%message='Need finite y, x and compatible R, q; n>=3'
        if (n<3.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) design=add_constant(x)
        k=size(design,2)
        inserted=k>size(x,2)
        m=size(r,1)
        if (size(r,2)/=k.or.size(q)/=m) return
        if (.not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(q))) return
        res%message='Supported families are binomial (Bernoulli logit) and poisson (log link)'
        if (family/='binomial'.and.family/='poisson') return
        allocate(fixed(n))
        fixed=0.0_dp
        if (present(offset)) then
            res%message='Need finite offset of length n'
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        ! Normalize each nonzero restriction independently. This makes the rank
        ! decision insensitive to arbitrary units or sign changes in the rows.
        allocate(rs(m,k),qs(m))
        rs=0.0_dp
        qs=0.0_dp
        do j=1,m
            scale=maxval(abs(r(j,:)))
            if (scale<=0.0_dp) then
                if (abs(q(j))>0.0_dp) then
                    res%status=2
                    res%message='Inconsistent zero restriction row'
                    return
                end if
                cycle
            end if
            rs(j,:)=r(j,:)/scale
            rownorm=norm2(rs(j,:))
            rs(j,:)=rs(j,:)/rownorm
            qs(j)=(q(j)/scale)/rownorm
        end do
        res%message='Scaled restriction right-hand side is nonfinite'
        if (.not.all(ieee_is_finite(qs))) return
        call constraint_basis(rs,qs,beta0,z,rank,status)
        res%constraint_rank=rank
        if (status/=0) then
            res%status=2
            res%message='Restrictions inconsistent or too ill-conditioned'
            return
        end if
        res%particular_params=beta0
        res%null_basis=z
        reduced_offset=fixed+matmul(design,beta0)
        fit=fit_family(y,matmul(design,z),family,reduced_offset,max_iter,tol)
        if (fit%status/=0) then
            res%status=3
            res%message='Reduced GLM: '//trim(fit%message)
            return
        end if
        beta=beta0+matmul(z,fit%params)
        cov=matmul(z,matmul(fit%cov_params,transpose(z)))
        cov=0.5_dp*(cov+transpose(cov))
        res%constraint_error=0.0_dp
        do j=1,m
            error_bound=1.0_dp+abs(qs(j))+dot_product(abs(rs(j,:)),abs(beta))
            res%constraint_error=max(res%constraint_error,abs(dot_product(rs(j,:),beta)-qs(j))/error_bound)
        end do
        res%message='Constraint reconstruction failed'
        if (.not.all(ieee_is_finite(beta)).or..not.all(ieee_is_finite(cov)).or. &
            res%constraint_error>10.0_dp*rank_tol) then
            res%status=3
            return
        end if
        res%glm_results=fit
        res%params=beta
        res%cov_params=cov
        res%inserted_intercept=inserted
        if (allocated(res%exog)) deallocate(res%exog)
        res%exog=design
        if (allocated(res%offset)) deallocate(res%offset)
        if (present(offset)) res%offset=offset
        ! Degrees of freedom and information criteria from the reduced fit
        ! count only free parameters. Fixed coordinates have no z-test.
        if (allocated(res%bse)) deallocate(res%bse,res%zvalues,res%pvalues)
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k),res%fixed_params(k))
        res%zvalues=nan
        res%pvalues=nan
        do j=1,k
            res%fixed_params(j)=norm2(z(j,:))<=32.0_dp*epsilon(1.0_dp)*real(k,dp)
            res%bse(j)=sqrt(max(0.0_dp,cov(j,j)))
            if (res%fixed_params(j)) then
                res%bse(j)=0.0_dp
                res%cov_params(j,:)=0.0_dp
                res%cov_params(:,j)=0.0_dp
            else if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        compare=.true.
        if (present(lr_test)) compare=lr_test
        if (.not.compare.or.rank==0) return
        unrestricted=fit_family(y,design,family,fixed,max_iter,tol)
        res%unrestricted_status=unrestricted%status
        if (unrestricted%status/=0) return
        res%unrestricted_llf=unrestricted%llf
        if (unrestricted%llf<res%llf-1.0e-8_dp*(1.0_dp+abs(res%llf))) return
        res%lr_df=rank
        res%lr_statistic=max(0.0_dp,2.0_dp*(unrestricted%llf-res%llf))
        res%lr_pvalue=gammaincc(0.5_dp*real(rank,dp),0.5_dp*res%lr_statistic)
        res%lr_available=.true.
    end function

    function fit_family(y,x,family,offset,max_iter,tol) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: family
        real(dp), intent(in) :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(glm_results) :: res
        if (family=='binomial') then
            res=glm_binomial(y,x,max_iter=max_iter,tol=tol,offset=offset)
        else
            res=glm_poisson(y,x,max_iter=max_iter,tol=tol,offset=offset)
        end if
    end function

    function glm_fit_constrained_general(y,x,r,q,family,link,add_intercept,offset,exposure, &
        freq_weights,var_weights,n_trials,variance_power,link_power,nb_alpha,cov_type,hac_lags, &
        groups,use_correction,groups2,kernel,max_iter,tol,start_params,lr_test,fixed_scale,scale_type,eql, &
        use_t,df_correction,time,hac_correction,scaling_factor) result(res)
        !! R beta=q; use orthonormal null-space coordinates and transform covariance back.
        !! For grouped binomial responses supply proportions and integer n_trials.
        !! start_params is specified in full coefficient coordinates, then projected onto the restrictions.
        real(dp), intent(in) :: y(:),x(:,:),r(:,:),q(:)
        character(len=*), intent(in) :: family,link
        logical, intent(in), optional :: add_intercept,use_correction,lr_test,eql,use_t,df_correction
        real(dp), intent(in), optional :: offset(:),exposure(:),freq_weights(:),var_weights(:),n_trials(:)
        real(dp), intent(in), optional :: variance_power,link_power,nb_alpha,tol,start_params(:),fixed_scale
        character(len=*), intent(in), optional :: cov_type,kernel,scale_type,hac_correction
        real(dp), intent(in), optional :: scaling_factor
        integer, intent(in), optional :: hac_lags,groups(:),groups2(:),max_iter,time(:)
        type(glm_general_constrained_results) :: res, unrestricted
        real(dp), allocatable :: design(:,:),fixed(:),rs(:,:),qs(:),beta0(:),z(:,:),initial(:),counts(:,:)
        real(dp), allocatable :: beta(:),cov(:,:),red(:,:),red_offset(:)
        real(dp) :: nan,row_scale,row_norm,bound,vp
        integer :: n,k,m,j,rank,st
        logical :: compare,quasi
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%llf=nan; res%aic=nan; res%bic_llf=nan
        res%lr_statistic=nan; res%lr_pvalue=nan; res%unrestricted_llf=nan
        n=size(y); res%nobs=n; res%family=family; res%link=link
        res%message='Need finite response and design, with n>=3 and at least one column'
        if (n<3.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        k=size(design,2); m=size(r,1)
        res%message='R must have one column per original coefficient and q one entry per row'
        if (size(r,2)/=k.or.size(q)/=m) return
        if (.not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(q))) return
        allocate(fixed(n)); fixed=0.0_dp
        if (present(offset)) then
            res%message='Invalid offset'
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        if (present(exposure)) then
            res%message='Exposure requires a non-binomial log link and positive values'
            if (link/='log'.or.family=='binomial'.or.size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)).or.any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        if (present(n_trials)) then
            res%message='Grouped binomial requires proportions and finite positive integer trial counts'
            if (family/='binomial'.or.size(n_trials)/=n) return
            if (.not.all(ieee_is_finite(n_trials)).or.any(n_trials<=0.0_dp.or.n_trials>exp(40.0_dp))) return
            if (any(n_trials/=anint(n_trials)).or.any(y<0.0_dp.or.y>1.0_dp)) return
            allocate(counts(n,2)); counts(:,1)=anint(y*n_trials)
            if (any(abs(y*n_trials-counts(:,1))>1.0e-8_dp*(1.0_dp+abs(counts(:,1))))) return
            counts(:,2)=n_trials-counts(:,1)
        end if
        vp=1.5_dp
        if (present(variance_power)) vp=variance_power
        quasi=.false.
        if (present(eql)) quasi=eql
        res%message='EQL requires Tweedie'
        if (quasi.and.family/='tweedie') return
        if (present(start_params)) then
            res%message='start_params must be finite in original coefficient coordinates'
            if (size(start_params)/=k.or..not.all(ieee_is_finite(start_params))) return
        end if
        allocate(rs(m,k),qs(m)); rs=0.0_dp; qs=0.0_dp
        do j=1,m
            row_scale=maxval(abs(r(j,:)))
            if (row_scale==0.0_dp) then
                if (q(j)/=0.0_dp) then
                    res%status=2; res%message='Inconsistent zero restriction row'; return
                end if
                cycle
            end if
            rs(j,:)=r(j,:)/row_scale; row_norm=norm2(rs(j,:))
            rs(j,:)=rs(j,:)/row_norm; qs(j)=(q(j)/row_scale)/row_norm
        end do
        res%message='Nonfinite scaled constraint'; if (.not.all(ieee_is_finite(qs))) return
        call constraint_basis(rs,qs,beta0,z,rank,st)
        res%constraint_rank=rank; res%df_free=k-rank
        if (st/=0) then
            res%status=2; res%message='Restrictions inconsistent or too ill-conditioned'; return
        end if
        ! A full-rank restriction leaves an n-by-zero design. Its predictor
        ! is entirely offset-driven; the ordinary GLM cores evaluate it
        ! without a scoring iteration or a matrix inverse.
        if (rank==k) then
            res%message='Fully fixed models support nonrobust covariance only'
            if (present(cov_type)) then
                if (trim(cov_type)/='nonrobust') return
            end if
            if (present(hac_lags).or.present(groups).or.present(groups2).or.present(kernel).or. &
                present(use_correction).or.present(time).or.present(hac_correction).or.present(scaling_factor)) return
        end if
        red=matmul(design,z); red_offset=fixed+matmul(design,beta0)
        if (present(start_params)) initial=matmul(transpose(z),start_params-beta0)
        call fit_general(y,red,red_offset,res,initial,cov_type,hac_lags,groups,use_correction,groups2,kernel, &
            time,hac_correction,scaling_factor)
        if (res%status/=0) then
            res%message='Reduced GLM: '//trim(res%message); return
        end if
        res%free_params=res%params; res%free_cov_params=res%cov_params
        beta=beta0+matmul(z,res%params)
        cov=matmul(z,matmul(res%cov_params,transpose(z))); cov=0.5_dp*(cov+transpose(cov))
        do j=1,m
            bound=1.0_dp+abs(qs(j))+dot_product(abs(rs(j,:)),abs(beta))
            res%constraint_error=max(res%constraint_error,abs(dot_product(rs(j,:),beta)-qs(j))/bound)
        end do
        if (.not.all(ieee_is_finite(beta)).or..not.all(ieee_is_finite(cov)).or. &
            res%constraint_error>10.0_dp*rank_tol) then
            res%status=3; res%converged=.false.; res%message='Constraint reconstruction failed'; return
        end if
        res%params=beta; res%cov_params=cov; res%particular_params=beta0; res%null_basis=z
        res%exog=design; res%offset=fixed; res%linear_predictor=matmul(design,beta)+fixed
        res%endog=y
        allocate(res%freq_weights(n),res%var_weights(n))
        res%freq_weights=1.0_dp; res%var_weights=1.0_dp
        if (present(freq_weights)) res%freq_weights=freq_weights
        if (present(var_weights)) res%var_weights=var_weights
        if (present(n_trials)) res%n_trials=n_trials
        res%inserted_intercept=k>size(x,2)
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k),res%fixed_params(k))
        res%bse=nan; res%zvalues=nan; res%pvalues=nan
        do j=1,k
            res%fixed_params(j)=norm2(z(j,:))<=32.0_dp*epsilon(1.0_dp)*real(k,dp)
            if (res%fixed_params(j)) then
                res%bse(j)=0.0_dp; res%cov_params(j,:)=0.0_dp; res%cov_params(:,j)=0.0_dp
            else if (cov(j,j)>=0.0_dp) then
                res%bse(j)=sqrt(cov(j,j))
                if (res%bse(j)>0.0_dp) then
                    res%zvalues(j)=beta(j)/res%bse(j); res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
                end if
            end if
        end do
        call glm_set_inference(res%status,res%message,res%df_resid,res%n_clusters,res%cov_type, &
            res%zvalues,res%pvalues,res%use_t,res%df_resid_inference,use_t,df_correction)
        if (res%status/=0) return
        compare=.true.; if (present(lr_test)) compare=lr_test
        if (.not.compare.or.rank==0.or..not.ieee_is_finite(res%llf)) return
        if (family=='tweedie'.and.quasi.and.vp>1.0_dp.and.vp<2.0_dp) return
        call fit_general(y,design,fixed,unrestricted,beta)
        res%unrestricted_status=unrestricted%status
        if (unrestricted%status/=0.or..not.ieee_is_finite(unrestricted%llf)) return
        res%unrestricted_llf=unrestricted%llf
        if (unrestricted%llf<res%llf-1.0e-8_dp*(1.0_dp+abs(res%llf))) return
        res%lr_df=rank; res%lr_statistic=max(0.0_dp,2.0_dp*(unrestricted%llf-res%llf))
        res%lr_pvalue=gammaincc(0.5_dp*real(rank,dp),0.5_dp*res%lr_statistic)
        res%lr_available=.true.
        res%lr_approximate=.not.(family=='binomial'.or.family=='poisson'.or.family=='negative_binomial'.or. &
            present(fixed_scale).or.(family=='gaussian'.and.link=='identity'))
        ! A non-unit discrete dispersion is a working/quasi-likelihood convention.
        if (family=='binomial'.or.family=='poisson'.or.family=='negative_binomial') then
            if (present(scale_type).or.res%scale/=1.0_dp) res%lr_approximate=.true.
        end if
    contains
        subroutine fit_general(y0,x0,off,out,start,ct,lags,g,corr,g2,ker,tm,hc,sf)
            real(dp), intent(in) :: y0(:),x0(:,:),off(:)
            real(dp), intent(in), optional :: start(:),sf
            type(glm_general_constrained_results), intent(inout) :: out
            character(len=*), intent(in), optional :: ct,ker,hc
            integer, intent(in), optional :: lags,g(:),g2(:),tm(:)
            logical, intent(in), optional :: corr
            type(glm_results) :: f
            type(glm_power_results) :: p
            type(glm_negative_binomial_results) :: nb
            select case(family)
            case('binomial')
                if (allocated(counts)) then
                    f=glm_binomial(counts,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                        start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                        use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
                else
                    f=glm_binomial(y0,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                        start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                        use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
                end if
            case('poisson')
                f=glm_poisson(y0,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                    start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                    use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case('gaussian')
                p=glm_gaussian(y0,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                    start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                    use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case('gamma')
                p=glm_gamma(y0,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                    start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                    use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case('inverse_gaussian')
                p=glm_inverse_gaussian(y0,x0,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                    start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                    use_correction=corr,groups2=g2,kernel=ker,fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case('tweedie')
                p=glm_tweedie(y0,x0,vp,link=link,offset=off,freq_weights=freq_weights,var_weights=var_weights, &
                    start_params=start,max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g, &
                    use_correction=corr,groups2=g2,kernel=ker,link_power=link_power,eql=eql, &
                    fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case('negative_binomial')
                nb=glm_negative_binomial(y0,x0,alpha=nb_alpha,link=link,link_power=link_power, &
                    offset=off,freq_weights=freq_weights,var_weights=var_weights,start_params=start, &
                    max_iter=max_iter,tol=tol,cov_type=ct,hac_lags=lags,groups=g,use_correction=corr,groups2=g2,kernel=ker, &
                    fixed_scale=fixed_scale,scale_type=scale_type, &
                    time=tm,hac_correction=hc,scaling_factor=sf)
            case default
                out%status=1; out%message='Unsupported GLM family'; return
            end select
            select case(family)
            case('binomial','poisson')
                out%status=f%status; out%message=f%message
                if (out%status/=0) return
                out%family=f%family; out%link=f%link
                out%params=f%params
                out%cov_params=f%cov_params
                out%fittedvalues=f%fittedvalues
                out%scale=f%scale
                out%llf=f%llf
                out%aic=f%aic
                out%bic_llf=f%bic_llf
                out%deviance=f%deviance
                out%pearson_chi2=f%pearson_chi2
                out%df_resid=f%df_resid
                out%nobs_effective=f%nobs_effective
                out%iterations=f%iterations
                out%converged=f%converged
                out%cov_type=f%cov_type
                out%scaling_factor=f%scaling_factor
                out%n_clusters=f%n_clusters
                out%hac_lags=f%hac_lags
            case('gaussian','gamma','inverse_gaussian','tweedie')
                out%status=p%status; out%message=p%message
                if (out%status/=0) return
                out%family=p%family; out%link=p%link; out%link_power=p%link_power
                out%variance_power=p%var_power
                out%params=p%params
                out%cov_params=p%cov_params
                out%fittedvalues=p%fittedvalues
                out%scale=p%scale
                out%llf=p%llf
                out%aic=p%aic
                out%bic_llf=p%bic_llf
                out%deviance=p%deviance
                out%pearson_chi2=p%pearson_chi2
                out%df_resid=p%df_resid
                out%nobs_effective=p%nobs_effective
                out%iterations=p%iterations
                out%converged=p%converged
                out%cov_type=p%cov_type
                out%scaling_factor=p%scaling_factor
                out%n_clusters=p%n_clusters
                out%hac_lags=p%hac_lags
            case('negative_binomial')
                out%status=nb%status; out%message=nb%message
                if (out%status/=0) return
                out%family='negative_binomial'; out%link=nb%link; out%link_power=nb%link_power; out%nb_alpha=nb%alpha
                out%params=nb%params
                out%cov_params=nb%cov_params
                out%fittedvalues=nb%fittedvalues
                out%scale=nb%scale
                out%llf=nb%llf
                out%aic=nb%aic
                out%bic_llf=nb%bic_llf
                out%deviance=nb%deviance
                out%pearson_chi2=nb%pearson_chi2
                out%df_resid=nb%df_resid
                out%nobs_effective=nb%nobs_effective
                out%iterations=nb%iterations
                out%converged=nb%converged
                out%cov_type=nb%cov_type
                out%scaling_factor=nb%scaling_factor
                out%n_clusters=nb%n_clusters
                out%hac_lags=nb%hac_lags
            end select
        end subroutine fit_general
    end function glm_fit_constrained_general

    subroutine constraint_basis(r,q,beta0,z,rank,status)
        !! Pivoted, twice-reorthogonalized Gram-Schmidt on the row space of R.
        !! Apply the same operations to q; redundant restrictions are permitted
        !! only if the resulting particular solution satisfies every original row.
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        real(dp), allocatable, intent(out) :: beta0(:)
        real(dp), allocatable, intent(out) :: z(:,:)
        integer, intent(out) :: rank
        integer, intent(out) :: status
        real(dp), allocatable :: work(:,:), rhs(:), basis(:,:), d(:), norms(:), v(:)
        real(dp) :: length, coef, bound
        integer :: k,m,j,h,pivot,pass,l
        k=size(r,2)
        m=size(r,1)
        allocate(basis(k,k),d(k),v(k),beta0(k))
        work=transpose(r)
        rhs=q
        basis=0.0_dp
        d=0.0_dp
        rank=0
        status=1
        allocate(norms(m))
        do l=1,min(k,m)
            do j=1,m
                norms(j)=norm2(work(:,j))
            end do
            pivot=maxloc(norms,dim=1)
            length=norms(pivot)
            if (length<=rank_tol) exit
            basis(:,l)=work(:,pivot)/length
            d(l)=rhs(pivot)/length
            rank=l
            do pass=1,2
                do j=1,m
                    coef=dot_product(basis(:,l),work(:,j))
                    work(:,j)=work(:,j)-coef*basis(:,l)
                    rhs(j)=rhs(j)-coef*d(l)
                end do
            end do
            work(:,pivot)=0.0_dp
            rhs(pivot)=0.0_dp
        end do
        beta0=matmul(basis(:,:rank),d(:rank))
        if (.not.all(ieee_is_finite(beta0))) return
        do j=1,m
            bound=1.0_dp+abs(q(j))+dot_product(abs(r(j,:)),abs(beta0))
            if (abs(dot_product(r(j,:),beta0)-q(j))>10.0_dp*rank_tol*bound) return
        end do
        ! Complete the orthonormal basis using projected coordinate vectors.
        ! Pivot on the largest residual so that no nearly zero vector is normalized.
        deallocate(work,norms)
        allocate(work(k,k),norms(k))
        work=0.0_dp
        do j=1,k
            work(j,j)=1.0_dp
        end do
        do pass=1,2
            do h=1,rank
                do j=1,k
                    work(:,j)=work(:,j)-dot_product(basis(:,h),work(:,j))*basis(:,h)
                end do
            end do
        end do
        do l=rank+1,k
            do j=1,k
                norms(j)=norm2(work(:,j))
            end do
            pivot=maxloc(norms,dim=1)
            v=work(:,pivot)
            do pass=1,2
                do h=1,l-1
                    v=v-dot_product(basis(:,h),v)*basis(:,h)
                end do
            end do
            length=norm2(v)
            if (length<=rank_tol) return
            basis(:,l)=v/length
            do pass=1,2
                do j=1,k
                    work(:,j)=work(:,j)-dot_product(basis(:,l),work(:,j))*basis(:,l)
                end do
            end do
            work(:,pivot)=0.0_dp
        end do
        z=basis(:,rank+1:k)
        status=0
    end subroutine
end module statsmodels_glm_constrained
