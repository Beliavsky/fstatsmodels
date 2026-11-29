! SPDX-License-Identifier: MIT
! Common return type for count-model mean marginal effects.
module statsmodels_count_margins
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use scifort_normal, only: normal_ppf
    use scifort_math, only: log1p_safe
    use scifort_student_t, only: t_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: count_marginal_effects, add_count_marginal_inference, count_sandwich_covariance
    public :: count_cluster_covariance, count_unique_groups
    public :: count_cluster2_covariance, count_unique_pairs
    public :: count_wild_cluster_bootstrap, count_wild_bootstrap_results
    public :: inflation_link_valid, inflation_probability, inflation_logcdf, inflation_derivative, &
        inflation_terms, inflation_start

    type :: count_marginal_effects
        !! Derivatives of the unconditional mean E[Y], keeping offset and exposure fixed.
        !! Designs can differ. Effects are partial, not automatically combined by name.
        real(dp), allocatable :: mean(:)                 !! E[Y] at each supplied design row
        real(dp), allocatable :: dmean_deta_count(:)     !! d E[Y] / d count log mean eta
        real(dp), allocatable :: dmean_deta_gate(:)      !! d E[Y] / d inflation/hurdle linear predictor
        real(dp), allocatable :: dmean_dx_count(:,:)    !! d E[Y] / d X_ij, n by k
        real(dp), allocatable :: dmean_dx_gate(:,:)     !! d E[Y] / d Z_ij, n by q
        real(dp), allocatable :: ame_count(:)           !! sample average partial effects for X columns
        real(dp), allocatable :: ame_gate(:)            !! sample average partial effects for Z columns
        real(dp), allocatable :: se_dmean_dx_count(:,:) !! delta-method SE for pointwise count effects
        real(dp), allocatable :: se_dmean_dx_gate(:,:)  !! delta-method SE for pointwise gate effects
        real(dp), allocatable :: ci_lower_count(:,:),ci_upper_count(:,:) !! count effect Wald CI
        real(dp), allocatable :: ci_lower_gate(:,:),ci_upper_gate(:,:)   !! gate effect Wald CI
        real(dp), allocatable :: ame_se_count(:),ame_se_gate(:)          !! average partial-effect SE
        real(dp), allocatable :: ame_ci_lower_count(:),ame_ci_upper_count(:) !! count AME Wald CI
        real(dp), allocatable :: ame_ci_lower_gate(:),ame_ci_upper_gate(:)   !! gate AME Wald CI
        ! v0.43: Total effects when a covariate appears in BOTH designs.
        ! Mapping uses 1-based positions in the fitted count and gate designs.
        integer, allocatable :: joint_count_columns(:) !! count column associated with each shared variable
        integer, allocatable :: joint_gate_columns(:)  !! gate column associated with each shared variable
        real(dp), allocatable :: dmean_dx_joint_count(:,:) !! count contribution to total derivative (n,s)
        real(dp), allocatable :: dmean_dx_joint_gate(:,:)  !! gate contribution to total derivative (n,s)
        real(dp), allocatable :: dmean_dx_joint(:,:)      !! both contributions (n,s)
        real(dp), allocatable :: ame_joint(:)             !! average total effects (s)
        real(dp), allocatable :: se_dmean_dx_joint(:,:)   !! delta-method pointwise SE (n,s)
        real(dp), allocatable :: ci_lower_joint(:,:),ci_upper_joint(:,:) !! pointwise Wald CIs (n,s)
        real(dp), allocatable :: ame_se_joint(:)          !! delta-method AME SE, includes cross covariance (s)
        real(dp), allocatable :: ame_ci_lower_joint(:),ame_ci_upper_joint(:) !! AME Wald CIs (s)
        real(dp) :: confidence_level=0.95_dp             !! two-sided CI coverage
        integer :: df_inference=0                        !! 0: normal; positive: Student t degrees of freedom
        real(dp), allocatable :: grad_ame_count(:,:)     !! Jacobian of count AMEs, (k,p)
        real(dp), allocatable :: grad_ame_gate(:,:)      !! Jacobian of gate AMEs, (q,p)
        real(dp), allocatable :: grad_ame_joint(:,:)     !! Jacobian of shared-variable AMEs, (s,p)
    contains
        procedure :: wild_bootstrap_joint => bootstrap_joint_margins
    end type count_marginal_effects

    type :: count_wild_bootstrap_results
        !! Fast cluster score-multiplier/bootstrap-t approximation, no refitting.
        real(dp), allocatable :: estimate(:)       !! original estimates of requested contrasts
        real(dp), allocatable :: se(:)             !! cluster sandwich SE of contrasts
        real(dp), allocatable :: pvalues(:)        !! centered-null bootstrap p-values
        real(dp), allocatable :: critical_value(:) !! empirical |t*| critical values
        real(dp), allocatable :: ci_lower(:)       !! symmetric linearized bootstrap-t CI
        real(dp), allocatable :: ci_upper(:)       !! symmetric linearized bootstrap-t CI
        real(dp) :: confidence_level=0.95_dp      !! coverage
        integer :: n_groups=0                    !! number of independent clusters
        integer :: n_reps=0                      !! Monte Carlo repetitions
        integer :: status=1                      !! zero means success
        logical :: simultaneous=.false.          !! max-|t*| familywise CI adjustment
        character(len=160) :: message='Not calculated' !! status and error reason
    end type count_wild_bootstrap_results
contains
    pure logical function inflation_link_valid(link) result(ok)
        character(len=*), intent(in) :: link
        ok=link=='logit' .or. link=='probit'
    end function inflation_link_valid

    pure elemental real(dp) function inflation_probability(t,link) result(v)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        if (link=='probit') then
            v=0.5_dp*erfc(-t/sqrt(2.0_dp))
        else if (t>=0.0_dp) then
            v=1.0_dp/(1.0_dp+exp(-t))
        else
            v=exp(t)/(1.0_dp+exp(t))
        end if
    end function inflation_probability

    pure elemental real(dp) function inflation_logcdf(t,link) result(v)
        !! Log of a symmetric CDF; evaluate the lower normal tail without clipping.
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        real(dp) :: term,series,inv2
        integer :: j
        if (link=='logit') then
            v=min(t,0.0_dp)-log1p_safe(exp(-abs(t)))
        else if (t>=0.0_dp) then
            v=log1p_safe(-0.5_dp*erfc(t/sqrt(2.0_dp)))
        else if (t>=-36.0_dp) then
            v=log(0.5_dp*erfc(-t/sqrt(2.0_dp)))
        else
            ! Mills expansion at arguments where erfc can underflow.
            inv2=(1.0_dp/t)**2
            term=1.0_dp
            series=term
            do j=1,10
                term=-term*real(2*j-1,dp)*inv2
                series=series+term
            end do
            v=-0.5_dp*t*t-log(-t)-0.9189385332046727417803297364_dp+log(series)
        end if
    end function inflation_logcdf

    pure elemental real(dp) function inflation_derivative(t,link) result(v)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        if (link=='probit') then
            v=exp(-0.5_dp*t*t-0.9189385332046727417803297364_dp)
        else
            v=inflation_probability(t,link)*inflation_probability(-t,link)
        end if
    end function inflation_derivative

    pure subroutine inflation_terms(t,link,logp,logq,s1,s0,i1,i0,delta)
        !! Complete-data log probabilities, scores and observed information.
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        real(dp), intent(out) :: logp
        real(dp), intent(out) :: logq
        real(dp), intent(out) :: s1
        real(dp), intent(out) :: s0
        real(dp), intent(out) :: i1
        real(dp), intent(out) :: i0
        real(dp), intent(out) :: delta
        real(dp) :: logdensity
        logp=inflation_logcdf(t,link)
        logq=inflation_logcdf(-t,link)
        if (link=='probit') then
            logdensity=-0.5_dp*t*t-0.9189385332046727417803297364_dp
            s1=exp(logdensity-logp)
            s0=-exp(logdensity-logq)
            i1=s1*(t+s1)
            i0=s0*(t+s0)
            delta=s1-s0
        else
            s1=inflation_probability(-t,link)
            s0=-inflation_probability(t,link)
            i1=-s1*s0
            i0=i1
            delta=1.0_dp
        end if
    end subroutine inflation_terms

    pure real(dp) function inflation_start(prob,link) result(t)
        real(dp), intent(in) :: prob
        character(len=*), intent(in) :: link
        if (link=='probit') then
            t=normal_ppf(prob)
        else
            t=log(prob/(1.0_dp-prob))
        end if
    end function inflation_start
    function count_sandwich_covariance(bread,score_obs,cov_type) result(cov)
        !! Robust MLE covariance = B * sum_i(s_i*s_i^T) * B, with B=observed-information inverse.
        !! HC1 is n/(n-p) times HC0, where p includes estimated dispersion parameters.
        real(dp), intent(in) :: bread(:,:)        !! (p,p) inverse observed Hessian on reported parameter scale
        real(dp), intent(in) :: score_obs(:,:)    !! (n,p) individual scores on *reported* scale
        character(len=*), intent(in) :: cov_type !! HC0 or HC1; nonrobust should use bread directly
        real(dp), allocatable :: cov(:,:)        !! (p,p) symmetric robust covariance
        real(dp), allocatable :: weighted(:,:)
        integer :: n,p
        n=size(score_obs,1)
        p=size(bread,1)
        if (n<=p .or. size(bread,2)/=p .or. size(score_obs,2)/=p) &
            error stop 'count sandwich covariance: incompatible dimensions or n<=p'
        if (cov_type/='HC0' .and. cov_type/='HC1') &
            error stop 'count sandwich covariance: cov_type must be HC0 or HC1'
        weighted=matmul(score_obs,bread)
        cov=matmul(transpose(weighted),weighted)
        if (cov_type=='HC1') cov=cov*(real(n,dp)/real(n-p,dp))
        cov=0.5_dp*(cov+transpose(cov))
    end function count_sandwich_covariance


    function count_unique_groups(groups) result(g)
        !! Number of distinct integer cluster IDs (negative/nonconsecutive IDs allowed).
        integer, intent(in) :: groups(:)        !! one cluster ID per observation
        integer :: g                             !! number of distinct groups
        integer, allocatable :: sorted(:)
        integer :: i,n
        n=size(groups)
        g=0
        if (n==0) return
        sorted=groups
        call heap_sort_integers(sorted)
        g=1
        do i=2,n
            if (sorted(i)/=sorted(i-1)) g=g+1
        end do
    end function count_unique_groups

    function count_cluster_covariance(bread,score_obs,groups,cluster_correction,n_groups) result(cov)
        !! One-way cluster sandwich: B * sum_g(S_g*S_g^T) * B, S_g=sum_{i in g}s_i.
        !! Optional CR1 correction: G/(G-1) * (n-1)/(n-p), as in statsmodels cov_cluster.
        !! The bread and scores must both be on the reported parameter scale.
        real(dp), intent(in) :: bread(:,:)      !! (p,p) inverse observed information
        real(dp), intent(in) :: score_obs(:,:)  !! (n,p) individual analytic scores
        integer, intent(in) :: groups(:)        !! (n) arbitrary signed cluster labels
        logical, optional, intent(in) :: cluster_correction !! true (default) => CR1, false => CR0
        integer, optional, intent(out) :: n_groups !! distinct number of clusters
        real(dp), allocatable :: cov(:,:)      !! (p,p) symmetric covariance matrix
        real(dp), allocatable :: grouped(:,:),weighted(:,:)
        integer, allocatable :: sorted(:),labels(:)
        integer :: i,g,n,p,idx,ng
        logical :: corrected
        n=size(score_obs,1)
        p=size(bread,1)
        if (n<=p .or. size(bread,2)/=p .or. size(score_obs,2)/=p .or. size(groups)/=n) &
            error stop 'count cluster covariance: incompatible dimensions or n<=p'
        sorted=groups
        call heap_sort_integers(sorted)
        ng=1
        do i=2,n
            if (sorted(i)/=sorted(i-1)) ng=ng+1
        end do
        if (ng<2) error stop 'count cluster covariance: at least two independent clusters required'
        if (present(n_groups)) n_groups=ng
        allocate(labels(ng),grouped(ng,p))
        labels(1)=sorted(1)
        g=1
        do i=2,n
            if (sorted(i)/=sorted(i-1)) then
                g=g+1
                labels(g)=sorted(i)
            end if
        end do
        grouped=0.0_dp
        do i=1,n
            idx=lookup_sorted_group(labels,groups(i))
            grouped(idx,:)=grouped(idx,:)+score_obs(i,:)
        end do
        weighted=matmul(grouped,bread)
        cov=matmul(transpose(weighted),weighted)
        corrected=.true.
        if (present(cluster_correction)) corrected=cluster_correction
        if (corrected) cov=cov*(real(ng,dp)/real(ng-1,dp))* &
            (real(n-1,dp)/real(n-p,dp))
        cov=0.5_dp*(cov+transpose(cov))
    end function count_cluster_covariance

    function count_unique_pairs(groups,groups2) result(n_pairs)
        !! Count nonempty intersections, with no risk of collisions for signed IDs.
        integer, intent(in) :: groups(:)             !! (n) first clustering dimension
        integer, intent(in) :: groups2(:)            !! (n) second clustering dimension
        integer :: n_pairs                         !! distinct observed (groups,groups2) pairs
        integer, allocatable :: pair_ids(:)
        if (size(groups)/=size(groups2)) error stop 'count unique pairs: dimension mismatch'
        call make_pair_ids(groups,groups2,pair_ids,n_pairs)
    end function count_unique_pairs

    function count_cluster2_covariance(bread,score_obs,groups,groups2,cluster_correction, &
        n_groups,n_groups2,n_intersections) result(cov)
        !! Two-way Cameron-Gelbach-Miller covariance V1 + V2 - V_intersection.
        !! Each term gets its own optional CR1 correction based on its cluster count.
        real(dp), intent(in) :: bread(:,:)          !! (p,p) inverse observed information
        real(dp), intent(in) :: score_obs(:,:)      !! (n,p) analytic observation scores
        integer, intent(in) :: groups(:)            !! (n) first cluster identifiers
        integer, intent(in) :: groups2(:)           !! (n) second cluster identifiers
        logical, optional, intent(in) :: cluster_correction !! true (default): CR1 for each term
        integer, optional, intent(out) :: n_groups  !! number of first-dimension clusters
        integer, optional, intent(out) :: n_groups2 !! number of second-dimension clusters
        integer, optional, intent(out) :: n_intersections !! observed pair intersections
        real(dp), allocatable :: cov(:,:)           !! (p,p) two-way sandwich covariance
        integer, allocatable :: pair_ids(:)
        integer :: g1,g2,gi,n
        n=size(score_obs,1)
        if (size(groups)/=n .or. size(groups2)/=n) &
            error stop 'count two-way covariance: group lengths must equal n'
        g1=count_unique_groups(groups)
        g2=count_unique_groups(groups2)
        if (g1<2 .or. g2<2) &
            error stop 'count two-way covariance: at least two clusters required per dimension'
        call make_pair_ids(groups,groups2,pair_ids,gi)
        cov=count_cluster_covariance(bread,score_obs,groups,cluster_correction) &
           +count_cluster_covariance(bread,score_obs,groups2,cluster_correction) &
           -count_cluster_covariance(bread,score_obs,pair_ids,cluster_correction)
        cov=0.5_dp*(cov+transpose(cov))
        if (present(n_groups)) n_groups=g1
        if (present(n_groups2)) n_groups2=g2
        if (present(n_intersections)) n_intersections=gi
    end function count_cluster2_covariance

    subroutine make_pair_ids(groups,groups2,pair_ids,n_pairs)
        !! Encode *ordinal* cluster labels as int64 keys; then compact to integer IDs.
        !! Ordinal encoding avoids overflow/collisions with arbitrary signed labels.
        integer, intent(in) :: groups(:)       !! first groups (n)
        integer, intent(in) :: groups2(:)      !! second groups (n)
        integer, allocatable, intent(out) :: pair_ids(:) !! contiguous IDs for observed pairs
        integer, intent(out) :: n_pairs         !! count of observed group intersections
        integer, allocatable :: a(:),b(:),label_a(:),label_b(:)
        integer(int64), allocatable :: keys(:),unique_keys(:)
        integer(int64) :: key
        integer :: n,ng_a,ng_b,i,ia,ib
        n=size(groups)
        if (size(groups2)/=n) error stop 'pair IDs: dimension mismatch'
        allocate(pair_ids(n))
        n_pairs=0
        if (n==0) return
        a=groups
        b=groups2
        call heap_sort_integers(a)
        call heap_sort_integers(b)
        ng_a=1
        ng_b=1
        do i=2,n
            if (a(i)/=a(i-1)) ng_a=ng_a+1
            if (b(i)/=b(i-1)) ng_b=ng_b+1
        end do
        allocate(label_a(ng_a),label_b(ng_b),keys(n))
        label_a(1)=a(1)
        label_b(1)=b(1)
        ia=1
        ib=1
        do i=2,n
            if (a(i)/=a(i-1)) then
                ia=ia+1
                label_a(ia)=a(i)
            end if
            if (b(i)/=b(i-1)) then
                ib=ib+1
                label_b(ib)=b(i)
            end if
        end do
        do i=1,n
            ia=lookup_sorted_group(label_a,groups(i))
            ib=lookup_sorted_group(label_b,groups2(i))
            keys(i)=int(ia-1,int64)*int(ng_b,int64)+int(ib,int64)
        end do
        block
            integer(int64), allocatable :: sorted_keys(:)
            sorted_keys=keys
            call heap_sort_int64(sorted_keys)
            n_pairs=1
            do i=2,n
                if (sorted_keys(i)/=sorted_keys(i-1)) n_pairs=n_pairs+1
            end do
            allocate(unique_keys(n_pairs))
            unique_keys(1)=sorted_keys(1)
            ia=1
            do i=2,n
                if (sorted_keys(i)/=sorted_keys(i-1)) then
                    ia=ia+1
                    unique_keys(ia)=sorted_keys(i)
                end if
            end do
        end block
        do i=1,n
            key=keys(i)
            pair_ids(i)=lookup_sorted_int64(unique_keys,key)
        end do
    end subroutine make_pair_ids

    pure integer function lookup_sorted_int64(labels,id) result(found)
        integer(int64), intent(in) :: labels(:) !! sorted pair encoding
        integer(int64), intent(in) :: id        !! target pair key
        integer :: left,right,mid
        left=1
        right=size(labels)
        found=0
        do while(left<=right)
            mid=left+(right-left)/2
            if (labels(mid)==id) then
                found=mid
                return
            else if (labels(mid)<id) then
                left=mid+1
            else
                right=mid-1
            end if
        end do
    end function lookup_sorted_int64

    subroutine heap_sort_int64(values)
        integer(int64), intent(inout) :: values(:) !! ascending sorted values
        integer(int64) :: temp
        integer :: i,n
        n=size(values)
        do i=n/2,1,-1
            call sift_int64_heap(values,i,n)
        end do
        do i=n,2,-1
            temp=values(1)
            values(1)=values(i)
            values(i)=temp
            call sift_int64_heap(values,1,i-1)
        end do
    end subroutine heap_sort_int64

    subroutine sift_int64_heap(values,start,finish)
        integer(int64), intent(inout) :: values(:) !! current heap
        integer, intent(in) :: start                !! heap root
        integer, intent(in) :: finish               !! last node
        integer :: root,child
        integer(int64) :: temp
        root=start
        do while(root<=finish/2)
            child=2*root
            if (child<finish) then
                if (values(child)<values(child+1)) child=child+1
            end if
            if (values(root)>=values(child)) exit
            temp=values(root)
            values(root)=values(child)
            values(child)=temp
            root=child
        end do
    end subroutine sift_int64_heap

    pure integer function lookup_sorted_group(labels,id) result(found)
        integer, intent(in) :: labels(:)      !! ascending, unique labels
        integer, intent(in) :: id             !! desired label, present in labels
        integer :: left,right,mid
        left=1
        right=size(labels)
        found=0
        do while(left<=right)
            mid=left+(right-left)/2
            if (labels(mid)==id) then
                found=mid
                return
            else if (labels(mid)<id) then
                left=mid+1
            else
                right=mid-1
            end if
        end do
    end function lookup_sorted_group

    subroutine heap_sort_integers(values)
        !! O(n log n) sort, avoids allocating an n-by-n grouping mask.
        integer, intent(inout) :: values(:)    !! sorted ascending, in place
        integer :: i,n,tmp
        n=size(values)
        do i=n/2,1,-1
            call sift_integer_heap(values,i,n)
        end do
        do i=n,2,-1
            tmp=values(1)
            values(1)=values(i)
            values(i)=tmp
            call sift_integer_heap(values,1,i-1)
        end do
    end subroutine heap_sort_integers

    subroutine sift_integer_heap(values,start,finish)
        integer, intent(inout) :: values(:)    !! heap being updated
        integer, intent(in) :: start            !! root node, 1 based
        integer, intent(in) :: finish           !! last heap node
        integer :: root,child,tmp
        root=start
        do while(root<=finish/2)
            child=2*root
            if (child<finish) then
                if (values(child)<values(child+1)) child=child+1
            end if
            if (values(root)>=values(child)) exit
            tmp=values(root)
            values(root)=values(child)
            values(child)=tmp
            root=child
        end do
    end subroutine sift_integer_heap

    subroutine add_count_marginal_inference(eff,cov,jac_count,jac_gate,confidence_level, &
        joint_count_columns,joint_gate_columns,df_inference)
        !! Delta method for pointwise marginal effects and their sample averages.
        !! Jacobian indexing: observation, design column, model parameter.
        type(count_marginal_effects), intent(inout) :: eff !! point estimates and standard errors
        real(dp), intent(in) :: cov(:,:)                 !! MLE covariance on *reported* parameter scale
        real(dp), intent(in) :: jac_count(:,:,:)         !! derivatives of count effects (n,k,m)
        real(dp), intent(in) :: jac_gate(:,:,:)          !! derivatives of hurdle/inflation effects (n,q,m)
        real(dp), optional, intent(in) :: confidence_level !! two-sided interval level in (0,1)
        integer, optional, intent(in) :: joint_count_columns(:) !! 1-based positions of shared count variables
        integer, optional, intent(in) :: joint_gate_columns(:) !! 1-based positions of the corresponding gate variables
        integer, optional, intent(in) :: df_inference !! 0: Gaussian Wald, >0: t quantile df (G-1)
        real(dp), allocatable :: grad(:),grad_ame(:)
        real(dp) :: zcrit,level,var
        integer :: n,k,q,m,i,j,s,a,b
        n=size(jac_count,1)
        k=size(jac_count,2)
        q=size(jac_gate,2)
        m=size(cov,1)
        if (size(cov,2)/=m .or. size(jac_count,3)/=m .or. &
            size(jac_gate,1)/=n .or. size(jac_gate,3)/=m) &
            error stop 'count marginal inference: incompatible Jacobian or covariance shapes'
        if (n<1 .or. k<1 .or. q<1) error stop 'count marginal inference: empty design'
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. (level>0.0_dp .and. level<1.0_dp)) &
            error stop 'count marginal inference: confidence_level must be in (0,1)'
        zcrit=normal_ppf(0.5_dp*(1.0_dp+level))
        eff%df_inference=0
        if (present(df_inference)) then
            if (df_inference<0) error stop 'count marginal inference: negative df_inference'
            eff%df_inference=df_inference
            if (df_inference>0) zcrit=t_ppf(0.5_dp*(1.0_dp+level),real(df_inference,dp))
        end if
        eff%confidence_level=level
        allocate(eff%se_dmean_dx_count(n,k),eff%se_dmean_dx_gate(n,q))
        allocate(eff%ci_lower_count(n,k),eff%ci_upper_count(n,k))
        allocate(eff%ci_lower_gate(n,q),eff%ci_upper_gate(n,q))
        allocate(eff%ame_se_count(k),eff%ame_se_gate(q))
        allocate(eff%grad_ame_count(k,m),eff%grad_ame_gate(q,m))
        allocate(eff%ame_ci_lower_count(k),eff%ame_ci_upper_count(k))
        allocate(eff%ame_ci_lower_gate(q),eff%ame_ci_upper_gate(q))
        do j=1,k
            do i=1,n
                grad=jac_count(i,j,:)
                var=dot_product(grad,matmul(cov,grad))
                eff%se_dmean_dx_count(i,j)=sqrt(max(0.0_dp,var))
            end do
            grad_ame=sum(jac_count(:,j,:),dim=1)/real(n,dp)
            eff%grad_ame_count(j,:)=grad_ame
            var=dot_product(grad_ame,matmul(cov,grad_ame))
            eff%ame_se_count(j)=sqrt(max(0.0_dp,var))
        end do
        do j=1,q
            do i=1,n
                grad=jac_gate(i,j,:)
                var=dot_product(grad,matmul(cov,grad))
                eff%se_dmean_dx_gate(i,j)=sqrt(max(0.0_dp,var))
            end do
            grad_ame=sum(jac_gate(:,j,:),dim=1)/real(n,dp)
            eff%grad_ame_gate(j,:)=grad_ame
            var=dot_product(grad_ame,matmul(cov,grad_ame))
            eff%ame_se_gate(j)=sqrt(max(0.0_dp,var))
        end do
        eff%ci_lower_count=eff%dmean_dx_count-zcrit*eff%se_dmean_dx_count
        eff%ci_upper_count=eff%dmean_dx_count+zcrit*eff%se_dmean_dx_count
        eff%ci_lower_gate=eff%dmean_dx_gate-zcrit*eff%se_dmean_dx_gate
        eff%ci_upper_gate=eff%dmean_dx_gate+zcrit*eff%se_dmean_dx_gate
        eff%ame_ci_lower_count=eff%ame_count-zcrit*eff%ame_se_count
        eff%ame_ci_upper_count=eff%ame_count+zcrit*eff%ame_se_count
        eff%ame_ci_lower_gate=eff%ame_gate-zcrit*eff%ame_se_gate
        eff%ame_ci_upper_gate=eff%ame_gate+zcrit*eff%ame_se_gate

        ! The joint gradient is the SUM of the two gradients, evaluated
        ! using the FULL covariance matrix, including off-diagonal blocks:
        ! Var(g_count + g_gate) = Var(g_count) + Var(g_gate)
        !                         + 2 Cov(g_count,g_gate).
        if (present(joint_count_columns) .neqv. present(joint_gate_columns)) &
            error stop 'joint marginal effects: both column maps are required'
        if (.not. present(joint_count_columns)) return
        s=size(joint_count_columns)
        if (s<1 .or. size(joint_gate_columns)/=s) &
            error stop 'joint marginal effects: nonempty, equally-sized column maps required'
        if (any(joint_count_columns<1) .or. any(joint_count_columns>k) .or. &
            any(joint_gate_columns<1) .or. any(joint_gate_columns>q)) &
            error stop 'joint marginal effects: column index outside fitted design'
        do a=1,s
            do b=a+1,s
                if (joint_count_columns(a)==joint_count_columns(b) .or. &
                    joint_gate_columns(a)==joint_gate_columns(b)) &
                    error stop 'joint marginal effects: repeated mapping column'
            end do
        end do
        eff%joint_count_columns=joint_count_columns
        eff%joint_gate_columns=joint_gate_columns
        allocate(eff%dmean_dx_joint_count(n,s),eff%dmean_dx_joint_gate(n,s))
        allocate(eff%dmean_dx_joint(n,s),eff%ame_joint(s))
        allocate(eff%se_dmean_dx_joint(n,s),eff%ame_se_joint(s),eff%grad_ame_joint(s,m))
        allocate(eff%ci_lower_joint(n,s),eff%ci_upper_joint(n,s))
        allocate(eff%ame_ci_lower_joint(s),eff%ame_ci_upper_joint(s))
        do j=1,s
            a=joint_count_columns(j)
            b=joint_gate_columns(j)
            eff%dmean_dx_joint_count(:,j)=eff%dmean_dx_count(:,a)
            eff%dmean_dx_joint_gate(:,j)=eff%dmean_dx_gate(:,b)
            eff%dmean_dx_joint(:,j)=eff%dmean_dx_joint_count(:,j)+eff%dmean_dx_joint_gate(:,j)
            eff%ame_joint(j)=sum(eff%dmean_dx_joint(:,j))/real(n,dp)
            do i=1,n
                grad=jac_count(i,a,:)+jac_gate(i,b,:)
                var=dot_product(grad,matmul(cov,grad))
                eff%se_dmean_dx_joint(i,j)=sqrt(max(0.0_dp,var))
            end do
            grad_ame=(sum(jac_count(:,a,:),dim=1)+sum(jac_gate(:,b,:),dim=1))/real(n,dp)
            eff%grad_ame_joint(j,:)=grad_ame
            var=dot_product(grad_ame,matmul(cov,grad_ame))
            eff%ame_se_joint(j)=sqrt(max(0.0_dp,var))
        end do
        eff%ci_lower_joint=eff%dmean_dx_joint-zcrit*eff%se_dmean_dx_joint
        eff%ci_upper_joint=eff%dmean_dx_joint+zcrit*eff%se_dmean_dx_joint
        eff%ame_ci_lower_joint=eff%ame_joint-zcrit*eff%ame_se_joint
        eff%ame_ci_upper_joint=eff%ame_joint+zcrit*eff%ame_se_joint
    end subroutine add_count_marginal_inference
    function bootstrap_joint_margins(self,bread,score_obs,groups,n_reps,seed,confidence_level, &
            cluster_correction,simultaneous) result(boot)
        !! Linearized wild-cluster inference for joint AMEs from joint_marginal_effects.
        class(count_marginal_effects), intent(in) :: self !! marginal effects including stored AME gradients
        real(dp), intent(in) :: bread(:,:)     !! nonrobust covariance from the fit
        real(dp), intent(in) :: score_obs(:,:) !! analytic observation scores (n,p)
        integer, intent(in) :: groups(:)       !! (n) first and only bootstrap cluster dimension
        integer, optional, intent(in) :: n_reps !! default 999
        integer, optional, intent(in) :: seed   !! positive Park-Miller RNG seed
        real(dp), optional, intent(in) :: confidence_level !! 0 to 1; default self's confidence level
        logical, optional, intent(in) :: cluster_correction !! CR1 scaling default true
        logical, optional, intent(in) :: simultaneous !! max-|t*| intervals default false
        type(count_wild_bootstrap_results) :: boot !! bootstrap results
        real(dp) :: level
        if (.not. allocated(self%grad_ame_joint)) then
            boot%message='Joint effects and gradients unavailable; request joint marginal effects first'
            return
        end if
        level=self%confidence_level
        if (present(confidence_level)) level=confidence_level
        boot=count_wild_cluster_bootstrap(self%ame_joint,self%grad_ame_joint,bread,score_obs,groups, &
            n_reps=n_reps,seed=seed,confidence_level=level,cluster_correction=cluster_correction, &
            simultaneous=simultaneous)
    end function bootstrap_joint_margins

    function count_wild_cluster_bootstrap(estimate,gradient,bread,score_obs,groups, &
        n_reps,seed,confidence_level,cluster_correction,simultaneous,null_value) result(boot)
        !! Rademacher cluster score-multiplier bootstrap, first-order influence approximation.
        !! Does not simulate responses, impose the null on the fitted model, or refit MLE.
        !! Simultaneous intervals use a max-|t*| critical value over the supplied contrasts.
        real(dp), intent(in) :: estimate(:)       !! (r) fitted coefficients/effects/contrasts
        real(dp), intent(in) :: gradient(:,:)     !! (r,p) d(estimate)/d(theta) on reported scale
        real(dp), intent(in) :: bread(:,:)        !! (p,p) fitted inverse information
        real(dp), intent(in) :: score_obs(:,:)    !! (n,p) analytic observation scores
        integer, intent(in) :: groups(:)          !! (n) independent clusters
        integer, optional, intent(in) :: n_reps   !! iterations default 999; minimum 19
        integer, optional, intent(in) :: seed     !! integer in [1,2147483646], default 20261114
        real(dp), optional, intent(in) :: confidence_level !! two-sided confidence, default .95
        logical, optional, intent(in) :: cluster_correction !! CR1 default true
        logical, optional, intent(in) :: simultaneous !! max-t bands for all contrasts
        real(dp), optional, intent(in) :: null_value(:) !! (r) null values, default zero
        type(count_wild_bootstrap_results) :: boot !! SE, p values, symmetric bootstrap-t CI
        integer, allocatable :: sorted(:),labels(:)
        real(dp), allocatable :: grouped(:,:),influences(:,:),boot_abs_t(:,:), &
            observed_t(:),max_t(:),weights(:),t_boot(:),null(:),sort_column(:)
        real(dp) :: mult,level,q
        integer :: n,p,r,g,i,j,b,idx,ng,iterations,prng,nhits,slot
        logical :: corrected,simul
        n=size(score_obs,1)
        p=size(bread,1)
        r=size(estimate)
        if (n<=p .or. size(groups)/=n .or. size(bread,2)/=p .or. &
            size(score_obs,2)/=p .or. size(gradient,1)/=r .or. size(gradient,2)/=p .or. r<1) then
            boot%message='wild bootstrap: incompatible dimensions or n<=p'
            return
        end if
        if (present(null_value)) then
            if (size(null_value)/=r) then
                boot%message='wild bootstrap: null_value must match estimate length'
                return
            end if
        end if
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. (level>0.0_dp .and. level<1.0_dp)) then
            boot%message='wild bootstrap: confidence_level must be in (0,1)'
            return
        end if
        iterations=999
        if (present(n_reps)) iterations=n_reps
        if (iterations<19) then
            boot%message='wild bootstrap: n_reps must be at least 19'
            return
        end if
        prng=20261114
        if (present(seed)) prng=seed
        if (prng<1 .or. prng>=2147483647) then
            boot%message='wild bootstrap: seed must be in [1,2147483646]'
            return
        end if
        ng=count_unique_groups(groups)
        if (ng<2) then
            boot%message='wild bootstrap: at least two independent clusters required'
            return
        end if
        corrected=.true.
        if (present(cluster_correction)) corrected=cluster_correction
        simul=.false.
        if (present(simultaneous)) simul=simultaneous
        mult=1.0_dp
        if (corrected) mult=(real(ng,dp)/real(ng-1,dp))*(real(n-1,dp)/real(n-p,dp))
        sorted=groups
        call heap_sort_integers(sorted)
        allocate(labels(ng),grouped(ng,p),weights(ng))
        g=1
        labels(1)=sorted(1)
        do i=2,n
            if (sorted(i)/=sorted(i-1)) then
                g=g+1
                labels(g)=sorted(i)
            end if
        end do
        grouped=0.0_dp
        do i=1,n
            idx=lookup_sorted_group(labels,groups(i))
            grouped(idx,:)=grouped(idx,:)+score_obs(i,:)
        end do
        influences=matmul(matmul(grouped,bread),transpose(gradient)) ! (G,r) linearized contrasts
        boot%estimate=estimate
        boot%se=sqrt(mult*sum(influences*influences,dim=1))
        if (any(boot%se<=tiny(1.0_dp))) then
            boot%message='wild bootstrap: zero cluster variance in at least one contrast'
            return
        end if
        null=0.0_dp*estimate
        if (present(null_value)) null=null_value
        observed_t=abs((estimate-null)/boot%se)
        allocate(boot_abs_t(iterations,r),t_boot(r),max_t(iterations),sort_column(iterations))
        do b=1,iterations
            do g=1,ng
                call park_miller_next(prng,q)
                weights(g)=merge(-1.0_dp,1.0_dp,q<0.5_dp)
            end do
            t_boot=sqrt(mult)*matmul(weights,influences)/boot%se
            boot_abs_t(b,:)=abs(t_boot)
            max_t(b)=maxval(abs(t_boot))
        end do
        allocate(boot%critical_value(r),boot%pvalues(r),boot%ci_lower(r),boot%ci_upper(r))
        do j=1,r
            if (simul) then
                sort_column=max_t
            else
                sort_column=boot_abs_t(:,j)
            end if
            nhits=count(sort_column>=observed_t(j))
            boot%pvalues(j)=real(1+nhits,dp)/real(iterations+1,dp)
            call heap_sort_reals(sort_column)
            slot=max(1,min(iterations,ceiling(level*real(iterations+1,dp))))
            boot%critical_value(j)=sort_column(slot)
            boot%ci_lower(j)=estimate(j)-boot%critical_value(j)*boot%se(j)
            boot%ci_upper(j)=estimate(j)+boot%critical_value(j)*boot%se(j)
        end do
        boot%confidence_level=level
        boot%n_groups=ng
        boot%n_reps=iterations
        boot%simultaneous=simul
        boot%status=0
        boot%message='OK (first-order wild-score multiplier; no null-constrained refits)'
    end function count_wild_cluster_bootstrap

    subroutine park_miller_next(state,value)
        !! Schrage form of Park-Miller 16807 LCG; no overflowing integer multiplication.
        integer, intent(inout) :: state         !! integer PRNG state, [1,2147483646]
        real(dp), intent(out) :: value         !! uniform (0,1) sample
        integer :: hi,lo,test
        hi=state/127773
        lo=mod(state,127773)
        test=16807*lo-2836*hi
        if (test<=0) test=test+2147483647
        state=test
        value=real(state,dp)/2147483647.0_dp
    end subroutine park_miller_next

    subroutine heap_sort_reals(values)
        real(dp), intent(inout) :: values(:) !! ascending ordered array
        real(dp) :: temp
        integer :: n,i
        n=size(values)
        do i=n/2,1,-1
            call sift_real_heap(values,i,n)
        end do
        do i=n,2,-1
            temp=values(1)
            values(1)=values(i)
            values(i)=temp
            call sift_real_heap(values,1,i-1)
        end do
    end subroutine heap_sort_reals

    subroutine sift_real_heap(values,start,finish)
        real(dp), intent(inout) :: values(:) !! real heap
        integer, intent(in) :: start         !! root
        integer, intent(in) :: finish        !! last index
        real(dp) :: temp
        integer :: root,child
        root=start
        do while(root<=finish/2)
            child=2*root
            if (child<finish) then
                if (values(child)<values(child+1)) child=child+1
            end if
            if (values(root)>=values(child)) exit
            temp=values(root)
            values(root)=values(child)
            values(child)=temp
            root=child
        end do
    end subroutine sift_real_heap
end module statsmodels_count_margins
