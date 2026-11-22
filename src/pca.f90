! SPDX-License-Identifier: MIT
! Selected PCA algorithms from statsmodels.multivariate.pca.PCA.
! Column/series weights (not observation weights), missing-data deletion and
! iterative low-rank EM imputation, two-step GLS, and PCA diagnostics.
module statsmodels_pca
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: pca_fit, pca_results

    type :: pca_results
        real(dp), allocatable :: means(:)            !! retained variable means (p)
        real(dp), allocatable :: scales(:)           !! population standard deviations (p)
        real(dp), allocatable :: weights(:)          !! normalized per-variable series weights (p)
        real(dp), allocatable :: eigenvalues(:)      !! eigenvalues of X'X, descending (k)
        real(dp), allocatable :: all_eigenvalues(:)  !! complete spectrum of X'X, descending (p)
        real(dp), allocatable :: eigenvectors(:,:)   !! columns are unit eigenvectors (p,k)
        real(dp), allocatable :: loadings(:,:)       !! reconstruction loadings (p,k)
        real(dp), allocatable :: factors(:,:)        !! scores, n-by-k; unit-norm if normalized
        real(dp), allocatable :: scores(:,:)         !! alias by value for factors
        real(dp), allocatable :: coeff(:,:)          !! reconstruction coefficients (k,p)
        real(dp), allocatable :: transformed_data(:,:) !! adjusted, transformed and weighted data (n,p)
        real(dp), allocatable :: adjusted_data(:,:)  !! retained raw observations; imputed if fill-em
        real(dp), allocatable :: projection(:,:)     !! rank-k reconstruction in original units (n,p)
        real(dp), allocatable :: explained_variance_ratio(:)   !! normalized eigenvalues (k)
        real(dp), allocatable :: cumulative_variance_ratio(:) !! cumulative explained variance (k)
        real(dp), allocatable :: rsquare(:)          !! variance explained for 0..k factors
        real(dp), allocatable :: ic(:,:)             !! statsmodels Bai-Ng information criteria (0:k, 1:3)
        integer, allocatable :: rows(:)              !! original retained row indices (1-based)
        integer, allocatable :: cols(:)              !! original retained column indices (1-based)
        integer :: nobs=0                           !! retained observations
        integer :: nvars=0                          !! retained variables
        integer :: ncomp=0                          !! extracted components
        integer :: n_imputed=0                      !! number of filled missing entries
        integer :: em_iterations=0                  !! number of EM iterations
        integer :: status=1                         !! 0 success; 1 invalid input; 2 EM nonconvergence
        logical :: converged=.false.                !! converged EM or missing=none/deletion
        logical :: standardize=.true.               !! standardized data first
        logical :: demean=.true.                    !! demean data first
        logical :: normalize=.true.                 !! unit length score vectors
        real(dp) :: tss=0.0_dp                     !! unweighted squared norm of transformed variables
        character(len=12) :: missing='none'         !! none/drop-row/drop-col/drop-min/fill-em
        character(len=12) :: method='eig'           !! symmetric eigenvalue decomposition
        character(len=200) :: message='Not fitted'  !! status explanation
    contains
        procedure :: project => pca_project
        procedure :: transform => pca_transform
    end type pca_results
contains
    function pca_fit(data,ncomp,standardize,demean,normalize,weights,missing,tol_em,max_em_iter,gls,method) result(res)
        !! Perform principal components analysis, with statsmodels column weighting.
        real(dp), intent(in) :: data(:,:)               !! raw observations (n,p), possibly with quiet NaNs
        integer, intent(in), optional :: ncomp          !! requested components; default min(n,p)
        logical, intent(in), optional :: standardize   !! scale to unit population variance (default true)
        logical, intent(in), optional :: demean        !! subtract means (default true, implied by standardize)
        logical, intent(in), optional :: normalize     !! scores with unit inner product (default true)
        real(dp), intent(in), optional :: weights(:)   !! positive per-variable series weights, length p
        character(len=*), intent(in), optional :: missing !! none/drop-row/drop-col/drop-min/fill-em
        real(dp), intent(in), optional :: tol_em        !! relative EM tolerance, default 5e-8
        integer, intent(in), optional :: max_em_iter    !! max EM steps, default 100
        logical, intent(in), optional :: gls           !! two-step GLS variable reweighting (default false)
        character(len=*), intent(in), optional :: method !! only 'eig' supported in this release
        type(pca_results) :: res
        logical, allocatable :: row_ok(:),col_ok(:),observed(:,:)
        real(dp), allocatable :: initial_weights(:),raw(:,:),scaled(:,:),projection(:,:), &
            previous(:,:),mu(:),sigma(:),residual(:,:)
        integer :: n,p,i,j,nrow,ncol,iter,cap,requested
        real(dp) :: threshold,delta,den,wi
        logical :: ok,do_gls
        character(len=12) :: strategy,algorithm
        n=size(data,1); p=size(data,2)
        if (n<2 .or. p<1) then
            res%message='PCA requires at least two observations and one variable'
            return
        end if
        strategy='none'
        if (present(missing)) strategy=lowercase(trim(adjustl(missing)))
        algorithm='eig'
        if (present(method)) algorithm=lowercase(trim(adjustl(method)))
        res%missing=strategy
        res%method=algorithm
        if (algorithm/='eig') then
            res%message='Only method=eig is implemented (not svd or nipals)'
            return
        end if
        if (strategy/='none' .and. strategy/='drop-row' .and. strategy/='drop-col' .and. &
            strategy/='drop-min' .and. strategy/='fill-em') then
            res%message='Unknown missing-data method'
            return
        end if
        ! ieee_is_finite is false for infinities as well as NaNs.
        if (any(.not.ieee_is_finite(data) .and. .not.ieee_is_nan(data))) then
            res%message='Infinite values are not supported'
            return
        end if
        if (strategy=='none' .and. any(ieee_is_nan(data))) then
            res%message='Use a missing-data method for observations containing NaN'
            return
        end if
        res%standardize=.true.
        res%demean=.true.
        res%normalize=.true.
        if (present(standardize)) res%standardize=standardize
        if (present(demean)) res%demean=demean
        if (present(normalize)) res%normalize=normalize
        if (res%standardize) res%demean=.true.
        do_gls=.false.
        if (present(gls)) do_gls=gls
        allocate(initial_weights(p))
        initial_weights=1.0_dp
        if (present(weights)) then
            if (size(weights)/=p) then
                res%message='weights must have one value for every original data column'
                return
            end if
            if (.not.all(ieee_is_finite(weights))) then
                res%message='weights must be finite and strictly positive'
                return
            end if
            if (any(weights<=0.0_dp)) then
                res%message='weights must be finite and strictly positive'
                return
            end if
            initial_weights=weights/sqrt(sum(weights**2)/real(p,dp))
        end if
        allocate(row_ok(n),col_ok(p))
        row_ok=.true.; col_ok=.true.
        if (strategy=='drop-row' .or. strategy=='drop-min') then
            do i=1,n
                row_ok(i)=all(ieee_is_finite(data(i,:)))
            end do
        end if
        if (strategy=='drop-col' .or. strategy=='drop-min') then
            do j=1,p
                col_ok(j)=all(ieee_is_finite(data(:,j)))
            end do
        end if
        if (strategy=='drop-min') then
            nrow=count(row_ok); ncol=count(col_ok)
            if (nrow*p>ncol*n) then
                col_ok=.true.
            else
                row_ok=.true.
            end if
        else if (strategy=='drop-row') then
            col_ok=.true.
        else if (strategy=='drop-col') then
            row_ok=.true.
        end if
        res%rows=pack([(i,i=1,n)],row_ok)
        res%cols=pack([(j,j=1,p)],col_ok)
        nrow=size(res%rows); ncol=size(res%cols)
        if (nrow<2 .or. ncol<1) then
            res%message='Missing-data removal leaves insufficient observations or variables'
            return
        end if
        requested=min(nrow,ncol)
        if (present(ncomp)) requested=ncomp
        if (requested<1 .or. requested>min(nrow,ncol)) then
            res%message='ncomp must be between 1 and min(retained rows,retained columns)'
            return
        end if
        if (do_gls .and. requested>=ncol) then
            res%message='GLS requires fewer components than retained variables'
            return
        end if
        res%nobs=nrow; res%nvars=ncol; res%ncomp=requested
        allocate(raw(nrow,ncol),observed(nrow,ncol),res%weights(ncol))
        do j=1,ncol
            raw(:,j)=data(res%rows,res%cols(j))
        end do
        observed=.not.ieee_is_nan(raw)
        res%weights=initial_weights(res%cols)
        ! Match statsmodels: column deletion retains the corresponding subset
        ! of the originally normalized series weights without renormalization.
        cap=100
        if (present(max_em_iter)) cap=max_em_iter
        threshold=5.0e-8_dp
        if (present(tol_em)) threshold=tol_em
        if (cap<1 .or. threshold<=0.0_dp .or. .not.ieee_is_finite(threshold)) then
            res%message='Invalid EM iteration cap or tolerance'
            return
        end if
        if (strategy=='fill-em' .and. any(.not.observed)) then
            ! Match statsmodels preconditions: each row and column must contain
            ! at least k nonmissing observations for a k-factor EM reconstruction.
            do i=1,nrow
                if (count(observed(i,:))<requested) then
                    res%message='Each row must have at least ncomp observed variables for fill-em'
                    return
                end if
            end do
            do j=1,ncol
                if (count(observed(:,j))<requested) then
                    res%message='Each column must have at least ncomp observed rows for fill-em'
                    return
                end if
            end do
            call column_stats(raw,observed,mu,sigma,ok,require_nonzero=res%standardize)
            if (.not.ok) then
                res%message='Cannot standardize observed data with zero variance'
                return
            end if
            allocate(scaled(nrow,ncol),previous(nrow,ncol))
            do j=1,ncol
                do i=1,nrow
                    if (observed(i,j)) then
                        scaled(i,j)=preprocess_value(raw(i,j),mu(j),sigma(j), &
                            res%weights(j),res%standardize,res%demean)
                    else
                        scaled(i,j)=preprocess_value(mu(j),mu(j),sigma(j), &
                            res%weights(j),res%standardize,res%demean)
                    end if
                end do
            end do
            res%n_imputed=count(.not.observed)
            res%converged=.false.
            do iter=1,cap
                previous=scaled
                call rank_projection(scaled,requested,projection,ok)
                if (.not.ok) then
                    res%message='Symmetric eigensolver failed during missing-data EM'
                    return
                end if
                where (.not.observed) scaled=projection
                delta=sqrt(sum(pack((scaled-previous)**2,.not.observed)))
                den=sqrt(sum(pack(scaled**2,.not.observed)))
                res%em_iterations=iter
                if (delta/max(den,1.0e-15_dp)<=threshold) then
                    res%converged=.true.
                    exit
                end if
            end do
            ! Reconstruct missing observations in original units and re-standardize.
            do j=1,ncol
                do i=1,nrow
                    if (.not.observed(i,j)) raw(i,j)=undo_preprocess( &
                        scaled(i,j),mu(j),sigma(j),res%weights(j),res%standardize,res%demean)
                end do
            end do
            if (.not.res%converged) then
                res%status=2
                res%message='Missing-data EM did not converge within max_em_iter'
                return
            end if
        else
            res%converged=.true.
        end if
        res%adjusted_data=raw
        observed=.true.
        call column_stats(raw,observed,res%means,res%scales,ok,require_nonzero=res%standardize)
        if (.not.ok) then
            res%message='A variable has zero variance and cannot be standardized'
            return
        end if
        call transform_training(raw,res%means,res%scales,res%weights,res%standardize,res%demean,scaled)
        call fit_eigensystem(res,scaled,ok)
        if (.not.ok) then
            res%message='PCA eigendecomposition failed'
            return
        end if
        if (do_gls) then
            projection=res%project(transform=.false.,unweight=.true.)
            residual=scaled-projection
            do j=1,ncol
                wi=sum(residual(:,j)**2)/real(nrow,dp)
                if (wi<=1.0e-15_dp) then
                    res%message='GLS variance estimate too small for a variable'
                    res%status=1
                    return
                end if
                res%weights(j)=1.0_dp/wi
            end do
            res%weights=res%weights/sqrt(sum(res%weights**2)/real(ncol,dp))
            call transform_training(raw,res%means,res%scales,res%weights,res%standardize,res%demean,scaled)
            call fit_eigensystem(res,scaled,ok)
            if (.not.ok) then
                res%message='GLS PCA eigendecomposition failed'
                return
            end if
        end if
        res%status=0
        res%message='OK'
    end function pca_fit

    subroutine column_stats(x,observed,mu,sigma,ok,require_nonzero)
        !! Observed-data column mean and population standard deviation (ddof=0).
        real(dp), intent(in) :: x(:,:)               !! observations (n,p)
        logical, intent(in) :: observed(:,:)        !! finite values are true (n,p)
        real(dp), allocatable, intent(out) :: mu(:)   !! column mean (p)
        real(dp), allocatable, intent(out) :: sigma(:) !! column standard deviation (p)
        logical, intent(out) :: ok                    !! true for supported finite variances
        logical, intent(in), optional :: require_nonzero !! reject constants if standardizing
        integer :: p,j,nvalid
        logical :: require_scale
        p=size(x,2)
        allocate(mu(p),sigma(p))
        require_scale=.true.
        if (present(require_nonzero)) require_scale=require_nonzero
        ok=.false.
        do j=1,p
            nvalid=count(observed(:,j))
            if (nvalid<2) return
            mu(j)=sum(pack(x(:,j),observed(:,j)))/real(nvalid,dp)
            sigma(j)=sqrt(sum((pack(x(:,j),observed(:,j))-mu(j))**2)/real(nvalid,dp))
            if (.not.ieee_is_finite(sigma(j))) return
            if (require_scale .and. sigma(j)<=1.0e-12_dp) return
        end do
        ok=.true.
    end subroutine column_stats

    pure real(dp) function preprocess_value(x,mu,sigma,w,standardize,demean) result(y)
        real(dp), intent(in) :: x                   !! original observed value
        real(dp), intent(in) :: mu                  !! column mean
        real(dp), intent(in) :: sigma               !! population standard deviation
        real(dp), intent(in) :: w                   !! normalized variable weight
        logical, intent(in) :: standardize          !! divide by sigma
        logical, intent(in) :: demean               !! subtract mu
        y=x
        if (standardize) then
            y=(x-mu)/sigma
        else if (demean) then
            y=x-mu
        end if
        y=y/sqrt(w)
    end function preprocess_value

    pure real(dp) function undo_preprocess(x,mu,sigma,w,standardize,demean) result(y)
        real(dp), intent(in) :: x                   !! transformed value
        real(dp), intent(in) :: mu                  !! mean before transformation
        real(dp), intent(in) :: sigma               !! scale before transformation
        real(dp), intent(in) :: w                   !! normalized series weight
        logical, intent(in) :: standardize          !! standardized preprocessing used
        logical, intent(in) :: demean               !! mean subtraction used
        y=x*sqrt(w)
        if (standardize) y=y*sigma
        if (standardize .or. demean) y=y+mu
    end function undo_preprocess

    subroutine transform_training(raw,mu,sigma,w,standardize,demean,transformed)
        real(dp), intent(in) :: raw(:,:)             !! full retained observations (n,p)
        real(dp), intent(in) :: mu(:)                !! means (p)
        real(dp), intent(in) :: sigma(:)             !! population standard deviations (p)
        real(dp), intent(in) :: w(:)                 !! variable weights (p)
        logical, intent(in) :: standardize           !! scale to unit standard deviation
        logical, intent(in) :: demean                !! subtract mean
        real(dp), allocatable, intent(out) :: transformed(:,:) !! transformed values (n,p)
        integer :: i,j
        allocate(transformed(size(raw,1),size(raw,2)))
        do j=1,size(raw,2)
            do i=1,size(raw,1)
                transformed(i,j)=preprocess_value(raw(i,j),mu(j),sigma(j),w(j),standardize,demean)
            end do
        end do
    end subroutine transform_training

    subroutine fit_eigensystem(res,x,ok)
        type(pca_results), intent(inout) :: res       !! fitted PCA object
        real(dp), intent(in) :: x(:,:)              !! transformed observations (n,p)
        logical, intent(out) :: ok                   !! eigensolver status
        real(dp), allocatable :: eig(:),vec(:,:),recon(:,:)
        real(dp) :: cumul,s,penalty(3),r,min_dim,sump
        integer :: j,k,n,p,i,npositive
        n=size(x,1); p=size(x,2); k=res%ncomp
        call eigen_symmetric(matmul(transpose(x),x),eig,vec,ok)
        if (.not.ok) return
        ! A centered n-by-p matrix has rank at most n-1. As in Python
        ! statsmodels, truncate requests exceeding its numerical rank.
        npositive=count(eig>64.0_dp*epsilon(1.0_dp)*real(max(n,p),dp)*maxval(abs(eig)))
        if (npositive<1) then
            ok=.false.
            return
        end if
        k=min(k,npositive)
        res%ncomp=k
        res%transformed_data=x
        res%all_eigenvalues=max(eig,0.0_dp)
        res%eigenvalues=eig(1:k)
        res%eigenvectors=vec(:,1:k)
        res%loadings=vec(:,1:k)
        res%factors=matmul(x,vec(:,1:k))
        if (res%normalize) then
            do j=1,k
                res%loadings(:,j)=res%loadings(:,j)*sqrt(res%eigenvalues(j))
                res%factors(:,j)=res%factors(:,j)/sqrt(res%eigenvalues(j))
            end do
        end if
        res%scores=res%factors
        res%coeff=transpose(res%loadings)
        res%projection=res%project()
        if (allocated(res%explained_variance_ratio)) deallocate(res%explained_variance_ratio)
        if (allocated(res%cumulative_variance_ratio)) deallocate(res%cumulative_variance_ratio)
        allocate(res%explained_variance_ratio(k),res%cumulative_variance_ratio(k))
        sump=sum(res%all_eigenvalues)
        cumul=0.0_dp
        do j=1,k
            res%explained_variance_ratio(j)=res%eigenvalues(j)/sump
            cumul=cumul+res%explained_variance_ratio(j)
            res%cumulative_variance_ratio(j)=cumul
        end do
        ! statsmodels rsquare and IC definitions: sum of unweighted squared
        ! transformed variables for TSS, and squared weighted projections for ESS.
        res%tss=0.0_dp
        do j=1,p
            res%tss=res%tss+sum(x(:,j)**2)*res%weights(j)
        end do
        if (allocated(res%rsquare)) deallocate(res%rsquare)
        if (allocated(res%ic)) deallocate(res%ic)
        allocate(res%rsquare(0:k),res%ic(0:k,3))
        r=real(n+p,dp)/real(n*p,dp)
        min_dim=real(min(n,p),dp)
        penalty=[r*log(1.0_dp/r),r*log(min_dim),log(min_dim)/min_dim]
        res%rsquare(0)=0.0_dp
        do i=0,k
            s=0.0_dp
            if (i>0) then
                recon=matmul(res%factors(:,1:i),res%coeff(1:i,:))
                s=sum(recon**2)
            end if
            if (res%tss>0.0_dp) res%rsquare(i)=s/res%tss
            ! residual error SS in statsmodels is TSS - ||projected||^2.
            if (res%tss-s<=tiny(1.0_dp)) then
                res%ic(i,:)=huge(1.0_dp)
            else
                res%ic(i,:)=log(res%tss-s)+real(i,dp)*penalty
            end if
        end do
    end subroutine fit_eigensystem

    function pca_project(res,ncomp,transform,unweight) result(pred)
        class(pca_results), intent(in) :: res        !! fitted model
        integer, intent(in), optional :: ncomp       !! components to use, 0..k
        logical, intent(in), optional :: transform  !! return original units (default true)
        logical, intent(in), optional :: unweight   !! undo series weights (default true)
        real(dp), allocatable :: pred(:,:)           !! fitted observations (n,p)
        integer :: j,q
        logical :: do_transform,do_unweight
        q=res%ncomp
        if (present(ncomp)) q=ncomp
        if (q<0 .or. q>res%ncomp .or. .not.allocated(res%factors)) then
            allocate(pred(0,0))
            return
        end if
        do_transform=.true.; do_unweight=.true.
        if (present(transform)) do_transform=transform
        if (present(unweight)) do_unweight=unweight
        allocate(pred(res%nobs,res%nvars))
        pred=0.0_dp
        if (q>0) pred=matmul(res%factors(:,1:q),res%coeff(1:q,:))
        if (do_transform .or. do_unweight) then
            do j=1,res%nvars
                pred(:,j)=pred(:,j)*sqrt(res%weights(j))
                if (do_transform) then
                    if (res%standardize) pred(:,j)=pred(:,j)*res%scales(j)
                    if (res%standardize .or. res%demean) pred(:,j)=pred(:,j)+res%means(j)
                end if
            end do
        end if
    end function pca_project

    function pca_transform(res,new_data) result(scores)
        !! Project new complete observations into fitted component coordinates.
        class(pca_results), intent(in) :: res        !! fitted PCA
        real(dp), intent(in) :: new_data(:,:)        !! observations in original column order (n_new,p_orig)
        real(dp), allocatable :: scores(:,:)         !! factor coordinates (n_new,k)
        real(dp), allocatable :: x(:,:)
        integer :: i,j,n
        allocate(scores(0,0))
        if (res%status/=0 .or. .not.allocated(res%cols)) return
        if (size(new_data,2)<maxval(res%cols)) return
        do j=1,res%nvars
            if (.not.all(ieee_is_finite(new_data(:,res%cols(j))))) return
        end do
        n=size(new_data,1)
        allocate(x(n,res%nvars))
        do j=1,res%nvars
            do i=1,n
                x(i,j)=preprocess_value(new_data(i,res%cols(j)),res%means(j),res%scales(j), &
                    res%weights(j),res%standardize,res%demean)
            end do
        end do
        deallocate(scores)
        scores=matmul(x,res%eigenvectors)
        if (res%normalize) then
            do j=1,res%ncomp
                scores(:,j)=scores(:,j)/sqrt(res%eigenvalues(j))
            end do
        end if
    end function pca_transform

    subroutine rank_projection(x,k,projection,ok)
        !! Rank-k projection used inside EM imputation.
        real(dp), intent(in) :: x(:,:)               !! filled transformed observations
        integer, intent(in) :: k                     !! retained components
        real(dp), allocatable, intent(out) :: projection(:,:) !! rank-k reconstruction
        logical, intent(out) :: ok                    !! eigensolver result
        real(dp), allocatable :: eigen(:),vec(:,:)
        call eigen_symmetric(matmul(transpose(x),x),eigen,vec,ok)
        if (.not.ok) return
        projection=matmul(matmul(x,vec(:,1:k)),transpose(vec(:,1:k)))
    end subroutine rank_projection

    pure function lowercase(s) result(out)
        character(len=*), intent(in) :: s           !! arbitrary ASCII input
        character(len=len(s)) :: out                !! ASCII lowercase
        integer :: i,c
        out=s
        do i=1,len(s)
            c=iachar(s(i:i))
            if (c>=65 .and. c<=90) out(i:i)=achar(c+32)
        end do
    end function lowercase

    pure function eye(n) result(a)
        integer, intent(in) :: n                     !! matrix dimension
        real(dp) :: a(n,n)
        integer :: i
        a=0.0_dp
        do i=1,n
            a(i,i)=1.0_dp
        end do
    end function eye

    subroutine eigen_symmetric(a,eval,evec,ok)
        !! Jacobi eigensolver for symmetric p-by-p matrices; descending ordering.
        real(dp), intent(in) :: a(:,:)               !! symmetric matrix (p,p)
        real(dp), allocatable, intent(out) :: eval(:) !! sorted eigenvalues (p)
        real(dp), allocatable, intent(out) :: evec(:,:) !! sorted eigenvectors (p,p)
        logical, intent(out) :: ok                    !! convergence
        real(dp), allocatable :: b(:,:),tmp(:)
        real(dp) :: off,app,aqq,apq,tau,t,c,s,z,ev
        integer :: n,i,j,k,u,v,it,ix
        n=size(a,1)
        allocate(eval(n),evec(n,n),tmp(n))
        b=a
        evec=eye(n)
        ok=.false.
        if (n==1) then
            eval(1)=a(1,1)
            ok=.true.
            return
        end if
        do it=1,100*n*n
            off=0.0_dp; u=1; v=2
            do j=2,n
                do i=1,j-1
                    if (abs(b(i,j))>off) then
                        off=abs(b(i,j)); u=i; v=j
                    end if
                end do
            end do
            if (off<=1.0e-13_dp*max(tiny(1.0_dp),maxval(abs(b)))) then
                ok=.true.
                exit
            end if
            app=b(u,u); aqq=b(v,v); apq=b(u,v)
            tau=(aqq-app)/(2.0_dp*apq)
            t=sign(1.0_dp,tau)/(abs(tau)+sqrt(1.0_dp+tau*tau))
            c=1.0_dp/sqrt(1.0_dp+t*t); s=t*c
            b(u,u)=app-t*apq; b(v,v)=aqq+t*apq
            b(u,v)=0.0_dp; b(v,u)=0.0_dp
            do k=1,n
                if (k/=u .and. k/=v) then
                    z=b(k,u); b(k,u)=c*z-s*b(k,v); b(k,v)=s*z+c*b(k,v)
                    b(u,k)=b(k,u); b(v,k)=b(k,v)
                end if
                z=evec(k,u)
                evec(k,u)=c*z-s*evec(k,v)
                evec(k,v)=s*z+c*evec(k,v)
            end do
        end do
        if (.not.ok) return
        do i=1,n
            eval(i)=b(i,i)
        end do
        do i=1,n-1
            ix=maxloc(eval(i:n),dim=1)+i-1
            if (ix/=i) then
                ev=eval(i); eval(i)=eval(ix); eval(ix)=ev
                tmp=evec(:,i); evec(:,i)=evec(:,ix); evec(:,ix)=tmp
            end if
        end do
        do i=1,n
            ix=maxloc(abs(evec(:,i)),dim=1)
            if (evec(ix,i)<0.0_dp) evec(:,i)=-evec(:,i)
        end do
    end subroutine eigen_symmetric
end module statsmodels_pca
