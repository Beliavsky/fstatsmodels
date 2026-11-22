! SPDX-License-Identifier: MIT
! Empirical-Bayes local false discovery rates and fitted Gaussian nulls.
! Independent Fortran implementation of statsmodels.stats.multitest.local_fdr
! and NullDistribution (statsmodels 0.14.6 conventions).
module statsmodels_local_fdr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.4142135623730950488016887242097_dp
    real(dp), parameter :: sqrt_two_pi = 2.506628274631000502415765284811_dp

    public :: local_fdr, local_fdr_fit, local_fdr_results
    public :: empirical_null_fit, empirical_null_pdf, empirical_null_results

    type :: local_fdr_results
        !! Results retain the original ordering of the Z-scores.
        real(dp), allocatable :: fdr(:)                 !! Posterior local false-discovery probabilities
        real(dp), allocatable :: marginal_density(:)    !! Estimated marginal density at each Z-score
        real(dp), allocatable :: null_density(:)        !! Density under null at each Z-score
        real(dp), allocatable :: coefficients(:)        !! Poisson polynomial coefficients, highest power first
        real(dp), allocatable :: bin_centers(:)         !! Midpoints of nbins-1 histogram bins
        integer, allocatable :: bin_counts(:)          !! Counts in histogram bins
        real(dp) :: null_proportion = 1.0_dp          !! Assumed probability of a null hypothesis
        real(dp) :: ridge_alpha = 0.0_dp              !! GLM penalty per bin observation
        integer :: iterations = 0                   !! Newton iteration count
        logical :: converged = .false.               !! Whether convergence tolerance was met
        integer :: status = 1                       !! 0 success, 1 input, 2 matrix, 3 convergence/numerics
        character(len=180) :: message = 'Not evaluated'
    end type local_fdr_results

    type :: empirical_null_results
        !! Gaussian fitted null, corresponding to statsmodels NullDistribution.
        real(dp) :: mean = 0.0_dp                    !! Null mean
        real(dp) :: sd = 1.0_dp                      !! Null standard deviation
        real(dp) :: null_proportion = 1.0_dp         !! Fitted or fixed null proportion
        real(dp) :: negative_loglik = 0.0_dp         !! Truncated-normal/binomial objective
        integer :: iterations = 0
        logical :: converged = .false.
        integer :: status = 1
        character(len=180) :: message = 'Not evaluated'
    end type empirical_null_results

contains

    function local_fdr(zscores, null_proportion, null_pdf, deg, nbins, alpha, maxiter, tol) result(res)
        !! Statsmodels' binned Poisson empirical-Bayes local FDR estimator.
        real(dp), intent(in) :: zscores(:)               !! Z-statistics, all finite, nonconstant
        real(dp), intent(in), optional :: null_proportion !! Estimated null fraction in [0,1], default 1
        real(dp), intent(in), optional :: null_pdf(:)     !! Null densities at each Z-score, default N(0,1)
        integer, intent(in), optional :: deg             !! Polynomial degree, default 7
        integer, intent(in), optional :: nbins           !! Number of histogram *edges*, default 30
        real(dp), intent(in), optional :: alpha          !! Poisson ridge penalty, default 0
        integer, intent(in), optional :: maxiter         !! Iteration limit, default 300
        real(dp), intent(in), optional :: tol            !! Convergence threshold, default 1e-11
        type(local_fdr_results) :: res
        real(dp), allocatable :: x(:,:), xf(:,:), coef(:), mu(:), eta(:), g(:), h(:,:), delta(:)
        real(dp), allocatable :: trial(:), eta_trial(:), column(:), sd(:)
        integer :: n, nedge, nbin, p, degree, i, j, k, iter, iterations_max, ix, ls
        real(dp) :: zmin, zmax, width, penalty, fraction, objective, trial_objective, step, eps
        logical :: ok, converged
        n = size(zscores)
        degree = 7
        nedge = 30
        penalty = 0.0_dp
        fraction = 1.0_dp
        iterations_max = 300
        eps = 1.0e-11_dp
        if (present(deg)) degree = deg
        if (present(nbins)) nedge = nbins
        if (present(alpha)) penalty = alpha
        if (present(null_proportion)) fraction = null_proportion
        if (present(maxiter)) iterations_max = maxiter
        if (present(tol)) eps = tol
        res%ridge_alpha = penalty
        res%null_proportion = fraction
        if (n < 3 .or. degree < 1 .or. degree > 20 .or. nedge < degree+3 .or. nedge > 100000 .or. &
            iterations_max < 1) then
            res%message = 'Require n>=3, 1<=deg<=20, nbins>=deg+3, maxiter>=1'
            return
        end if
        if (.not. ieee_is_finite(penalty) .or. .not. ieee_is_finite(fraction) .or. .not. ieee_is_finite(eps)) then
            res%message = 'Penalty, null proportion and tolerance must be finite'
            return
        end if
        if (penalty < 0.0_dp .or. fraction < 0.0_dp .or. fraction > 1.0_dp .or. eps <= 0.0_dp) then
            res%message = 'Require alpha>=0, null_proportion in [0,1], tolerance>0'
            return
        end if
        if (.not. all(ieee_is_finite(zscores))) then
            res%message = 'All Z-scores must be finite'
            return
        end if
        if (present(null_pdf)) then
            if (size(null_pdf) /= n) then
                res%message = 'null_pdf must have the same length as zscores'
                return
            end if
            if (.not. all(ieee_is_finite(null_pdf))) then
                res%message = 'Null densities must be finite'
                return
            end if
            if (any(null_pdf < 0.0_dp)) then
                res%message = 'Null densities must be nonnegative'
                return
            end if
        end if
        zmin = minval(zscores)
        zmax = maxval(zscores)
        if (zmax <= zmin .or. zmax-zmin < 1.0e-10_dp * max(1.0_dp,abs(zmin),abs(zmax))) then
            res%message = 'Z-scores must span a nondegenerate interval'
            return
        end if
        nbin = nedge - 1
        p = degree + 1
        width = (zmax - zmin) / real(nbin,dp)
        allocate(res%bin_centers(nbin), res%bin_counts(nbin))
        res%bin_counts = 0
        do i = 1, nbin
            res%bin_centers(i) = zmin + (real(i,dp)-0.5_dp)*width
        end do
        do i = 1, n
            ix = min(nbin,max(1,int((zscores(i)-zmin)/width)+1))
            res%bin_counts(ix) = res%bin_counts(ix)+1
        end do
        ! Polynomial columns appear in descending exponent order, as in np.vander.
        allocate(x(nbin,p),xf(n,p),sd(p),column(nbin))
        do j=1,p
            k=p-j
            x(:,j)=res%bin_centers**k
            xf(:,j)=zscores**k
            column=x(:,j)
            sd(j)=sqrt(sum((column-sum(column)/real(nbin,dp))**2)/real(nbin,dp))
            if (sd(j)>1.0e-8_dp) then
                x(:,j)=x(:,j)/sd(j)
                xf(:,j)=xf(:,j)/sd(j)
            end if
        end do
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(xf))) then
            res%message='Nonfinite powers in Poisson design matrix'
            return
        end if
        allocate(coef(p),g(p),h(p,p),delta(p),mu(nbin),eta(nbin),trial(p),eta_trial(nbin))
        ! The Poisson objective is concave and has the same optimum independently
        ! of the OLS starting values that statsmodels uses for its GLM solver.
        coef=0.0_dp
        coef(p)=log(max(1.0e-6_dp,real(n,dp)/real(nbin,dp)))
        objective=poisson_objective(x,res%bin_counts,coef,penalty)
        converged=.false.
        do iter=1,iterations_max
            eta=matmul(x,coef)
            if (any(eta > 700.0_dp) .or. any(eta < -700.0_dp)) exit
            mu=exp(eta)
            g=matmul(transpose(x),real(res%bin_counts,dp)-mu)-real(nbin,dp)*penalty*coef
            h=0.0_dp
            do i=1,nbin
                do j=1,p
                    h(:,j)=h(:,j)+mu(i)*x(i,:)*x(i,j)
                end do
            end do
            do j=1,p
                h(j,j)=h(j,j)+real(nbin,dp)*penalty
            end do
            call positive_solve(h,g,delta,ok)
            if (.not. ok) then
                res%status=2
                res%message='Poisson information matrix is singular or indefinite'
                return
            end if
            step=1.0_dp
            do ls=1,50
                trial=coef+step*delta
                trial_objective=poisson_objective(x,res%bin_counts,trial,penalty)
                if (trial_objective>=objective-1.0e-11_dp*(1.0_dp+abs(objective))) exit
                step=step*0.5_dp
            end do
            if (ls>50) exit
            coef=trial
            objective=trial_objective
            if (maxval(abs(step*delta)) <= eps*(1.0_dp+maxval(abs(coef)))) then
                converged=.true.
                exit
            end if
        end do
        res%iterations=min(iter,iterations_max)
        res%converged=converged
        res%coefficients=coef
        if (.not. converged) then
            res%status=3
            res%message='Poisson ridge regression did not converge'
            return
        end if
        allocate(res%fdr(n),res%marginal_density(n),res%null_density(n))
        eta_trial=matmul(x,coef)
        if (any(eta_trial>700.0_dp)) then
            res%status=3
            res%message='Nonfinite fitted Poisson mean'
            return
        end if
        block
            real(dp), allocatable :: full_eta(:)
            allocate(full_eta(n))
            full_eta=matmul(xf,coef)
            if (any(full_eta>700.0_dp) .or. any(full_eta < -700.0_dp)) then
                res%status=3
                res%message='Nonfinite marginal density'
                return
            end if
            res%marginal_density=exp(full_eta)/(real(n,dp)*width)
        end block
        if (present(null_pdf)) then
            res%null_density=null_pdf
        else
            res%null_density=exp(-0.5_dp*zscores**2)/sqrt_two_pi
        end if
        if (any(res%marginal_density <= tiny(1.0_dp))) then
            res%status=3
            res%message='Marginal density underflowed'
            return
        end if
        res%fdr=max(0.0_dp,min(1.0_dp,fraction*res%null_density/res%marginal_density))
        if (.not. all(ieee_is_finite(res%fdr))) then
            res%status=3
            res%message='Nonfinite local FDR'
            return
        end if
        res%status=0
        res%message='OK'
    end function local_fdr

    function local_fdr_fit(zscores, null_proportion, null_pdf, deg, nbins, alpha, maxiter, tol) result(res)
        !! Alias for local_fdr, retaining statsmodels-fortran fit naming convention.
        real(dp), intent(in) :: zscores(:)               !! Z statistics
        real(dp), intent(in), optional :: null_proportion !! Null prior probability
        real(dp), intent(in), optional :: null_pdf(:)     !! Per-observation null densities
        integer, intent(in), optional :: deg             !! Maximum polynomial exponent
        integer, intent(in), optional :: nbins           !! Histogram edge count
        real(dp), intent(in), optional :: alpha          !! Poisson ridge penalty
        integer, intent(in), optional :: maxiter         !! Poisson iteration limit
        real(dp), intent(in), optional :: tol            !! Convergence tolerance
        type(local_fdr_results) :: res
        res=local_fdr(zscores,null_proportion,null_pdf,deg,nbins,alpha,maxiter,tol)
    end function local_fdr_fit

    function poisson_objective(x,counts,coef,alpha) result(v)
        real(dp), intent(in) :: x(:,:)           !! nbin by ncoef polynomial matrix
        integer, intent(in) :: counts(:)        !! histogram count vector
        real(dp), intent(in) :: coef(:)         !! polynomial coefficients
        real(dp), intent(in) :: alpha           !! ridge penalty per bin observation
        real(dp) :: v
        real(dp), allocatable :: e(:)
        e=matmul(x,coef)
        if (any(e>700.0_dp) .or. any(e< -700.0_dp) .or. .not.all(ieee_is_finite(e))) then
            v=-huge(1.0_dp)*0.01_dp
        else
            v=sum(real(counts,dp)*e-exp(e))-real(size(counts),dp)*alpha*sum(coef*coef)/2.0_dp
        end if
    end function poisson_objective

    subroutine positive_solve(a,b,x,ok)
        !! Diagonally rescaled Cholesky solve; no external BLAS/LAPACK.
        real(dp), intent(in) :: a(:,:)         !! symmetric positive definite matrix
        real(dp), intent(in) :: b(:)           !! right-hand side
        real(dp), intent(out) :: x(:)          !! solution
        logical, intent(out) :: ok             !! true if positive definite
        real(dp), allocatable :: l(:,:),scale(:),y(:),z(:)
        real(dp) :: t
        integer :: p,i,j
        p=size(b)
        ok=.false.
        x=0.0_dp
        if (size(a,1)/=p .or. size(a,2)/=p) return
        if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(b))) return
        if (any([(a(i,i)<=tiny(1.0_dp),i=1,p)])) return
        allocate(l(p,p),scale(p),y(p),z(p))
        do i=1,p
            scale(i)=sqrt(a(i,i))
        end do
        l=0.0_dp
        do i=1,p
            do j=1,i
                t=a(i,j)/(scale(i)*scale(j))-sum(l(i,:j-1)*l(j,:j-1))
                if (i==j) then
                    if (t <= 1.0e-14_dp .or. .not.ieee_is_finite(t)) return
                    l(i,j)=sqrt(t)
                else
                    l(i,j)=t/l(j,j)
                end if
            end do
        end do
        do i=1,p
            y(i)=(b(i)/scale(i)-sum(l(i,:i-1)*y(:i-1)))/l(i,i)
        end do
        do i=p,1,-1
            z(i)=(y(i)-sum(l(i+1:p,i)*z(i+1:p)))/l(i,i)
        end do
        x=z/scale
        ok=all(ieee_is_finite(x))
    end subroutine positive_solve

    function empirical_null_fit(zscores,null_lb,null_ub,estimate_mean,estimate_scale, &
                                estimate_null_proportion,maxiter) result(res)
        !! Fit statsmodels NullDistribution's central truncated-Gaussian likelihood.
        real(dp), intent(in) :: zscores(:)                  !! observed test Z scores
        real(dp), intent(in), optional :: null_lb           !! lower central cutoff, default -1
        real(dp), intent(in), optional :: null_ub           !! upper central cutoff, default +1
        logical, intent(in), optional :: estimate_mean      !! fit null mean, default true
        logical, intent(in), optional :: estimate_scale     !! fit null sd, default true
        logical, intent(in), optional :: estimate_null_proportion !! fit pi0, default false
        integer, intent(in), optional :: maxiter            !! Nelder-Mead limit, default 2000
        type(empirical_null_results) :: res
        real(dp) :: lo,hi,origin(3),simp(3,4),values(4),cent(3),xr(3),xe(3),xc(3), &
                    fr,fe,fc
        integer :: npar,k,i,j,iter,limit,order(4),tmp,idx
        real(dp), allocatable :: central(:)
        logical :: est_mean,est_scale,est_prob,converged
        lo=-1.0_dp
        hi=1.0_dp
        limit=2000
        est_mean=.true.
        est_scale=.true.
        est_prob=.false.
        if (present(null_lb)) lo=null_lb
        if (present(null_ub)) hi=null_ub
        if (present(maxiter)) limit=maxiter
        if (present(estimate_mean)) est_mean=estimate_mean
        if (present(estimate_scale)) est_scale=estimate_scale
        if (present(estimate_null_proportion)) est_prob=estimate_null_proportion
        if (size(zscores)<3 .or. limit<1) then
            res%message='Require at least three Z-scores and maxiter>=1'
            return
        end if
        if (.not.ieee_is_finite(lo) .or. .not.ieee_is_finite(hi) .or. hi<=lo .or. &
            .not.all(ieee_is_finite(zscores))) then
            res%message='Require finite Z-scores and null_lb < null_ub'
            return
        end if
        central=pack(zscores,zscores>=lo .and. zscores<=hi)
        if (size(central)==0) then
            res%message='No Z-scores within the central null interval'
            return
        end if
        npar=count([est_mean,est_scale,est_prob])
        origin=0.0_dp
        k=0
        if (est_mean) then
            k=k+1
            origin(k)=0.0_dp
        end if
        if (est_scale) then
            k=k+1
            origin(k)=0.0_dp
        end if
        if (est_prob) then
            k=k+1
            origin(k)=3.0_dp
        end if
        if (npar==0) then
            res%negative_loglik=empirical_objective(origin,central,size(zscores),lo,hi, &
                                                    est_mean,est_scale,est_prob)
            res%status=0
            res%message='OK (all parameters fixed)'
            res%converged=.true.
            return
        end if
        simp=0.0_dp
        values=huge(1.0_dp)
        simp(:npar,1)=origin(:npar)
        do j=1,npar
            simp(:npar,j+1)=origin(:npar)
            if (origin(j)==0.0_dp) then
                simp(j,j+1)=0.00025_dp
            else
                simp(j,j+1)=1.05_dp*origin(j)
            end if
        end do
        do j=1,npar+1
            values(j)=empirical_objective(simp(:,j),central,size(zscores),lo,hi, &
                                           est_mean,est_scale,est_prob)
        end do
        converged=.false.
        do iter=1,limit
            order(:npar+1)=[(j,j=1,npar+1)]
            do i=1,npar
                do j=i+1,npar+1
                    if (values(order(j)) < values(order(i))) then
                        tmp=order(i)
                        order(i)=order(j)
                        order(j)=tmp
                    end if
                end do
            end do
            if (maxval(abs(values(:npar+1)-values(order(1)))) < 1.0e-10_dp .and. &
                maxval(abs(simp(:npar,:npar+1)-spread(simp(:npar,order(1)),2,npar+1)))<1.0e-7_dp) then
                converged=.true.
                exit
            end if
            cent=0.0_dp
            do j=1,npar
                cent(:npar)=cent(:npar)+simp(:npar,order(j))/real(npar,dp)
            end do
            xr=2.0_dp*cent-simp(:,order(npar+1))
            fr=empirical_objective(xr,central,size(zscores),lo,hi,est_mean,est_scale,est_prob)
            if (fr<values(order(1))) then
                xe=cent+2.0_dp*(xr-cent)
                fe=empirical_objective(xe,central,size(zscores),lo,hi,est_mean,est_scale,est_prob)
                if (fe<fr) then
                    simp(:,order(npar+1))=xe
                    values(order(npar+1))=fe
                else
                    simp(:,order(npar+1))=xr
                    values(order(npar+1))=fr
                end if
            else if (fr<values(order(npar))) then
                simp(:,order(npar+1))=xr
                values(order(npar+1))=fr
            else
                if (fr<values(order(npar+1))) then
                    xc=cent+0.5_dp*(xr-cent)
                else
                    xc=cent+0.5_dp*(simp(:,order(npar+1))-cent)
                end if
                fc=empirical_objective(xc,central,size(zscores),lo,hi,est_mean,est_scale,est_prob)
                if (fc<min(fr,values(order(npar+1)))) then
                    simp(:,order(npar+1))=xc
                    values(order(npar+1))=fc
                else
                    do j=2,npar+1
                        idx=order(j)
                        simp(:,idx)=simp(:,order(1))+0.5_dp*(simp(:,idx)-simp(:,order(1)))
                        values(idx)=empirical_objective(simp(:,idx),central,size(zscores),lo,hi, &
                                                        est_mean,est_scale,est_prob)
                    end do
                end if
            end if
        end do
        idx=minloc(values(:npar+1),dim=1)
        call unpack_null_parameters(simp(:,idx),est_mean,est_scale,est_prob, &
                                    res%mean,res%sd,res%null_proportion)
        res%negative_loglik=values(idx)
        res%iterations=min(iter,limit)
        res%converged=converged
        if (.not.converged) then
            res%status=3
            res%message='Empirical null Nelder-Mead fit did not converge'
        else
            res%status=0
            res%message='OK'
        end if
    end function empirical_null_fit

    subroutine unpack_null_parameters(theta,estimate_mean,estimate_scale,estimate_prop,mean,sd,prop)
        real(dp), intent(in) :: theta(:)               !! unconstrained fitted parameters
        logical, intent(in) :: estimate_mean           !! whether mean is free
        logical, intent(in) :: estimate_scale          !! whether log sd is free
        logical, intent(in) :: estimate_prop           !! whether logit pi0 is free
        real(dp), intent(out) :: mean                  !! Gaussian null mean
        real(dp), intent(out) :: sd                    !! Gaussian null standard deviation
        real(dp), intent(out) :: prop                  !! null probability
        integer :: i
        mean=0.0_dp
        sd=1.0_dp
        prop=1.0_dp
        i=0
        if (estimate_mean) then
            i=i+1
            mean=theta(i)
        end if
        if (estimate_scale) then
            i=i+1
            sd=exp(max(-700.0_dp,min(700.0_dp,theta(i))))
        end if
        if (estimate_prop) then
            i=i+1
            if (theta(i)>0.0_dp) then
                prop=1.0_dp/(1.0_dp+exp(-theta(i)))
            else
                prop=exp(theta(i))/(1.0_dp+exp(theta(i)))
            end if
        end if
    end subroutine unpack_null_parameters

    function empirical_objective(theta,central,n,lo,hi,estimate_mean,estimate_scale,estimate_prop) result(v)
        !! Negative log-likelihood: central count (binomial) + truncated normal.
        real(dp), intent(in) :: theta(:)              !! unconstrained fit parameters
        real(dp), intent(in) :: central(:)            !! central Z-scores
        integer, intent(in) :: n                      !! full number of Z-scores
        real(dp), intent(in) :: lo                     !! central lower bound
        real(dp), intent(in) :: hi                     !! central upper bound
        logical, intent(in) :: estimate_mean          !! mean free flag
        logical, intent(in) :: estimate_scale         !! scale free flag
        logical, intent(in) :: estimate_prop          !! null probability free flag
        real(dp) :: v,mu,sd,q,mass,cp
        integer :: n0
        call unpack_null_parameters(theta,estimate_mean,estimate_scale,estimate_prop,mu,sd,q)
        n0=size(central)
        v=huge(1.0_dp)/1000.0_dp
        if (sd<1.0e-9_dp .or. sd>1.0e6_dp .or. q<=0.0_dp) return
        mass=0.5_dp*(erfc((lo-mu)/(sqrt_two*sd))-erfc((hi-mu)/(sqrt_two*sd)))
        cp=q*mass
        if (cp<=0.0_dp .or. cp>=1.0_dp .and. n0<n) return
        v=-real(n0,dp)*log(q)+0.5_dp*sum(((central-mu)/sd)**2)+real(n0,dp)*log(sd)
        if (n0<n) v=v-real(n-n0,dp)*log(1.0_dp-cp)
        if (.not.ieee_is_finite(v)) v=huge(1.0_dp)/1000.0_dp
    end function empirical_objective

    function empirical_null_pdf(zscores,fit) result(pdf)
        !! Null Gaussian density for use as local_fdr(null_pdf=...).
        real(dp), intent(in) :: zscores(:)               !! Z statistics to evaluate
        type(empirical_null_results), intent(in) :: fit !! fitted empirical Gaussian null
        real(dp), allocatable :: pdf(:)
        allocate(pdf(size(zscores)))
        pdf=0.0_dp
        if (fit%status/=0 .or. fit%sd<=0.0_dp) return
        pdf=exp(-0.5_dp*((zscores-fit%mean)/fit%sd)**2)/(sqrt_two_pi*fit%sd)
    end function empirical_null_pdf

end module statsmodels_local_fdr
