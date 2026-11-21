! SPDX-License-Identifier: MIT
! Factor rotations corresponding to statsmodels.multivariate.factor_rotation.
! Orthogonal Procrustes and the Bernaards-Jennrich gradient-projection algorithm.
module statsmodels_factor_rotation
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: factor_rotation_results, rotate_factors, target_rotation, procrustes

    type :: factor_rotation_results
        real(dp), allocatable :: loadings(:,:)        !! Rotated loadings, (p,k).
        real(dp), allocatable :: transformation(:,:)  !! statsmodels GPA T; for oblique L=A*inv(T').
        real(dp), allocatable :: right_matrix(:,:)    !! Effective right transform R; L=A*R.
        real(dp), allocatable :: factor_corr(:,:)     !! Factor correlation: inv(R)*inv(R)'.
        real(dp) :: objective=0.0_dp                  !! Rotational criterion at solution.
        integer :: iterations=0                       !! Gradient-projection iterations.
        integer :: status=1                           !! 0 success, 1 invalid input, 2 iteration limit.
        logical :: converged=.false.                  !! Convergence criterion satisfied.
        character(len=160) :: message='Invalid input' !! Details of failure or success.
    end type factor_rotation_results
contains
    function rotate_factors(a,method,gamma,kappa,rotation_method,target,weights,max_iter,tol) result(res)
        !! Orthomax, oblimin, Crawford-Ferguson, and (partial) target rotations.
        real(dp), intent(in) :: a(:,:)                 !! Original loadings (variables,factors).
        character(len=*), intent(in) :: method        !! Named rotation, 'orthomax', 'CF', or 'target'.
        real(dp), intent(in), optional :: gamma        !! Oblimin/orthomax family parameter.
        real(dp), intent(in), optional :: kappa        !! Crawford-Ferguson parameter, [0,1].
        character(len=*), intent(in), optional :: rotation_method !! 'orthogonal' or 'oblique'.
        real(dp), intent(in), optional :: target(:,:)  !! Desired pattern for target rotations.
        real(dp), intent(in), optional :: weights(:,:) !! Zero/one weights for partial target.
        integer, intent(in), optional :: max_iter     !! Maximum GPA iterations, default 1000.
        real(dp), intent(in), optional :: tol          !! GPA projected-gradient tolerance, default 1e-7.
        type(factor_rotation_results) :: res
        character(len=:), allocatable :: kind, mode
        real(dp), allocatable :: t(:,:), x(:,:), g(:,:), gp(:,:), gl(:,:), &
            trial(:,:), xl(:,:), inv(:,:), invr(:,:), z(:,:)
        real(dp) :: par,f,ft,snorm,alpha,tolerance,val
        integer :: p,k,j,it,ls,limit,st
        logical :: ok,oblique,trial_valid

        p=size(a,1); k=size(a,2)
        if (p<1 .or. k<1 .or. p<k .or. .not.all(ieee_is_finite(a))) then
            res%message='Loadings must be finite, nonempty, with rows >= columns'
            return
        end if
        kind=trim(adjustl(method))
        mode='orthogonal'
        select case(kind)
        case('quartimin','biquartimin','oblimin')
            mode='oblique'
        case('target','partial_target','orthomax','CF','cf','quartimax','biquartimax', &
             'varimax','equamax','parsimax','parsimony')
            continue
        case default
            res%message='Unknown rotation method'
            return
        end select
        if (present(rotation_method)) mode=trim(adjustl(rotation_method))
        if (mode/='orthogonal' .and. mode/='oblique') then
            res%message='rotation_method must be orthogonal or oblique'
            return
        end if
        oblique=mode=='oblique'
        par=0.0_dp
        select case(kind)
        case('quartimax','quartimin'); par=0.0_dp
        case('biquartimax','biquartimin'); par=0.5_dp
        case('varimax'); par=1.0_dp
        case('equamax'); par=1.0_dp/real(p,dp)
        case('parsimax')
            if (p+k>2) par=real(k-1,dp)/real(p+k-2,dp)
        case('parsimony'); par=1.0_dp
        case('orthomax','oblimin')
            if (present(gamma)) par=gamma
        case('CF','cf')
            if (present(kappa)) par=kappa
        end select
        if (.not.ieee_is_finite(par)) then
            res%message='Rotation parameter must be finite'
            return
        end if
        if (par<0.0_dp .or. par>1.0_dp) then
            res%message='Rotation family parameter must be in [0,1]'
            return
        end if
        if ((kind=='orthomax' .or. kind=='quartimax' .or. kind=='biquartimax' .or. &
             kind=='varimax' .or. kind=='equamax') .and. oblique) then
            res%message='Orthomax rotation requires orthogonal mode'
            return
        end if
        if (kind=='target' .or. kind=='partial_target') then
            if (.not.present(target)) then
                res%message='Target matrix is required'
                return
            end if
            if (size(target,1)/=p .or. size(target,2)/=k) then
                res%message='Target shape must match loadings'
                return
            end if
            if (.not.all(ieee_is_finite(target))) then
                res%message='Target must be finite'
                return
            end if
            if (kind=='partial_target' .and. oblique) then
                res%message='Partial target currently supports orthogonal rotation'
                return
            end if
        end if
        if (present(weights)) then
            if (kind/='partial_target') then
                res%message='Weights are available for partial_target only'
                return
            end if
            if (size(weights,1)/=p .or. size(weights,2)/=k) then
                res%message='Weights shape must match loadings'
                return
            end if
            if (.not.all(ieee_is_finite(weights))) then
                res%message='Weights must be finite'
                return
            end if
            if (any(weights/=0.0_dp .and. weights/=1.0_dp)) then
                res%message='Partial target weights must be zero or one'
                return
            end if
        end if
        limit=1000
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not.ieee_is_finite(tolerance)) then
            res%message='Invalid iteration limit or tolerance'
            return
        end if
        if (tolerance<=0.0_dp) then
            res%message='Tolerance must be positive'
            return
        end if
        ! Orthogonal target rotation is solved analytically (including rank-deficient cross-product).
        if (kind=='target' .and. .not.oblique) then
            t=target_rotation(a,target,st)
            if (st/=0) then
                res%message='Orthogonal target rotation failed'
                return
            end if
            res%transformation=t
            res%right_matrix=t
            res%loadings=matmul(a,t)
            res%factor_corr=identity(k)
            res%objective=sum((res%loadings-target)**2)
            res%status=0; res%converged=.true.; res%message='Converged analytically'
            return
        end if
        t=identity(k)
        alpha=1.0_dp
        call objective_gradient(matmul(a,t),kind,par,target,weights,f,gl)
        g=matmul(transpose(a),gl)
        if (oblique) then
            inv=matrix_inverse(t,ok)
            g=-transpose(matmul(matmul(transpose(a),gl),inv))
        end if
        res%status=2
        do it=1,limit
            if (oblique) then
                gp=g
                do j=1,k
                    gp(:,j)=g(:,j)-t(:,j)*sum(t(:,j)*g(:,j))
                end do
            else
                x=matmul(transpose(t),g)
                x=0.5_dp*(x+transpose(x))
                gp=g-matmul(t,x)
            end if
            snorm=sqrt(sum(gp*gp))
            if (snorm<tolerance) then
                res%status=0
                exit
            end if
            alpha=2.0_dp*alpha
            trial_valid=.false.
            ! Backtracking Armijo search, following the statsmodels GPA algorithm.
            do ls=1,11
                x=t-alpha*gp
                if (oblique) then
                    trial=x
                    do j=1,k
                        val=sqrt(sum(x(:,j)**2))
                        if (val<=tiny(1.0_dp)) exit
                        trial(:,j)=x(:,j)/val
                    end do
                    if (j<=k) then
                        alpha=0.5_dp*alpha
                        cycle
                    end if
                    inv=matrix_inverse(trial,ok)
                    if (.not.ok) then
                        alpha=0.5_dp*alpha
                        cycle
                    end if
                    xl=matmul(a,transpose(inv))
                else
                    trial=polar_orthogonal(x,ok)
                    if (.not.ok) then
                        alpha=0.5_dp*alpha
                        cycle
                    end if
                    xl=matmul(a,trial)
                end if
                call objective_gradient(xl,kind,par,target,weights,ft,z)
                trial_valid=.true.
                if (ft < f-0.5_dp*snorm**2*alpha) exit
                alpha=0.5_dp*alpha
            end do
            if (.not.trial_valid) then
                res%message='Could not obtain a nonsingular trial rotation'
                return
            end if
            if (.not.ieee_is_finite(ft)) then
                res%message='Objective became nonfinite'
                return
            end if
            t=trial
            f=ft
            gl=z
            if (oblique) then
                inv=matrix_inverse(t,ok)
                if (.not.ok) then
                    res%message='Oblique rotation became singular'
                    return
                end if
                g=-transpose(matmul(matmul(transpose(xl),gl),inv))
            else
                g=matmul(transpose(a),gl)
            end if
        end do
        res%iterations=min(it,limit)
        res%converged=res%status==0
        res%transformation=t
        if (oblique) then
            inv=matrix_inverse(t,ok)
            if (.not.ok) then
                res%status=1; res%message='Oblique transformation singular'
                return
            end if
            res%right_matrix=transpose(inv)
        else
            res%right_matrix=t
        end if
        res%loadings=matmul(a,res%right_matrix)
        invr=matrix_inverse(res%right_matrix,ok)
        if (.not.ok) then
            res%status=1; res%message='Effective transformation singular'
            return
        end if
        res%factor_corr=matmul(invr,transpose(invr))
        res%objective=f
        if (res%status==0) then
            res%message='Converged'
        else
            res%message='Gradient projection reached iteration limit'
        end if
    end function rotate_factors

    subroutine objective_gradient(l,kind,par,target,weights,f,g)
        !! statsmodels 0.14.6 oblimin, CF, orthomax, and target objectives.
        real(dp), intent(in) :: l(:,:)             !! Rotated loadings (p,k).
        character(len=*), intent(in) :: kind      !! Objective name.
        real(dp), intent(in) :: par                !! Criterion parameter.
        real(dp), intent(in), optional :: target(:,:)  !! Desired factor loadings.
        real(dp), intent(in), optional :: weights(:,:) !! Partial target mask.
        real(dp), intent(out) :: f                 !! Objective value.
        real(dp), allocatable, intent(out) :: g(:,:) !! Gradient dphi/dL.
        real(dp), allocatable :: l2(:,:),x(:,:)
        integer :: p,k,j
        p=size(l,1); k=size(l,2)
        allocate(g(p,k))
        select case(kind)
        case('target','partial_target')
            g=l-target
            if (kind=='partial_target' .and. present(weights)) g=g*weights
            f=sum(g*g)
            g=2.0_dp*g
        case default
            l2=l*l
            allocate(x(p,k))
            select case(kind)
            case('quartimax','biquartimax','varimax','equamax','orthomax')
                do j=1,k
                    x(:,j)=-l2(:,j)+par*sum(l2(:,j))/real(p,dp)
                end do
            case('quartimin','biquartimin','oblimin')
                do j=1,k
                    x(:,j)=sum(l2,dim=2)-l2(:,j)- &
                        par*sum(sum(l2,dim=2)-l2(:,j))/real(p,dp)
                end do
            case('CF','cf','parsimax','parsimony')
                do j=1,k
                    x(:,j)=(1.0_dp-par)*(sum(l2,dim=2)-l2(:,j)) &
                        +par*(sum(l2(:,j))-l2(:,j))
                end do
            end select
            f=sum(l2*x)/4.0_dp
            g=l*x
        end select
    end subroutine objective_gradient

    function target_rotation(a,h,status) result(t)
        !! Orthogonal Procrustes rotation minimizing ||A*T-H||_F.
        real(dp), intent(in) :: a(:,:)            !! Original loadings (p,k).
        real(dp), intent(in) :: h(:,:)            !! Target loadings (p,k).
        integer, intent(out), optional :: status !! Zero for success.
        real(dp), allocatable :: t(:,:)          !! Orthogonal k-by-k transformation.
        logical :: ok
        if (present(status)) status=1
        allocate(t(0,0))
        if (size(a,1)<size(a,2) .or. any(shape(a)/=shape(h))) return
        if (size(a,2)<1 .or. .not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(h))) return
        t=polar_orthogonal(matmul(transpose(a),h),ok)
        if (ok .and. present(status)) status=0
    end function target_rotation

    function procrustes(a,h,status) result(t)
        !! Unconstrained least-squares Procrustes transformation, (A'A)^(-1)A'H.
        real(dp), intent(in) :: a(:,:)            !! Original loadings (p,k).
        real(dp), intent(in) :: h(:,:)            !! Target loadings (p,k).
        integer, intent(out), optional :: status !! Zero on success; one if rank deficient.
        real(dp), allocatable :: t(:,:)          !! Least-squares right transformation (k,k).
        real(dp), allocatable :: ainv(:,:)
        logical :: ok
        if (present(status)) status=1
        allocate(t(0,0))
        if (size(a,1)<size(a,2) .or. any(shape(a)/=shape(h))) return
        if (size(a,2)<1 .or. .not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(h))) return
        ainv=matrix_inverse(matmul(transpose(a),a),ok)
        if (.not.ok) return
        t=matmul(ainv,matmul(transpose(a),h))
        if (present(status)) status=0
    end function procrustes

    function polar_orthogonal(b,ok) result(t)
        !! SVD-based polar factor, including rank-deficient square matrices.
        real(dp), intent(in) :: b(:,:)                !! Square input matrix.
        logical, intent(out) :: ok                    !! Success flag.
        real(dp), allocatable :: t(:,:),v(:,:),eval(:),u(:,:),trial(:)
        integer :: k,j,i,basis
        real(dp) :: singular,nrm,threshold
        k=size(b,1)
        allocate(t(k,k)); t=0.0_dp
        ok=.false.
        if (size(b,2)/=k .or. k<1) return
        call symmetric_eigen(matmul(transpose(b),b),eval,v,ok)
        if (.not.ok) return
        threshold=1.0e-12_dp*max(1.0_dp,sqrt(maxval(eval)))
        allocate(u(k,k),trial(k)); u=0.0_dp
        do j=1,k
            singular=sqrt(max(0.0_dp,eval(j)))
            if (singular>threshold) then
                trial=matmul(b,v(:,j))/singular
            else
                trial=0.0_dp
            end if
            do i=1,j-1
                trial=trial-sum(trial*u(:,i))*u(:,i)
            end do
            nrm=sqrt(sum(trial**2))
            if (nrm<threshold) then
                do basis=1,k
                    trial=0.0_dp
                    trial(basis)=1.0_dp
                    do i=1,j-1
                        trial=trial-sum(trial*u(:,i))*u(:,i)
                    end do
                    nrm=sqrt(sum(trial**2))
                    if (nrm>threshold) exit
                end do
            end if
            if (nrm<=threshold) then
                ok=.false.
                return
            end if
            u(:,j)=trial/nrm
        end do
        t=matmul(u,transpose(v))
        ok=.true.
    end function polar_orthogonal

    subroutine symmetric_eigen(a,eval,v,ok)
        !! Symmetric Jacobi eigenvalues and eigenvectors, descending order.
        real(dp), intent(in) :: a(:,:)             !! Real symmetric matrix (n,n).
        real(dp), allocatable, intent(out) :: eval(:),v(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: b(:,:),vec(:)
        real(dp) :: app,aqq,apq,tau,tt,c,s,pivot
        integer :: n,it,i,j,p,q,idx
        n=size(a,1)
        allocate(eval(n),v(n,n),b(n,n),vec(n))
        b=a; v=identity(n); ok=.false.
        do it=1,max(100,100*n*n)
            pivot=0.0_dp; p=1; q=1
            do j=2,n
                do i=1,j-1
                    if (abs(b(i,j))>pivot) then
                        pivot=abs(b(i,j)); p=i; q=j
                    end if
                end do
            end do
            if (pivot<=1.0e-15_dp*max(1.0_dp,maxval(abs(b)))) then
                ok=.true.
                exit
            end if
            app=b(p,p); aqq=b(q,q); apq=b(p,q)
            tau=(aqq-app)/(2.0_dp*apq)
            tt=sign(1.0_dp,tau)/(abs(tau)+sqrt(1.0_dp+tau*tau))
            c=1.0_dp/sqrt(1.0_dp+tt*tt); s=tt*c
            do i=1,n
                if (i==p .or. i==q) cycle
                app=b(i,p); aqq=b(i,q)
                b(i,p)=c*app-s*aqq; b(p,i)=b(i,p)
                b(i,q)=s*app+c*aqq; b(q,i)=b(i,q)
            end do
            app=b(p,p); aqq=b(q,q)
            b(p,p)=c*c*app-2.0_dp*c*s*apq+s*s*aqq
            b(q,q)=s*s*app+2.0_dp*c*s*apq+c*c*aqq
            b(p,q)=0.0_dp; b(q,p)=0.0_dp
            vec=v(:,p)
            v(:,p)=c*vec-s*v(:,q)
            v(:,q)=s*vec+c*v(:,q)
        end do
        eval=diagonal(b)
        do i=1,n-1
            idx=maxloc(eval(i:n),dim=1)+i-1
            if (idx==i) cycle
            pivot=eval(i); eval(i)=eval(idx); eval(idx)=pivot
            vec=v(:,i); v(:,i)=v(:,idx); v(:,idx)=vec
        end do
    end subroutine symmetric_eigen

    pure function diagonal(a) result(v)
        real(dp), intent(in) :: a(:,:)     !! Square array.
        real(dp) :: v(size(a,1))         !! Its diagonal.
        integer :: i
        do i=1,size(a,1)
            v(i)=a(i,i)
        end do
    end function diagonal

    pure function identity(n) result(a)
        integer, intent(in) :: n          !! Identity-matrix dimension.
        real(dp) :: a(n,n)
        integer :: i
        a=0.0_dp
        do i=1,n
            a(i,i)=1.0_dp
        end do
    end function identity

    function matrix_inverse(a,ok) result(inv)
        !! Small-matrix Gauss-Jordan inverse with pivoting.
        real(dp), intent(in) :: a(:,:)            !! Square matrix to invert.
        logical, intent(out) :: ok                !! Whether it is nonsingular.
        real(dp), allocatable :: inv(:,:),b(:,:),temp(:)
        integer :: k,n,i,imax
        real(dp) :: scale,v
        n=size(a,1)
        allocate(inv(n,n)); inv=identity(n); ok=.false.
        if (size(a,2)/=n .or. n<1) return
        b=a
        allocate(temp(n))
        scale=maxval(abs(a))
        if (scale<=tiny(1.0_dp)) return
        do k=1,n
            imax=maxloc(abs(b(k:n,k)),dim=1)+k-1
            if (abs(b(imax,k))<=1.0e-13_dp*scale) return
            if (imax/=k) then
                temp=b(k,:); b(k,:)=b(imax,:); b(imax,:)=temp
                temp=inv(k,:); inv(k,:)=inv(imax,:); inv(imax,:)=temp
            end if
            v=b(k,k)
            b(k,:)=b(k,:)/v
            inv(k,:)=inv(k,:)/v
            do i=1,n
                if (i==k) cycle
                v=b(i,k)
                b(i,:)=b(i,:)-v*b(k,:)
                inv(i,:)=inv(i,:)-v*inv(k,:)
            end do
        end do
        ok=.true.
    end function matrix_inverse
end module statsmodels_factor_rotation
