! SPDX-License-Identifier: MIT
! Conditional VARMA recursions extending statsmodels.sandbox.tsa.varma.
module statsmodels_varma_filter
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_linalg, only : symmetric_eigen_jacobi
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: varma_success=0, varma_invalid=1, varma_overflow=3
    public :: varma_recursion_results, varma_filter, var_filter, varma_legacy_filter, var_legacy_filter
    public :: varma_simulate, varma_forecast, varma_irf, varma_forecast_cov
    public :: matrix_lag_product, matrix_lag_left_divide

    type :: varma_recursion_results
        real(dp), allocatable :: values(:,:)       !! (time, variable)
        real(dp), allocatable :: fittedvalues(:,:) !! one-step conditional means
        real(dp), allocatable :: innovations(:,:)  !! observed or supplied innovations
        real(dp), allocatable :: last_y(:,:)       !! p most recent observations, oldest first
        real(dp), allocatable :: last_e(:,:)       !! q most recent innovations, oldest first
        integer :: status=varma_invalid
        integer :: hold_back=0
        character(len=160) :: message='Not evaluated'
    end type varma_recursion_results
contains
    pure logical function valid_coefs(k,ar,ma) result(ok)
        integer, intent(in) :: k
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        ok=k>0.and.size(ar,1)==k.and.size(ar,2)==k.and.size(ma,1)==k.and.size(ma,2)==k
        if (ok) ok=all(ieee_is_finite(ar)).and.all(ieee_is_finite(ma))
    end function valid_coefs

    function varma_filter(y,ar,ma,const,initial_y,initial_e,hold_back) result(res)
        !! y(t,:) = const + sum(A_l*y(t-l,:)) + sum(M_l*e(t-l,:)) + e(t,:).
        !! Matrices (response,predictor,lag), lag 1 first. Histories oldest first.
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        real(dp), intent(in), optional :: const(:)
        real(dp), intent(in), optional :: initial_y(:,:)
        real(dp), intent(in), optional :: initial_e(:,:)
        integer, intent(in), optional :: hold_back !! prefix with zero fitted values and innovations
        type(varma_recursion_results) :: res
        res=recursion(y,ar,ma,.true.,const,initial_y,initial_e,hold_back)
    end function varma_filter

    function var_filter(y,ar,const,initial_y,hold_back) result(res)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in), optional :: const(:)
        real(dp), intent(in), optional :: initial_y(:,:)
        integer, intent(in), optional :: hold_back
        type(varma_recursion_results) :: res
        real(dp) :: ma(size(y,2),size(y,2),0)
        res=varma_filter(y,ar,ma,const,initial_y,hold_back=hold_back)
    end function var_filter

    function varma_simulate(innovations,ar,ma,const,initial_y,initial_e) result(res)
        !! Deterministic generation given supplied (already scaled) innovations.
        real(dp), intent(in) :: innovations(:,:)
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        real(dp), intent(in), optional :: const(:)
        real(dp), intent(in), optional :: initial_y(:,:)
        real(dp), intent(in), optional :: initial_e(:,:)
        type(varma_recursion_results) :: res
        res=recursion(innovations,ar,ma,.false.,const,initial_y,initial_e)
    end function varma_simulate

    function varma_forecast(steps,ar,ma,const,initial_y,initial_e) result(res)
        !! Forecast conditional on known histories (future innovations set to zero).
        integer, intent(in) :: steps
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        real(dp), intent(in), optional :: const(:)
        real(dp), intent(in), optional :: initial_y(:,:)
        real(dp), intent(in), optional :: initial_e(:,:)
        type(varma_recursion_results) :: res
        real(dp), allocatable :: zero(:,:)
        integer :: k
        k=size(ar,1)
        if (steps<0.or..not.valid_coefs(k,ar,ma)) return
        allocate(zero(steps,k),source=0.0_dp)
        res=varma_simulate(zero,ar,ma,const,initial_y,initial_e)
    end function varma_forecast

    function recursion(data,ar,ma,filtering,const,initial_y,initial_e,hold_back) result(res)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        logical, intent(in) :: filtering
        real(dp), intent(in), optional :: const(:)
        real(dp), intent(in), optional :: initial_y(:,:)
        real(dp), intent(in), optional :: initial_e(:,:)
        integer, intent(in), optional :: hold_back
        type(varma_recursion_results) :: res
        real(dp), allocatable :: y(:,:), e(:,:), c(:), mu(:)
        integer :: k,n,p,q,t,l,h
        k=size(data,2); n=size(data,1); p=size(ar,3); q=size(ma,3)
        if (.not.valid_coefs(k,ar,ma).or..not.all(ieee_is_finite(data))) return
        if (int(n,int64)+max(p,q)>huge(n)) return
        h=0
        if (present(hold_back)) h=hold_back
        if (h<0.or.h>n) return
        if (present(const)) then
            if (size(const)/=k.or..not.all(ieee_is_finite(const))) return
        end if
        if (present(initial_y)) then
            if (any(shape(initial_y)/=[p,k]).or..not.all(ieee_is_finite(initial_y))) return
        end if
        if (present(initial_e)) then
            if (any(shape(initial_e)/=[q,k]).or..not.all(ieee_is_finite(initial_e))) return
        end if
        ! Variables in first dimension for contiguous lag-vector multiplication.
        allocate(y(k,1-p:n),e(k,1-q:n),c(k),mu(k))
        y=0.0_dp; e=0.0_dp; c=0.0_dp
        if (present(initial_y)) y(:,1-p:0)=transpose(initial_y)
        if (present(initial_e)) e(:,1-q:0)=transpose(initial_e)
        if (present(const)) c=const
        allocate(res%fittedvalues(n,k),source=0.0_dp)
        if (filtering) y(:,1:n)=transpose(data)
        if (.not.filtering) e(:,1:n)=transpose(data)
        do t=h+1,n
            mu=c
            do l=1,p
                mu=mu+matmul(ar(:,:,l),y(:,t-l))
            end do
            do l=1,q
                mu=mu+matmul(ma(:,:,l),e(:,t-l))
            end do
            res%fittedvalues(t,:)=mu
            if (filtering) then
                e(:,t)=y(:,t)-mu
            else
                y(:,t)=mu+e(:,t)
            end if
            if (.not.all(ieee_is_finite(mu)).or..not.all(ieee_is_finite(e(:,t))).or. &
                .not.all(ieee_is_finite(y(:,t)))) then
                deallocate(res%fittedvalues)
                res%status=varma_overflow; res%message='Nonfinite VARMA recurrence'
                return
            end if
        end do
        res%values=transpose(y(:,1:n)); res%innovations=transpose(e(:,1:n))
        res%last_y=transpose(y(:,n-p+1:n)); res%last_e=transpose(e(:,n-q+1:n))
        res%hold_back=h; res%status=varma_success; res%message='OK'
    end function recursion

    function varma_legacy_filter(x,b,c,const) result(res)
        !! Upstream layout (lag oldest first, predictor, response), zero prefix.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: b(:,:,:)
        real(dp), intent(in) :: c(:,:,:)
        real(dp), intent(in), optional :: const(:)
        type(varma_recursion_results) :: res
        real(dp), allocatable :: ar(:,:,:),ma(:,:,:)
        integer :: k,p,q,l
        k=size(x,2); p=size(b,1); q=size(c,1)
        if (size(b,2)/=k.or.size(b,3)/=k.or.size(c,2)/=k.or.size(c,3)/=k) return
        allocate(ar(k,k,p),ma(k,k,q))
        do l=1,p
            ar(:,:,l)=transpose(b(p+1-l,:,:))
        end do
        do l=1,q
            ma(:,:,l)=transpose(c(q+1-l,:,:))
        end do
        res=varma_filter(x,ar,ma,const,hold_back=min(size(x,1),max(p,q)))
    end function varma_legacy_filter

    function var_legacy_filter(x,b,const) result(res)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: b(:,:,:)
        real(dp), intent(in), optional :: const(:)
        type(varma_recursion_results) :: res
        real(dp) :: c(0,size(x,2),size(x,2))
        res=varma_legacy_filter(x,b,c,const)
    end function var_legacy_filter

    function varma_irf(ar,ma,periods,status) result(psi)
        !! Reduced-form impulse responses: slice h+1 is horizon h, including impact I.
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        integer, intent(in) :: periods
        integer, intent(out), optional :: status
        real(dp), allocatable :: psi(:,:,:)
        integer :: k,p,q,h,l,i
        k=size(ar,1); p=size(ar,3); q=size(ma,3)
        if (present(status)) status=varma_invalid
        if (periods<0.or.periods==huge(periods).or..not.valid_coefs(k,ar,ma)) then
            allocate(psi(0,0,0)); return
        end if
        allocate(psi(k,k,periods+1),source=0.0_dp)
        do i=1,k
            psi(i,i,1)=1.0_dp
        end do
        do h=1,periods
            if (h<=q) psi(:,:,h+1)=ma(:,:,h)
            do l=1,min(p,h)
                psi(:,:,h+1)=psi(:,:,h+1)+matmul(ar(:,:,l),psi(:,:,h-l+1))
            end do
            if (.not.all(ieee_is_finite(psi(:,:,h+1)))) then
                deallocate(psi); allocate(psi(0,0,0))
                if (present(status)) status=varma_overflow
                return
            end if
        end do
        if (present(status)) status=varma_success
    end function varma_irf

    function varma_forecast_cov(ar,ma,sigma,steps,status) result(cov)
        !! Conditional forecast error covariance for horizons 1..steps.
        !! Assumes independent, zero-mean innovations with covariance sigma.
        real(dp), intent(in) :: ar(:,:,:)
        real(dp), intent(in) :: ma(:,:,:)
        real(dp), intent(in) :: sigma(:,:)
        integer, intent(in) :: steps
        integer, intent(out), optional :: status
        real(dp), allocatable :: cov(:,:,:),psi(:,:,:),s(:,:),ev(:),vec(:,:)
        real(dp) :: scale
        integer :: k,h,rc
        k=size(ar,1)
        if (present(status)) status=varma_invalid
        allocate(cov(0,0,0))
        if (steps<0.or..not.valid_coefs(k,ar,ma)) return
        if (any(shape(sigma)/=[k,k]).or..not.all(ieee_is_finite(sigma))) return
        scale=maxval(abs(sigma))
        allocate(s(k,k),ev(k),vec(k,k))
        s=sigma
        if (scale>0.0_dp) then
            s=s/scale
            if (maxval(abs(s-transpose(s)))>64.0_dp*epsilon(scale)) return
            s=0.5_dp*(s+transpose(s))
            call symmetric_eigen_jacobi(s,ev,vec,rc)
            if (rc/=0.or.minval(ev)<-128.0_dp*k*epsilon(scale)) return
        end if
        psi=varma_irf(ar,ma,max(0,steps-1),rc)
        if (rc/=0) then
            if (present(status)) status=rc
            return
        end if
        deallocate(cov); allocate(cov(k,k,steps))
        if (steps>0) cov(:,:,1)=s*scale
        do h=2,steps
            cov(:,:,h)=cov(:,:,h-1)+matmul(matmul(psi(:,:,h),s), &
                transpose(psi(:,:,h)))*scale
        end do
        if (.not.all(ieee_is_finite(cov))) then
            deallocate(cov); allocate(cov(0,0,0))
            if (present(status)) status=varma_overflow
            return
        end if
        if (present(status)) status=varma_success
    end function varma_forecast_cov

    function matrix_lag_product(a,b,status) result(c)
        !! Ordinary noncommutative matrix convolution, lag zero stored at index 1.
        real(dp), intent(in) :: a(:,:,:)
        real(dp), intent(in) :: b(:,:,:)
        integer, intent(out), optional :: status
        real(dp), allocatable :: c(:,:,:)
        integer :: i,j,na,nb
        na=size(a,3); nb=size(b,3)
        if (present(status)) status=varma_invalid
        allocate(c(0,0,0))
        if (size(a,1)<1.or.size(a,2)<1.or.size(b,2)<1.or.size(a,2)/=size(b,1).or.na<1.or.nb<1) return
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) return
        if (int(na,int64)+nb-1>huge(na)) return
        deallocate(c); allocate(c(size(a,1),size(b,2),na+nb-1),source=0.0_dp)
        do j=1,nb
            do i=1,na
                c(:,:,i+j-1)=c(:,:,i+j-1)+matmul(a(:,:,i),b(:,:,j))
            end do
        end do
        if (.not.all(ieee_is_finite(c))) then
            deallocate(c); allocate(c(0,0,0))
            if (present(status)) status=varma_overflow
            return
        end if
        if (present(status)) status=varma_success
    end function matrix_lag_product

    function matrix_lag_left_divide(a,b,nterms,status) result(c)
        !! Truncated formal series C satisfying A*C=B. Requires exactly A_0=I.
        real(dp), intent(in) :: a(:,:,:)
        real(dp), intent(in) :: b(:,:,:)
        integer, intent(in) :: nterms
        integer, intent(out), optional :: status
        real(dp), allocatable :: c(:,:,:),identity(:,:)
        integer :: k,i,l
        k=size(a,1)
        if (present(status)) status=varma_invalid
        allocate(c(0,0,0))
        if (k<1.or.size(a,2)/=k.or.size(b,1)/=k.or.size(b,2)<1.or. &
            size(a,3)<1.or.size(b,3)<1.or.nterms<0) return
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) return
        allocate(identity(k,k),source=0.0_dp)
        do i=1,k
            identity(i,i)=1.0_dp
        end do
        if (any(a(:,:,1)/=identity)) return
        deallocate(c); allocate(c(k,size(b,2),nterms),source=0.0_dp)
        do i=1,nterms
            if (i<=size(b,3)) c(:,:,i)=b(:,:,i)
            do l=1,min(size(a,3)-1,i-1)
                c(:,:,i)=c(:,:,i)-matmul(a(:,:,l+1),c(:,:,i-l))
            end do
            if (.not.all(ieee_is_finite(c(:,:,i)))) then
                deallocate(c); allocate(c(0,0,0))
                if (present(status)) status=varma_overflow
                return
            end if
        end do
        if (present(status)) status=varma_success
    end function matrix_lag_left_divide
end module statsmodels_varma_filter
