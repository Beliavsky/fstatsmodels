! SPDX-License-Identifier: MIT
program test_ivgmm_cue
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: iv_gmm_results, linear_ivgmm_cue_fit, ivgmm_cue_fit, ivgmm_cue_criterion
    implicit none
    integer, parameter :: dp=real64
    type(iv_gmm_results) :: fit,other
    integer :: unit,ncase,id,model,n,k,l,lag,ic,i,status,checks
    real(dp), allocatable :: y(:),x(:,:),z(:,:),start(:),trial(:),g0(:),grad(:),b(:),cov(:,:),g(:),w(:,:),s(:,:),fitted(:)
    real(dp) :: f0,obj,j,p,maxerr,graderr
    logical :: centered
    character(len=16) :: method
    character(len=512) :: path
    path='test/fixtures/ivgmm_cue_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    checks=0
    maxerr=0.0_dp
    graderr=0.0_dp
    do id=1,ncase
        read(unit,*) model,n,k,l,method,lag,ic
        centered=ic==1
        allocate(y(n),x(n,k),z(n,l),start(k),trial(k),g0(k),grad(k),b(k),cov(k,k),g(l),w(l,l),s(l,l),fitted(n))
        do i=1,n
            read(unit,*) y(i),x(i,:),z(i,:)
        end do
        read(unit,*) start
        read(unit,*) trial
        read(unit,*) f0
        read(unit,*) g0
        read(unit,*) b
        do i=1,k
            read(unit,*) cov(i,:)
        end do
        read(unit,*) g
        do i=1,l
            read(unit,*) w(i,:)
        end do
        do i=1,l
            read(unit,*) s(i,:)
        end do
        read(unit,*) j,p
        read(unit,*) fitted
        if (model==1) then
            call ivgmm_cue_criterion(y,x,z,trial,obj,grad,status,method,lag,centered)
            if (id<=48) then
                fit=linear_ivgmm_cue_fit(y,x,z,method,lag,centered,tol=1.0e-9_dp)
            else
                fit=linear_ivgmm_cue_fit(y,x,z,method,lag,centered,start,tol=1.0e-9_dp)
            end if
        else
            call ivgmm_cue_criterion(y,x,z,trial,obj,grad,status,method,lag,centered,predictor=exp_prediction)
            fit=ivgmm_cue_fit(y,x,z,start,exp_prediction,method,lag,centered,tol=1.0e-9_dp)
        end if
        if (status/=0) error stop 'Criterion evaluation failed'
        graderr=max(graderr,maxval(abs(grad-g0)/max(1.0_dp,abs(g0))))
        call check([obj],[f0],2.0e-12_dp,'criterion')
        call check(grad,g0,2.0e-8_dp,'criterion gradient')
        if (fit%status/=0) then
            print *, 'Case',id,model,trim(method),centered,trim(fit%message),fit%cue_grad_norm,fit%iterations
            if (allocated(fit%params)) print *, fit%params,b
            error stop 'CUE fit failed'
        end if
        if (.not.fit%continuously_updated.or..not.fit%converged.or.fit%nstep/=0) error stop 'CUE metadata'
        if (fit%j_test_valid.neqv.(l>k)) error stop 'CUE J-test validity'
        if (fit%df_j/=l-k.or.fit%df_resid/=n-k) error stop 'CUE degrees of freedom'
        if (fit%cue_grad_norm>1.0e-9_dp) error stop 'CUE scaled score tolerance'
        call check(fit%params,b,3.0e-8_dp,'coefficients')
        call check(fit%moments,g,3.0e-8_dp,'moments')
        call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),3.0e-8_dp,'covariance')
        call check(reshape(fit%weight_matrix,[l*l]),reshape(w,[l*l]),3.0e-8_dp,'weight matrix')
        call check(reshape(fit%moment_cov,[l*l]),reshape(s,[l*l]),3.0e-8_dp,'moment covariance')
        call check([fit%objective,fit%j_stat,fit%j_pvalue],[j,j,p],3.0e-8_dp,'J statistic')
        call check(fit%fittedvalues,fitted,3.0e-8_dp,'fitted values')
        call check(fit%cue_gradient,0.0_dp*b,2.0e-8_dp,'final gradient')
        if (model==1) then
            call check(fit%predict(x),fitted,3.0e-8_dp,'linear prediction')
        else
            if (size(fit%predict(x))/=0) error stop 'Missing callback should not predict linearly'
            call check(fit%predict_nonlinear(x,exp_prediction),fitted,3.0e-8_dp,'nonlinear prediction')
        end if
        if (id==1) then
            ! Nonsingular instrument transformation preserves the CUE criterion and fit.
            z(:,2)=z(:,2)+0.4_dp*z(:,1)
            z(:,3)=z(:,3)*3.0_dp
            other=linear_ivgmm_cue_fit(y,x,z,tol=1.0e-9_dp)
            if (other%status/=0) error stop 'Transformed instrument fit'
            call check(other%params,fit%params,3.0e-8_dp,'instrument transformation')
            call check([other%objective],[fit%objective],3.0e-8_dp,'invariant objective')
            other=linear_ivgmm_cue_fit(y,x,z,start_params=trial,max_iter=1,tol=1.0e-14_dp)
            if (other%status/=3.or.other%converged.or.other%j_test_valid) error stop 'CUE iteration limit'
            z(:,2)=z(:,1)
            other=linear_ivgmm_cue_fit(y,x,z)
            if (other%status/=2) error stop 'Singular instrument matrix'
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='HAC',hac_lags=n)
            if (other%status/=1) error stop 'Invalid lag accepted'
            checks=checks+3
        end if
        deallocate(y,x,z,start,trial,g0,grad,b,cov,g,w,s,fitted)
    end do
    close(unit)

    ! Large just-identified deterministic example: balanced orthogonal patterns.
    n=60000
    allocate(y(n),x(n,2),z(n,2))
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=real(2*mod(i,2)-1,dp)
        y(i)=0.5_dp+0.7_dp*x(i,2)+0.3_dp*real(2*mod((i-1)/2,2)-1,dp)
    end do
    z=x
    fit=linear_ivgmm_cue_fit(y,x,z)
    if (fit%status/=0) error stop 'Large balanced CUE fit'
    call check(fit%params,[0.5_dp,0.7_dp],2.0e-12_dp,'large balanced coefficients')
    call check(fit%bse,[sqrt(0.09_dp/real(n,dp)),sqrt(0.09_dp/real(n,dp))],2.0e-12_dp,'large covariance')
    other=linear_ivgmm_cue_fit(matmul(x,[0.5_dp,0.7_dp]),x,z,start_params=[0.5_dp,0.7_dp])
    if (other%status/=2) error stop 'Zero residual moment covariance should be rejected'
    checks=checks+1
    print '(a,i0,a,i0,a,es13.5,a,es13.5)', 'CUE: ',ncase,' reference fits, ',checks, &
        ' comparisons, maximum scaled error ',maxerr,', gradient error ',graderr
contains
    subroutine check(a,b,tol,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'CUE test shape mismatch'
        if (.not.all(ieee_is_finite(a))) error stop 'CUE nonfinite test result'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maxerr=max(maxerr,e)
        if (e>tol) then
            print *, 'case',id,trim(label),e,tol
            print *, 'computed:',a
            print *, 'expected:',b
            error stop 'CUE reference mismatch'
        end if
        checks=checks+size(a)
    end subroutine check

    subroutine exp_prediction(beta,x,predicted)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: predicted(:)
        predicted=exp(matmul(x,beta))
    end subroutine exp_prediction
end program test_ivgmm_cue
