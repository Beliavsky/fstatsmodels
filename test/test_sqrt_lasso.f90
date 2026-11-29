! SPDX-License-Identifier: MIT
program test_sqrt_lasso
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: sqrt_lasso_fit, sqrt_lasso_results
    implicit none
    integer, parameter :: dp=real64
    type(sqrt_lasso_results) :: fit, other
    real(dp), allocatable :: y(:), x(:,:), a(:), b(:), bf(:), pred(:), cov(:,:), xx(:,:), tallx(:,:), tally(:)
    real(dp) :: stats(3), max_error, scale, obj, dualobj
    real(dp) :: x0(8,3), y0(8), xscale(8,3), weights(3), tau, true_rmse
    integer, allocatable :: selected(:)
    integer :: n,p,k,ins,rf,m,id,ncases,u,j,checks
    character(len=400) :: file

    file='test/fixtures/sqrt_lasso_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) ncases
    checks=0
    max_error=0.0_dp
    do id=1,ncases
        read(u,*) n,p,ins,rf,m
        k=p+ins
        allocate(y(n),x(n,p),a(k),b(k),bf(k),pred(n),cov(k,k),selected(m))
        read(u,*) y
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) a
        read(u,*) b
        read(u,*) bf
        read(u,*) pred
        do j=1,k
            read(u,*) cov(j,:)
        end do
        read(u,*) stats
        if (m>0) read(u,*) selected
        fit=sqrt_lasso_fit(y,x,alpha_vector=a,add_intercept=ins==1,refit=rf==1)
        if (fit%status/=0) then
            print *, 'case',id,'status',fit%status,trim(fit%message)
            print *, fit%iterations,fit%primal_residual,fit%dual_residual,fit%duality_gap
            error stop 'square root LASSO failed'
        end if
        if (.not.fit%converged.or.(fit%refitted.neqv.(rf==1))) error stop 'fit flags'
        if (fit%inserted_intercept.neqv.(ins==1)) error stop 'intercept flag'
        call check(fit%penalized_params,b,'penalized params',5.0e-7_dp)
        call check(fit%params,bf,'final params',5.0e-7_dp)
        call check(fit%fittedvalues,pred,'fitted values',5.0e-7_dp)
        call check(fit%predict(x),pred,'prediction',5.0e-7_dp)
        call check(fit%resid,y-pred,'residual',5.0e-7_dp)
        call check([fit%objective,fit%penalized_rmse,fit%penalty],stats,'objective',5.0e-8_dp)
        if (size(fit%selected)/=m) then
            print *, 'selected',fit%selected,'expected',selected
            error stop 'selected length'
        end if
        if (any(fit%selected/=selected)) error stop 'selected indices'
        if (rf==1) then
            if (.not.allocated(fit%cov_params)) error stop 'missing refit covariance'
            call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'refit covariance',1.0e-8_dp)
            call check(fit%bse,[(sqrt(cov(j,j)),j=1,k)],'refit bse',1.0e-8_dp)
            if (fit%df_resid/=n-m) error stop 'refit residual df'
        else
            if (allocated(fit%cov_params).or.allocated(fit%bse)) error stop 'unsupported penalized covariance'
        end if
        allocate(xx(n,k))
        if (ins==1) xx(:,1)=1.0_dp
        xx(:,ins+1:)=x
        ! Independent primal-dual certificate in original units.
        scale=maxval(abs(y))
        obj=norm2(y-matmul(xx,fit%penalized_params))/sqrt(real(n,dp)) &
            +dot_product(a,abs(fit%penalized_params))/real(n,dp)
        dualobj=dot_product(y,fit%dual)
        if (norm2(fit%dual)>1.0_dp/sqrt(real(n,dp))+1.0e-11_dp) error stop 'dual ball'
        if (maxval(abs(matmul(transpose(xx),fit%dual))-a/real(n,dp))>1.0e-10_dp) error stop 'dual box'
        if (obj-dualobj>2.0e-8_dp*(scale+obj).or.dualobj-obj>1.0e-10_dp*(scale+obj)) &
            error stop 'duality gap'
        call check([fit%dual_objective,fit%duality_gap],[dualobj,max(0.0_dp,obj-dualobj)],'dual stats',1.0e-10_dp)
        if (mod(id,8)==0) then
            other=sqrt_lasso_fit(y,x,alpha_vector=a,add_intercept=ins==1,start_params=2.0_dp*b,rho=0.3_dp)
            if (other%status/=0) error stop 'alternate start failed'
            call check(other%penalized_params,b,'alternate start',5.0e-7_dp)
        end if
        deallocate(y,x,a,b,bf,pred,cov,selected,xx)
    end do
    close(u)
    ! Response-scale and column-scale equivariance, including unpenalized intercept.
    x0(:,1)=1.0_dp
    x0(:,2)=[(real(j,dp)-4.0_dp,j=1,8)]
    x0(:,3)=[1.0_dp,-1.0_dp,0.0_dp,2.0_dp,-2.0_dp,0.5_dp,1.5_dp,-0.7_dp]
    y0=0.5_dp+x0(:,2)*0.7_dp+x0(:,3)*0.3_dp+[0.1_dp,-0.1_dp,0.4_dp,-0.3_dp,0.15_dp,0.0_dp,0.1_dp,-0.3_dp]
    weights=[0.0_dp,0.8_dp,0.6_dp]
    fit=sqrt_lasso_fit(y0,x0,alpha_vector=weights)
    if (fit%status/=0) error stop 'base scaling fit'
    other=sqrt_lasso_fit(y0*1.0e40_dp,x0,alpha_vector=weights)
    if (other%status/=0) error stop 'large response'
    call check(other%params/1.0e40_dp,fit%params,'response scale',1.0e-8_dp)
    other=sqrt_lasso_fit(y0*1.0e-40_dp,x0,alpha_vector=weights)
    if (other%status/=0) error stop 'small response'
    call check(other%params/1.0e-40_dp,fit%params,'small response scale',1.0e-8_dp)
    xscale=x0
    xscale(:,2)=xscale(:,2)*1.0e-30_dp
    xscale(:,3)=xscale(:,3)*1.0e30_dp
    other=sqrt_lasso_fit(y0,xscale,alpha_vector=weights*[1.0_dp,1.0e-30_dp,1.0e30_dp])
    if (other%status/=0) error stop 'extreme column scale'
    call check(other%params*[1.0_dp,1.0e-30_dp,1.0e30_dp],fit%params,'column scale',1.0e-8_dp)
    ! Balanced orthogonal columns and orthogonal noise, 30,000 observations.
    n=30000
    allocate(tallx(n,3),tally(n))
    tallx(:,1)=1.0_dp
    do j=1,n
        tallx(j,2)=real(1-2*mod(j-1,2),dp)
        tallx(j,3)=real(1-2*mod((j-1)/2,2),dp)
    end do
    tally=1.1_dp+0.6_dp*tallx(:,2)-0.4_dp*tallx(:,3)+0.3_dp*tallx(:,2)*tallx(:,3)
    tau=0.12_dp
    true_rmse=0.3_dp/sqrt(1.0_dp-2.0_dp*tau*tau)
    other=sqrt_lasso_fit(tally,tallx,alpha_vector=real(n,dp)*[0.0_dp,tau,tau])
    if (other%status/=0) error stop 'large sample analytical fit'
    call check(other%params,[1.1_dp,0.6_dp-tau*true_rmse,-0.4_dp+tau*true_rmse], &
        'large sample coefficients',1.0e-8_dp)
    call check([other%penalized_rmse],[true_rmse],'large sample RMSE',1.0e-8_dp)
    deallocate(tallx,tally)
    ! Duplicate unpenalized columns: nonunique coefficients but unique fitted values.
    xscale=x0
    xscale(:,3)=xscale(:,1)
    other=sqrt_lasso_fit(y0,xscale,alpha_vector=[0.0_dp,0.8_dp,0.0_dp],refit=.true.)
    if (other%status/=4.or..not.other%converged.or.other%refitted) error stop 'singular refit policy'
    if (maxval(abs(other%params-other%penalized_params))>0.0_dp) error stop 'lost penalized solution'
    other=sqrt_lasso_fit(y0,xscale,alpha_vector=[0.0_dp,0.8_dp,0.0_dp])
    if (other%status/=0) error stop 'duplicate columns fit'
    fit=sqrt_lasso_fit(y0,xscale(:,:2),alpha_vector=[0.0_dp,0.8_dp])
    if (fit%status/=0) error stop 'reduced fit'
    call check(other%fittedvalues,fit%fittedvalues,'duplicate column predictions',1.0e-7_dp)
    other=sqrt_lasso_fit(0.0_dp*y0,x0,alpha=1.0_dp)
    if (other%status/=0.or.other%objective>1.0e-15_dp) error stop 'zero response'
    other=sqrt_lasso_fit(y0,0.0_dp*x0,alpha=1.0_dp)
    if (other%status/=0) error stop 'zero design'
    call check(other%params,[0.0_dp,0.0_dp,0.0_dp],'zero design coefficients',1.0e-12_dp)
    other=sqrt_lasso_fit(y0,x0,alpha=-1.0_dp)
    if (other%status/=1) error stop 'negative alpha accepted'
    other=sqrt_lasso_fit(y0,x0,alpha=1.0_dp,alpha_vector=weights)
    if (other%status/=1) error stop 'two penalty specifications accepted'
    other=sqrt_lasso_fit(y0,x0,alpha_vector=weights(:2))
    if (other%status/=1) error stop 'invalid alpha shape accepted'
    other=sqrt_lasso_fit(y0,x0,max_iter=1)
    if (other%status/=2.or.other%converged) error stop 'iteration cap ignored'
    y0(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    other=sqrt_lasso_fit(y0,x0)
    if (other%status/=1) error stop 'NaN response accepted'
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' reference fits, ',checks, &
        ' scalar comparisons, max scaled error ',max_error
contains
    subroutine check(actual,reference,label,tolerance)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: reference(:)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: tolerance
        real(dp) :: err
        if (size(actual)/=size(reference)) error stop 'shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite output'
        if (size(actual)==0) return
        err=maxval(abs(actual-reference)/(1.0_dp+abs(reference)))
        max_error=max(max_error,err)
        checks=checks+size(actual)
        if (err>tolerance) then
            print *, 'case',id,trim(label),' scaled error',err
            print *, 'actual',actual
            print *, 'reference',reference
            error stop 'reference mismatch'
        end if
    end subroutine check
end program test_sqrt_lasso
