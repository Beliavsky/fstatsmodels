! SPDX-License-Identifier: MIT
program test_quantile_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: quantreg_fit_regularized, quantreg_regularized_results
    implicit none
    integer, parameter :: dp=real64
    type(quantreg_regularized_results) :: fit, other
    real(dp), allocatable :: y(:),x(:,:),a(:),b(:),bf(:),pred(:),xx(:,:),l1(:),l2(:),excess(:)
    real(dp), allocatable :: tallx(:,:),tally(:)
    real(dp) :: stats(3),max_error,tau,mix,obj,dobj,scale
    real(dp) :: x0(9,3),y0(9),xs(9,3),weights(3),sc(3)
    integer, allocatable :: selected(:)
    integer :: n,p,k,ins,rf,m,id,ncases,u,j,checks
    character(len=400) :: file
    file='test/fixtures/quantile_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) ncases
    checks=0
    max_error=0.0_dp
    do id=1,ncases
        read(u,*) n,p,ins,rf,m,tau,mix
        k=p+ins
        allocate(y(n),x(n,p),a(k),b(k),bf(k),pred(n),selected(m),xx(n,k),l1(k),l2(k),excess(k))
        read(u,*) y
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) a
        read(u,*) b
        read(u,*) bf
        read(u,*) pred
        read(u,*) stats
        if (m>0) read(u,*) selected
        fit=quantreg_fit_regularized(y,x,alpha_vector=a,q=tau,l1_wt=mix,add_intercept=ins==1,refit=rf==1)
        if (fit%status/=0) then
            print *, 'case',id,'status',fit%status,trim(fit%message)
            print *, fit%iterations,fit%primal_residual,fit%dual_residual,fit%duality_gap
            error stop 'regularized quantile fit failed'
        end if
        if (.not.fit%converged.or.(fit%refitted.neqv.(rf==1))) error stop 'fit flags'
        if (fit%inserted_intercept.neqv.(ins==1)) error stop 'intercept flag'
        call check(fit%penalized_params,b,'penalized params',2.0e-6_dp)
        call check(fit%params,bf,'final params',2.0e-6_dp)
        call check(fit%fittedvalues,pred,'fitted values',2.0e-6_dp)
        call check(fit%predict(x),pred,'prediction',2.0e-6_dp)
        call check(fit%resid,y-pred,'residual',2.0e-6_dp)
        call check([fit%objective,fit%penalized_check_loss,fit%penalty],stats,'objective',1.0e-7_dp)
        if (size(fit%selected)/=m) then
            print *, 'case',id,'selected',fit%selected,'expected',selected
            error stop 'selected length'
        end if
        if (any(fit%selected/=selected)) error stop 'selected indices'
        if (ins==1) xx(:,1)=1.0_dp
        xx(:,ins+1:)=x
        l1=a*mix
        l2=a*(1.0_dp-mix)
        scale=maxval(abs(y))
        obj=loss(y-matmul(xx,fit%penalized_params),tau)+dot_product(l1,abs(fit%penalized_params)) &
            +0.5_dp*dot_product(l2,fit%penalized_params**2)
        dobj=dot_product(y,fit%dual)
        if (maxval(fit%dual)>tau/real(n,dp)+1.0e-11_dp.or. &
            minval(fit%dual)<(tau-1.0_dp)/real(n,dp)-1.0e-11_dp) error stop 'dual residual box'
        excess=max(abs(matmul(transpose(xx),fit%dual))-l1,0.0_dp)
        do j=1,k
            if (l2(j)>0.0_dp) then
                dobj=dobj-0.5_dp*excess(j)**2/l2(j)
            else if (excess(j)>1.0e-10_dp) then
                error stop 'dual coefficient box'
            end if
        end do
        if (obj-dobj>2.0e-8_dp*(scale+obj).or.dobj-obj>1.0e-10_dp*(scale+obj)) error stop 'duality gap'
        call check([fit%dual_objective,fit%duality_gap],[dobj,max(0.0_dp,obj-dobj)],'dual stats',1.0e-9_dp)
        if (mod(id,8)==0) then
            other=quantreg_fit_regularized(y,x,alpha_vector=a,q=tau,l1_wt=mix, &
                add_intercept=ins==1,start_params=2.0_dp*b,rho=0.3_dp)
            if (other%status/=0) error stop 'alternate start failed'
            call check(other%penalized_params,b,'alternate start',2.0e-6_dp)
        end if
        deallocate(y,x,a,b,bf,pred,selected,xx,l1,l2,excess)
    end do
    close(u)
    ! Scale invariance under response scaling for L1 and column scaling
    ! for both L1 and ridge (with appropriately transformed penalties).
    x0(:,1)=1.0_dp
    x0(:,2)=[(real(j,dp)-5.0_dp,j=1,9)]
    x0(:,3)=[1.0_dp,-1.0_dp,0.0_dp,2.0_dp,-2.0_dp,0.5_dp,1.5_dp,-0.7_dp,0.8_dp]
    y0=0.5_dp+x0(:,2)*0.7_dp+x0(:,3)*0.3_dp+ &
        [0.1_dp,-0.1_dp,0.4_dp,-0.3_dp,0.15_dp,0.0_dp,0.1_dp,-0.3_dp,0.2_dp]
    weights=[0.0_dp,0.08_dp,0.06_dp]
    fit=quantreg_fit_regularized(y0,x0,alpha_vector=weights,q=0.4_dp)
    if (fit%status/=0) error stop 'base scaling fit'
    other=quantreg_fit_regularized(y0*1.0e40_dp,x0,alpha_vector=weights,q=0.4_dp)
    if (other%status/=0) error stop 'large response'
    call check(other%params/1.0e40_dp,fit%params,'response scale',1.0e-7_dp)
    other=quantreg_fit_regularized(y0*1.0e-40_dp,x0,alpha_vector=weights,q=0.4_dp)
    if (other%status/=0) error stop 'small response'
    call check(other%params/1.0e-40_dp,fit%params,'small response scale',1.0e-7_dp)
    sc=[1.0_dp,1.0e-30_dp,1.0e30_dp]
    do j=1,3
        xs(:,j)=x0(:,j)*sc(j)
    end do
    other=quantreg_fit_regularized(y0,xs,alpha_vector=weights*sc,q=0.4_dp)
    if (other%status/=0) error stop 'extreme L1 column scale'
    call check(other%params*sc,fit%params,'column scale L1',1.0e-7_dp)
    fit=quantreg_fit_regularized(y0,x0,alpha_vector=weights,l1_wt=0.0_dp,q=0.4_dp)
    if (fit%status/=0) error stop 'ridge base fit'
    other=quantreg_fit_regularized(y0,xs,alpha_vector=weights*sc**2,l1_wt=0.0_dp,q=0.4_dp)
    if (other%status/=0) error stop 'extreme ridge column scale'
    call check(other%params*sc,fit%params,'column scale ridge',1.0e-7_dp)
    ! Large-sample exact-fit case with a unique median regression solution.
    n=30000
    allocate(tallx(n,3),tally(n))
    tallx(:,1)=1.0_dp
    do j=1,n
        tallx(j,2)=real(1-2*mod(j-1,2),dp)
        tallx(j,3)=real(1-2*mod((j-1)/2,2),dp)
    end do
    tally=1.1_dp+0.6_dp*tallx(:,2)-0.4_dp*tallx(:,3)
    other=quantreg_fit_regularized(tally,tallx,alpha_vector=[0.0_dp,0.02_dp,0.03_dp])
    if (other%status/=0) error stop 'large sample exact fit'
    call check(other%params,[1.1_dp,0.6_dp,-0.4_dp],'large sample coefficients',1.0e-7_dp)
    call check([other%objective],[0.024_dp],'large sample objective',1.0e-7_dp)
    deallocate(tallx,tally)
    ! Nearly boundary quantiles with an unpenalized intercept: the unique
    ! order-statistic solutions are the sample minimum and maximum.
    other=quantreg_fit_regularized(y0,x0(:,:1),alpha=0.0_dp,q=0.001_dp)
    if (other%status/=0) error stop 'lower extreme quantile'
    call check(other%params,[minval(y0)],'lower extreme quantile',1.0e-7_dp)
    other=quantreg_fit_regularized(y0,x0(:,:1),alpha=0.0_dp,q=0.999_dp)
    if (other%status/=0) error stop 'upper extreme quantile'
    call check(other%params,[maxval(y0)],'upper extreme quantile',1.0e-7_dp)
    ! Duplicate unpenalized columns, zero responses and zero designs.
    xs=x0
    xs(:,3)=xs(:,1)
    other=quantreg_fit_regularized(y0,xs,alpha_vector=[0.0_dp,0.08_dp,0.0_dp],q=0.4_dp)
    if (other%status/=0) error stop 'duplicate columns fit'
    fit=quantreg_fit_regularized(y0,xs(:,:2),alpha_vector=[0.0_dp,0.08_dp],q=0.4_dp)
    if (fit%status/=0) error stop 'reduced fit'
    call check(other%fittedvalues,fit%fittedvalues,'duplicate column predictions',1.0e-7_dp)
    other=quantreg_fit_regularized(0.0_dp*y0,x0,alpha=1.0_dp)
    if (other%status/=0.or.other%objective>1.0e-15_dp) error stop 'zero response'
    other=quantreg_fit_regularized(y0,0.0_dp*x0,alpha=1.0_dp)
    if (other%status/=0) error stop 'zero design'
    call check(other%params,[0.0_dp,0.0_dp,0.0_dp],'zero design coefficients',1.0e-12_dp)
    other=quantreg_fit_regularized(y0,x0,alpha=10.0_dp,refit=.true.)
    if (other%status/=0.or..not.other%refitted.or.size(other%selected)/=0) error stop 'empty support refit'
    other=quantreg_fit_regularized(y0,x0,alpha=-1.0_dp)
    if (other%status/=1) error stop 'negative alpha accepted'
    other=quantreg_fit_regularized(y0,x0,q=1.0_dp)
    if (other%status/=1) error stop 'invalid quantile accepted'
    other=quantreg_fit_regularized(y0,x0,l1_wt=-0.1_dp)
    if (other%status/=1) error stop 'invalid L1 weight accepted'
    other=quantreg_fit_regularized(y0,x0,alpha=1.0_dp,alpha_vector=weights)
    if (other%status/=1) error stop 'two penalty specifications accepted'
    other=quantreg_fit_regularized(y0,x0,alpha_vector=weights(:2))
    if (other%status/=1) error stop 'invalid alpha shape accepted'
    other=quantreg_fit_regularized(y0,x0,max_iter=1)
    if (other%status/=2.or.other%converged) error stop 'iteration cap ignored'
    y0(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    other=quantreg_fit_regularized(y0,x0)
    if (other%status/=1) error stop 'NaN response accepted'
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' reference fits, ',checks, &
        ' scalar comparisons, max scaled error ',max_error
contains
    function loss(r,q) result(val)
        real(dp), intent(in) :: r(:)
        real(dp), intent(in) :: q
        real(dp) :: val
        val=(q*sum(max(r,0.0_dp))+(q-1.0_dp)*sum(min(r,0.0_dp)))/real(size(r),dp)
    end function loss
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
end program test_quantile_regularized
