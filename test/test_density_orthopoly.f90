! SPDX-License-Identifier: MIT
program test_density_orthopoly
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : density_orthopoly_fit, density_orthopoly_select, &
        density_orthopoly_results, density_orthopoly_selection, orthopoly_vander
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: bases(5)=[character(len=16) :: &
        'fourier','fourier2','legendre','chebyshev','hermite']
    type(density_orthopoly_results) :: fit, other
    type(density_orthopoly_selection) :: sel
    integer :: u,nfit,nsel,ic,kind,idx,m,clip,norm,n,nq,explicit,mt,st,lo,hi,best,checks,i,j
    real(dp) :: lim(2),stats(5),maxerr,pi,nan,delta
    real(dp), allocatable :: x(:),q(:),c(:),ref(:),trunc(:),pred(:),v(:,:),scores(:),p2(:),grid(:)
    character(len=512) :: file
    checks=0
    maxerr=0.0_dp
    pi=acos(-1.0_dp)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    file='test/fixtures/density_orthopoly_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) nfit,nsel
    do ic=1,nfit
        read(u,*) kind,idx,m,clip,norm,n,nq,explicit,mt
        kind=kind+1
        allocate(x(n),q(nq),c(m),ref(nq),trunc(nq))
        read(u,*) x
        read(u,*) lim
        read(u,*) q
        read(u,*) c
        read(u,*) stats
        read(u,*) ref
        read(u,*) trunc
        if (explicit==1) then
            fit=density_orthopoly_fit(x,m,bases(kind),limits=lim,nonnegative=clip==1,normalize=norm==1)
        else
            fit=density_orthopoly_fit(x,m,bases(kind),nonnegative=clip==1,normalize=norm==1)
        end if
        if (fit%status/=0) then
            print *,ic,kind,idx,m,clip,norm,trim(fit%message)
            error stop 'Fit failed'
        end if
        call compare('limits',fit%limits,lim)
        call compare('coefficients',fit%coeffs,c)
        call compare('summary',[fit%raw_mass,fit%mass_before_normalization,fit%normalization_factor, &
            fit%integral,fit%lscv],stats)
        call fit%evaluate(q,pred,st)
        if (st/=0) error stop 'Evaluation failed'
        call compare('density',pred,ref)
        if (clip==1 .and. any(pred<0.0_dp)) error stop 'Negative clipped density'
        if (pred(1)/=0.0_dp .or. pred(nq)/=0.0_dp) error stop 'Nonzero outside support'
        call fit%evaluate(q,pred,st,order=mt)
        if (st/=0) error stop 'Truncated evaluation failed'
        call compare('truncated density',pred,trunc)
        deallocate(x,q,c,ref,trunc)
    end do
    do ic=1,nsel
        read(u,*) kind,idx,lo,hi,clip,n,nq,explicit,best
        kind=kind+1
        allocate(x(n),q(nq),scores(hi-lo+1),c(best),ref(nq))
        read(u,*) x
        read(u,*) lim
        read(u,*) q
        read(u,*) scores
        read(u,*) c
        read(u,*) ref
        if (explicit==1) then
            sel=density_orthopoly_select(x,hi,lo,bases(kind),limits=lim,nonnegative=clip==1)
        else
            sel=density_orthopoly_select(x,hi,lo,bases(kind),nonnegative=clip==1)
        end if
        if (sel%status/=0 .or. sel%best_order/=best) then
            print *,ic,kind,idx,lo,hi,clip,best,sel%best_order,trim(sel%message)
            error stop 'Selection failed'
        end if
        if (any(sel%orders/=[(i,i=lo,hi)])) error stop 'Order grid'
        call compare('CV scores',sel%scores,scores)
        call compare('selected coeffs',sel%fit%coeffs,c)
        call sel%fit%evaluate(q,pred,st)
        if (st/=0) error stop 'Selected evaluation failed'
        call compare('selected density',pred,ref)
        deallocate(x,q,scores,c,ref)
    end do
    close(u)

    ! Permutation and affine change-of-units invariance, default and explicit
    ! bounds, high-order stability, clipping, and invalid inputs.
    x=[-1.2_dp,-0.9_dp,-0.3_dp,0.0_dp,0.2_dp,0.7_dp,1.4_dp,1.4_dp]
    q=[-2.0_dp,-1.5_dp,-0.5_dp,0.0_dp,0.45_dp,1.0_dp,2.0_dp]
    lim=[-2.5_dp,2.5_dp]
    do j=1,5
        fit=density_orthopoly_fit(x,64,bases(j),limits=lim,nonnegative=.true.)
        other=density_orthopoly_fit(x(size(x):1:-1),64,bases(j),limits=lim,nonnegative=.true.)
        if (fit%status/=0 .or. other%status/=0) error stop 'High-order fit'
        call fit%evaluate(q,pred,st)
        if (st/=0) error stop 'High-order evaluation'
        call other%evaluate(q,p2,st)
        if (st/=0) error stop 'Permuted evaluation'
        call compare('permutation',pred,p2)
        other=density_orthopoly_fit(5.0_dp*x+10.0_dp,64,bases(j),limits=5.0_dp*lim+10.0_dp,nonnegative=.true.)
        if (other%status/=0) error stop 'Affine fit'
        call other%evaluate(5.0_dp*q+10.0_dp,p2,st)
        if (st/=0) error stop 'Affine evaluation'
        call compare('density transformation',pred,5.0_dp*p2)
        call compare('CV transformation',[fit%lscv],[5.0_dp*other%lscv])
        call compare('mass transformation',[fit%raw_mass],[other%raw_mass])
        ! Independent midpoint integration of the fitted PDF in a smooth
        ! coordinate for Chebyshev, avoiding endpoint singularities.
        allocate(grid(20000))
        do i=1,size(grid)
            delta=(real(i,dp)-0.5_dp)/real(size(grid),dp)
            if (j==4) then
                grid(i)=0.5_dp*sum(lim)+0.5_dp*(lim(2)-lim(1))*cos(pi*delta)
            else
                grid(i)=lim(1)+(lim(2)-lim(1))*delta
            end if
        end do
        call fit%evaluate(grid,pred,st)
        if (st/=0 .or. any(pred<0.0_dp)) error stop 'Dense PDF evaluation'
        if (j==4) then
            do i=1,size(grid)
                delta=(real(i,dp)-0.5_dp)/real(size(grid),dp)
                pred(i)=pred(i)*0.5_dp*pi*(lim(2)-lim(1))*sin(pi*delta)
            end do
            if (abs(sum(pred)/real(size(grid),dp)-1.0_dp)>1.0e-5_dp) error stop 'Chebyshev mass check'
        else
            if (abs(sum(pred)*(lim(2)-lim(1))/real(size(grid),dp)-1.0_dp)>1.0e-5_dp) error stop 'Mass check'
        end if
        deallocate(grid)
        call orthopoly_vander([sum(fit%domain)*0.5_dp],256,bases(j),v,st)
        if (st/=0 .or. size(v,2)/=256) error stop 'Maximum basis order'
        if (.not.all(ieee_is_finite(v))) error stop 'Nonfinite high-order basis'
    end do
    fit=density_orthopoly_fit(x,1,'fourier',limits=lim)
    call fit%evaluate(q,pred,st)
    if (st/=0) error stop 'Uniform density'
    call compare('uniform',pred,spread(1.0_dp/(lim(2)-lim(1)),1,size(q)))
    call fit%evaluate([real(dp) :: ],pred,st)
    if (st/=0 .or. size(pred)/=0) error stop 'Empty evaluation'
    call fit%evaluate([nan],pred,st)
    if (st==0) error stop 'NaN evaluation accepted'
    call fit%evaluate(q,pred,st,order=2)
    if (st==0) error stop 'Invalid evaluation order accepted'
    fit=density_orthopoly_fit([0.0_dp])
    if (fit%status==0) error stop 'Singleton accepted'
    fit=density_orthopoly_fit([1.0_dp,1.0_dp])
    if (fit%status==0) error stop 'Degenerate automatic range accepted'
    fit=density_orthopoly_fit([1.0_dp,1.0_dp],limits=[0.0_dp,2.0_dp])
    if (fit%status/=0) error stop 'Constant sample with limits rejected'
    fit=density_orthopoly_fit(x,257)
    if (fit%status==0) error stop 'Invalid order accepted'
    fit=density_orthopoly_fit(x,0)
    if (fit%status==0) error stop 'Zero order accepted'
    fit=density_orthopoly_fit(x,basis='nonsense')
    if (fit%status==0) error stop 'Invalid basis accepted'
    fit=density_orthopoly_fit(x,limits=[2.0_dp,-2.0_dp])
    if (fit%status==0) error stop 'Reversed limits accepted'
    fit=density_orthopoly_fit(x,limits=[-1.0_dp,2.0_dp])
    if (fit%status==0) error stop 'Out-of-support observation accepted'
    fit=density_orthopoly_fit(x,offsetfactor=-0.5_dp)
    if (fit%status==0) error stop 'Negative padding accepted'
    fit=density_orthopoly_fit([nan,0.0_dp])
    if (fit%status==0) error stop 'NaN sample accepted'
    fit=density_orthopoly_fit(x,basis='chebyshev',offsetfactor=0.0_dp)
    if (fit%status==0) error stop 'Chebyshev boundary accepted'
    call orthopoly_vander([-1.0_dp,0.0_dp],5,'chebyshev',v,st)
    if (st==0) error stop 'Chebyshev singular basis accepted'
    sel=density_orthopoly_select(x,max_order=3,min_order=4)
    if (sel%status==0) error stop 'Invalid selection interval accepted'
    sel=density_orthopoly_select(x)
    if (sel%status/=0) error stop 'Default selection failed'
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',nfit,' fixed fits, ',nsel, &
        ' order selections, ',checks,' comparisons, maximum scaled error ',maxerr
contains
    subroutine compare(label,a,b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'Comparison size mismatch'
        if (.not.all(ieee_is_finite(a))) error stop 'Nonfinite comparison'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        checks=checks+size(a)
        maxerr=max(maxerr,err)
        if (err>2.0e-8_dp) then
            print *,ic,kind,idx,trim(label),err
            i=maxloc(abs(a-b)/(1.0_dp+abs(b)),dim=1)
            print *,i,a(i),b(i)
            error stop 'Numerical comparison failed'
        end if
    end subroutine compare
end program test_density_orthopoly
