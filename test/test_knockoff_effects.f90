! SPDX-License-Identifier: MIT
program test_knockoff_effects
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_knockoff, only : regression_fdr_fit, regression_fdr_results, &
        knockoff_forward_effects, knockoff_elasticnet_effects, knockoff_effect_results, &
        knockoff_equi_design, knockoff_design_results
    implicit none
    integer, parameter :: dp=real64
    integer :: oldunit, fu, ru,ios,nt,nf,nr,ic,n,p,well,j,k
    integer :: checked, regularized, forward_count
    real(dp) :: max_forward,max_regularized,diff,aa,ae,l1,ar,badnan
    real(dp), allocatable :: x(:,:),y(:),noise(:,:),x1(:,:),x2(:,:),fwd(:),pursuit(:)
    real(dp), allocatable :: w1(:),w2(:),fdr1(:),fdrp1(:),fdr2(:),fdrp2(:)
    real(dp), allocatable :: b_lasso(:),b_enet(:),b_ridge(:),b_vector(:),avec(:)
    real(dp), allocatable :: w_lasso(:),w_enet(:),w_ridge(:),w_vector(:)
    real(dp) :: threshold1(4),threshold2(4)
    type(knockoff_design_results) :: design
    type(knockoff_effect_results) :: direct
    type(regression_fdr_results) :: fitted,bad
    checked=0
    regularized=0
    forward_count=0
    max_forward=0.0_dp
    max_regularized=0.0_dp

    open(newunit=oldunit,file='test/fixtures/knockoff_statsmodels_reference.dat', &
         status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Base knockoff fixture missing'
    open(newunit=fu,file='test/fixtures/knockoff_forward_statsmodels_reference.dat', &
         status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Forward statsmodels fixture missing'
    read(oldunit,*) nt
    read(fu,*) nf
    if (nt/=nf .or. nt<1) error stop 'Forward fixture count mismatch'
    do ic=1,nt
        read(oldunit,*) n,p,well
        read(fu,*) j,k
        if (j/=n .or. k/=p) error stop 'Forward fixture dimensions differ'
        allocate(x(n,p),y(n),noise(n,p),x1(n,p),x2(n,p), &
                 w1(p),w2(p),fdr1(p),fdrp1(p),fdr2(p),fdrp2(p),fwd(p),pursuit(p))
        read(oldunit,*) x
        read(oldunit,*) y
        read(oldunit,*) noise
        read(oldunit,*) x1
        read(oldunit,*) x2
        read(oldunit,*) w1
        read(oldunit,*) w2
        read(oldunit,*) fdr1
        read(oldunit,*) fdrp1
        read(oldunit,*) fdr2
        read(oldunit,*) fdrp2
        read(oldunit,*) threshold1
        read(oldunit,*) threshold2
        read(fu,*) fwd
        read(fu,*) pursuit
        fitted=regression_fdr_fit(y,x,effect='forward',noise=noise)
        if (fitted%status/=0) then
            print *, 'Ordinary forward failed',ic,trim(fitted%message)
            error stop 'Forward effect fit failed'
        end if
        diff=maxval(abs(fitted%stats-fwd))
        if (diff>0.0_dp) then
            print *, 'Forward mismatch case',ic,'expected',fwd,'observed',fitted%stats
            error stop 'Incorrect statsmodels ForwardEffects ranks'
        end if
        if (.not.allocated(fitted%entry_order)) error stop 'Forward entry order unavailable'
        if (size(fitted%entry_order)/=2*p) error stop 'Forward entry order wrong size'
        if (any(fitted%entry_order<1) .or. any(fitted%entry_order>2*p)) &
            error stop 'Forward entry order out of bounds'
        do j=1,2*p
            if (count(fitted%entry_order==j)/=1) error stop 'Forward order not a permutation'
        end do
        fitted=regression_fdr_fit(y,x,effect='forward_pursuit',noise=noise)
        if (fitted%status/=0) error stop 'Forward pursuit fit failed'
        diff=max(diff,maxval(abs(fitted%stats-pursuit)))
        if (diff>0.0_dp) then
            print *, 'Forward pursuit mismatch case',ic,'expected',pursuit,'observed',fitted%stats
            error stop 'Incorrect statsmodels ForwardEffects pursuit ranks'
        end if
        max_forward=max(max_forward,diff)
        direct=knockoff_forward_effects(y,x1,x2,pursuit=.true.)
        if (direct%status/=0) error stop 'Standalone forward effect failed'
        if (any(abs(direct%stats-pursuit)>0.0_dp)) error stop 'Standalone forward pursuit differs'
        forward_count=forward_count+p
        deallocate(x,y,noise,x1,x2,w1,w2,fdr1,fdrp1,fdr2,fdrp2,fwd,pursuit)
    end do
    close(fu)
    close(oldunit)
    print *, 'Direct statsmodels ForwardEffects cases',nf,'feature dimensions',forward_count

    open(newunit=ru,file='test/fixtures/knockoff_regularized_reference.dat', &
         status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Regularized regression fixtures missing'
    read(ru,*) nr
    if (nr<1) error stop 'No regularized cases'
    do ic=1,nr
        read(ru,*) n,p
        allocate(x(n,p),y(n),noise(n,p),b_lasso(2*p),b_enet(2*p), &
                 b_ridge(2*p),b_vector(2*p),avec(2*p))
        allocate(w_lasso(p),w_enet(p),w_ridge(p),w_vector(p))
        read(ru,*) x
        read(ru,*) y
        read(ru,*) noise
        read(ru,*) aa
        read(ru,*) b_lasso
        read(ru,*) w_lasso
        read(ru,*) ae,l1
        read(ru,*) b_enet
        read(ru,*) w_enet
        read(ru,*) ar
        read(ru,*) b_ridge
        read(ru,*) w_ridge
        read(ru,*) avec
        read(ru,*) b_vector
        read(ru,*) w_vector
        fitted=regression_fdr_fit(y,x,effect='lasso',noise=noise,alpha=aa, &
                                  maxiter=20000,tol=1.0e-11_dp)
        call check_coefficients(fitted,b_lasso,w_lasso,ic,'lasso',1.0e-7_dp)
        fitted=regression_fdr_fit(y,x,effect='elastic_net',noise=noise,alpha=ae, &
                                  l1_wt=l1,maxiter=20000,tol=1.0e-11_dp)
        call check_coefficients(fitted,b_enet,w_enet,ic,'elastic_net',1.0e-7_dp)
        fitted=regression_fdr_fit(y,x,effect='ridge',noise=noise,alpha=ar)
        call check_coefficients(fitted,b_ridge,w_ridge,ic,'ridge',1.0e-8_dp)
        fitted=regression_fdr_fit(y,x,effect='ridge',noise=noise,alpha_vector=avec)
        call check_coefficients(fitted,b_vector,w_vector,ic,'vector_ridge',1.0e-8_dp)
        if (ic<=10) then
            design=knockoff_equi_design(x,noise=noise)
            if (design%status/=0) error stop 'Standalone regression design failed'
            direct=knockoff_elasticnet_effects(y,design%exog1,design%exog2, &
                                                alpha=aa,maxiter=20000,tol=1.0e-11_dp)
            if (direct%status/=0) error stop 'Standalone lasso effects failed'
            if (maxval(abs(direct%stats-w_lasso))>1.0e-7_dp) &
                error stop 'Standalone lasso effects differ'
        end if
        regularized=regularized+p
        deallocate(x,y,noise,b_lasso,b_enet,b_ridge,b_vector,avec, &
                   w_lasso,w_enet,w_ridge,w_vector)
    end do
    close(ru)
    print *, 'Independent converged regularized OLS reference cases',nr
    print *, 'Regularized reference feature dimensions',regularized
    print *, 'Maximum absolute/scaled regularized comparison error',max_regularized
    print *, 'Maximum forward selection rank difference',max_forward

    block
        real(dp) :: a(14,2),y0(14),zz(14,2)
        integer :: i
        do i=1,14
            a(i,1)=sin(real(i,dp))
            a(i,2)=cos(real(i,dp))
            zz(i,1)=cos(0.17_dp*real(i,dp))
            zz(i,2)=sin(0.31_dp*real(i,dp))
            y0(i)=real(i,dp)
        end do
        bad=regression_fdr_fit(y0,a,effect='lasso',alpha=-0.1_dp,noise=zz)
        if (bad%status==0) error stop 'Negative penalty accepted'
        bad=regression_fdr_fit(y0,a,effect='elastic_net',alpha=0.1_dp, &
                               l1_wt=-0.3_dp,noise=zz)
        if (bad%status==0) error stop 'Invalid L1 fraction accepted'
        bad=regression_fdr_fit(y0,a,effect='ridge',alpha_vector=[0.1_dp],noise=zz)
        if (bad%status==0) error stop 'Invalid penalty vector accepted'
        bad=regression_fdr_fit(y0,a,effect='correlation',alpha=0.1_dp,noise=zz)
        if (bad%status==0) error stop 'Irrelevant regularization parameter accepted'
        bad=regression_fdr_fit(y0,a,effect='elastic_net',alpha=0.1_dp, &
                               maxiter=0,noise=zz)
        if (bad%status==0) error stop 'Invalid iteration limit accepted'
        badnan=ieee_value(0.0_dp,ieee_quiet_nan)
        bad=regression_fdr_fit(y0,a,effect='elastic_net',alpha=badnan,noise=zz)
        if (bad%status==0) error stop 'NaN regularization parameter accepted'
        direct=knockoff_forward_effects(y0,a,zz(:,1:1))
        if (direct%status==0) error stop 'Mismatched knockoff shape accepted'
        direct=knockoff_elasticnet_effects(y0,a,zz,alpha=0.001_dp, &
                                          maxiter=1,tol=1.0e-20_dp)
        if (direct%status/=4 .or. direct%converged) &
            error stop 'Nonconvergence must be reported explicitly'
        bad=regression_fdr_fit(y0,a,effect='lasso',alpha=0.001_dp, &
                               maxiter=1,tol=1.0e-20_dp,noise=zz)
        if (bad%status/=4 .or. bad%converged) &
            error stop 'Nonconverged FDR fit must report status 4'
        if (.not.allocated(bad%stats)) error stop 'Nonconverged fit discarded its statistics'
    end block
    print *, 'Input validation and nonconvergence diagnostics passed'
contains
    subroutine check_coefficients(fit,b,w,case_number,method,tol)
        type(regression_fdr_results), intent(in) :: fit !! Fitted knockoff result
        real(dp), intent(in) :: b(:)                  !! Reference regression coefficients
        real(dp), intent(in) :: w(:)                  !! Reference signed effects
        integer, intent(in) :: case_number           !! Fixture index
        character(len=*), intent(in) :: method       !! Regression effect method
        real(dp), intent(in) :: tol                   !! Maximum allowed discrepancy
        real(dp) :: d
        if (fit%status/=0) then
            print *, 'Failure for',method,'case',case_number,'status',fit%status,trim(fit%message)
            error stop 'Regularized fit failed'
        end if
        if (.not.fit%converged) error stop 'Regularized fit reported nonconvergence'
        if (.not.allocated(fit%coefficients)) error stop 'Regularized coefficients unavailable'
        d=maxval(abs(fit%coefficients-b)/(1.0_dp+abs(b)))
        d=max(d,maxval(abs(fit%stats-w)/(1.0_dp+abs(w))))
        max_regularized=max(max_regularized,d)
        if (d>tol) then
            print *, 'Coefficient mismatch',method,case_number,'difference',d
            print *, 'expected',b,'observed',fit%coefficients
            error stop 'Regularized regression effects incorrect'
        end if
        if (any(fit%fdr<0.0_dp) .or. any(fit%fdr_plus<0.0_dp)) &
            error stop 'Negative FDR estimates'
        checked=checked+1
    end subroutine check_coefficients
end program test_knockoff_effects
