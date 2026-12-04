! SPDX-License-Identifier: MIT
program test_teffects_targets
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use statsmodels, only: teffects_fit, treatment_effects_results
    implicit none
    type(treatment_effects_results) :: fit, point
    real(dp), allocatable :: y(:), x(:,:), z(:,:), known(:), rawfit(:), raw(:), clipped(:)
    integer, allocatable :: t(:)
    real(dp) :: bounds(2), b(2), eff(3), cov(3,3), sd(3), zz(3), pv(3), ci(2,3), got(3,2)
    real(dp) :: tr, errmax, errclip, nan
    integer :: n,k,q,ncases,u,ic,fitted,clip,m,grp,i,j,checks
    character(len=512) :: path
    character(len=16), parameter :: methods(5)=[character(len=16)::'ipw','ra','aipw','aipw_wls','ipw_ra']
    path='test/fixtures/teffects_targets_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0; errmax=0.0_dp; errclip=0.0_dp
    do ic=1,ncases
        read(u,*) n,k,q
        read(u,*) bounds
        allocate(y(n),x(n,k),z(n,q),known(n),rawfit(n),t(n))
        do i=1,n
            read(u,*) y(i),tr,x(i,:),z(i,:),known(i),rawfit(i)
            t(i)=nint(tr)
        end do
        do fitted=0,1
            raw=known
            if (fitted==1) raw=rawfit
            do clip=0,1
                b=[0.0_dp,1.0_dp]
                if (clip==1) b=bounds
                clipped=max(b(1),min(b(2),raw))
                do m=1,5
                    do grp=-1,1
                        read(u,*) eff
                        read(u,*) cov
                        read(u,*) sd
                        read(u,*) zz
                        read(u,*) pv
                        read(u,*) ci
                        if (fitted==0) then
                            if (clip==0) then
                                fit=teffects_fit(y,x,t,methods(m),propensity=known,effect_group=grp)
                            else
                                fit=teffects_fit(y,x,t,methods(m),propensity=known,effect_group=grp,ps_bounds=b)
                            end if
                        else
                            if (clip==0) then
                                fit=teffects_fit(y,x,t,methods(m),propensity_exog=z,effect_group=grp)
                            else
                                fit=teffects_fit(y,x,t,methods(m),propensity_exog=z,effect_group=grp,ps_bounds=b)
                            end if
                        end if
                        if (fit%status/=0.or..not.fit%inference_valid) then
                            print *,ic,fitted,clip,m,grp,trim(fit%message),' / ',trim(fit%inference_message)
                            error stop 'Fit or inference failed'
                        end if
                        if (m/=2) then
                            call check(maxval(abs(fit%propensity_raw-raw)),0.0_dp)
                            call check(maxval(abs(fit%propensity-clipped)),0.0_dp)
                            if (fit%n_clipped_lower/=count(raw<b(1))) error stop 'Lower count'
                            if (fit%n_clipped_upper/=count(raw>b(2))) error stop 'Upper count'
                        end if
                        call check(fit%ate,eff(1)); call check(fit%pom0,eff(2)); call check(fit%pom1,eff(3))
                        got=fit%conf_int()
                        do i=1,3
                            call check(fit%bse(i),sd(i))
                            call check(fit%zvalues(i),zz(i))
                            call check(fit%pvalues(i),pv(i))
                            do j=1,3
                                call check(fit%cov_params(i,j),cov(i,j))
                            end do
                            do j=1,2
                                call check(got(i,j),ci(j,i))
                            end do
                        end do
                        if ((m==3.or.m==4).and.grp>=0) then
                            tr=sum(y,mask=t==grp)/real(count(t==grp),dp)
                            if (grp==0) then
                                call check(fit%pom0,tr)
                                call check(fit%cov_params(2,2),sum((y-tr)**2,mask=t==grp)/real(count(t==grp),dp)**2)
                            else
                                call check(fit%pom1,tr)
                                call check(fit%cov_params(3,3),sum((y-tr)**2,mask=t==grp)/real(count(t==grp),dp)**2)
                            end if
                        end if
                    end do
                end do
            end do
        end do
        if (ic==1) then
            point=teffects_fit(y,x,t,'aipw',propensity=known,effect_group=1,ps_bounds=bounds,inference=.false.)
            if (point%status/=0.or.point%inference_valid.or.allocated(point%cov_params)) error stop 'Point-only fit'
            known(1)=0.0_dp; known(2)=1.0_dp
            fit=teffects_fit(y,x,t,'aipw_wls',propensity=known,effect_group=0,ps_bounds=bounds)
            if (fit%status/=0.or..not.fit%inference_valid) error stop 'Clipping endpoint probabilities'
            call check(fit%propensity(1),bounds(1)); call check(fit%propensity(2),bounds(2))
            fit=teffects_fit(y,x,t,'ipw',propensity=known)
            if (fit%status==0) error stop 'Unclipped endpoint accepted'
            fit=teffects_fit(y,x,t,'ipw',propensity=known,ps_bounds=[0.0_dp,0.9_dp])
            if (fit%status==0) error stop 'Invalid bounds accepted'
            fit=teffects_fit(y,x,t,'ipw',propensity=known,ps_bounds=[0.8_dp,0.2_dp])
            if (fit%status==0) error stop 'Reversed bounds accepted'
            fit=teffects_fit(y,x,t,'ipw',propensity=known,ps_bounds=[0.1_dp])
            if (fit%status==0) error stop 'Invalid bounds shape accepted'
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            fit=teffects_fit(y,x,t,'ipw',propensity=known,ps_bounds=[nan,0.9_dp])
            if (fit%status==0) error stop 'NaN bounds accepted'
            known(1)=-0.1_dp
            fit=teffects_fit(y,x,t,'ipw',propensity=known,ps_bounds=bounds)
            if (fit%status==0) error stop 'Negative raw probability accepted'
            ! Set a bound exactly at an estimated score: point estimate remains
            ! defined, but the usual derivative-based inference is not regular.
            fit=teffects_fit(y,x,t,'aipw',propensity_exog=z)
            if (fit%status/=0) error stop 'Initial logistic fit failed'
            tr=minval(fit%propensity)
            fit=teffects_fit(y,x,t,'aipw',propensity_exog=z,ps_bounds=[tr,0.99999_dp])
            if (fit%status/=0.or.fit%inference_valid) error stop 'Boundary inference not suppressed'
        end if
        deallocate(y,x,z,known,rawfit,t)
    end do
    close(u)
    allocate(y(100000),x(100000,1),known(100000),t(100000))
    x=1.0_dp; known=0.5_dp
    do i=1,size(y)
        t(i)=mod(i,2)
        y(i)=3.0_dp+2.0_dp*real(t(i),dp)+real(mod((i-1)/2,2),dp)*2.0_dp-1.0_dp
    end do
    do grp=0,1
        fit=teffects_fit(y,x,t,'aipw_wls',propensity=known,effect_group=grp,ps_bounds=[0.2_dp,0.8_dp])
        if (.not.fit%inference_valid) error stop 'Large target fit failed'
        call check(fit%ate,2.0_dp); call check(fit%pom0,3.0_dp); call check(fit%pom1,5.0_dp)
        call check(fit%cov_params(1,1),4.0_dp/size(y))
        call check(fit%cov_params(2,2),2.0_dp/size(y)); call check(fit%cov_params(3,3),2.0_dp/size(y))
    end do
    print '(a,i0,a,i0,a,es14.6,a,es14.6)', 'PASS targets: datasets=',ncases, ', checks=',checks, &
        ', max scaled discrepancy=',errmax, ', clipped=',errclip
contains
    subroutine check(a,b)
        real(dp), intent(in) :: a,b
        real(dp) :: e
        e=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        checks=checks+1
        errmax=max(errmax,e)
        if (clip==1) errclip=max(errclip,e)
        if (.not.(e<=2.0e-7_dp)) then
            print *,ic,fitted,clip,m,grp,a,b,e
            error stop 'Target covariance mismatch'
        end if
    end subroutine check
end program test_teffects_targets
