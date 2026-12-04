! SPDX-License-Identifier: MIT
program test_teffects_probit
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: teffects_fit, treatment_effects_results, te_overlap_results, te_balance_results
    implicit none
    type(treatment_effects_results) :: fit, point
    type(te_overlap_results) :: ov
    type(te_balance_results) :: bal
    real(dp), allocatable :: y(:), x(:,:), z(:,:), raw(:), beta(:), p(:), scale(:)
    integer, allocatable :: t(:)
    real(dp) :: bounds(2), eff(3), cov(3,3), sd(3), zz(3), pv(3), ci(2,3), got(3,2), tr, errmax, errp
    integer :: n,k,q,ncases,u,ic,clip,m,grp,i,j,checks
    character(len=512) :: path
    character(len=16), parameter :: methods(5)=[character(len=16)::'ipw','ra','aipw','aipw_wls','ipw_ra']
    path='test/fixtures/teffects_probit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0; errmax=0.0_dp; errp=0.0_dp
    do ic=1,ncases
        read(u,*) n,k,q
        allocate(y(n),x(n,k),z(n,q),raw(n),beta(q),t(n))
        read(u,*) bounds
        read(u,*) beta
        do i=1,n
            read(u,*) y(i),tr,x(i,:),z(i,:),raw(i)
            t(i)=nint(tr)
        end do
        scale=maxval(abs(z),dim=1)
        do clip=0,1
            do m=1,5
                do grp=-1,1
                    read(u,*) eff
                    read(u,*) cov
                    read(u,*) sd
                    read(u,*) zz
                    read(u,*) pv
                    read(u,*) ci
                    if (clip==0) then
                        fit=teffects_fit(y,x,t,methods(m),propensity_exog=z,effect_group=grp,selection_model='probit')
                        p=raw
                    else
                        fit=teffects_fit(y,x,t,methods(m),propensity_exog=z,effect_group=grp, &
                            ps_bounds=bounds,selection_model='probit')
                        p=max(bounds(1),min(bounds(2),raw))
                    end if
                    if (fit%status/=0.or..not.fit%inference_valid) then
                        print *,ic,clip,m,grp,trim(fit%message),' / ',trim(fit%inference_message)
                        error stop 'Fit or inference failed'
                    end if
                    if (m/=2) then
                        if (.not.fit%fitted_propensity.or.fit%selection_model/='probit') error stop 'Probit flag'
                        errp=max(errp,maxval(abs(fit%propensity_raw-raw)))
                        call check(maxval(abs(fit%propensity_raw-raw)),0.0_dp)
                        call check(maxval(abs(fit%propensity-p)),0.0_dp)
                        do j=1,q
                            call check(fit%propensity_params(j)*scale(j),beta(j)*scale(j))
                        end do
                        if (clip==1) then
                            if (fit%n_clipped_lower/=count(raw<bounds(1))) error stop 'Lower count'
                            if (fit%n_clipped_upper/=count(raw>bounds(2))) error stop 'Upper count'
                        end if
                    else
                        if (fit%fitted_propensity.or.fit%selection_model/='') error stop 'RA flag'
                    end if
                    call check(fit%ate,eff(1)); call check(fit%pom0,eff(2)); call check(fit%pom1,eff(3))
                    got=fit%conf_int()
                    do i=1,3
                        call check(fit%bse(i),sd(i)); call check(fit%zvalues(i),zz(i)); call check(fit%pvalues(i),pv(i))
                        do j=1,3
                            call check(fit%cov_params(i,j),cov(i,j))
                        end do
                        do j=1,2
                            call check(got(i,j),ci(j,i))
                        end do
                    end do
                end do
            end do
        end do
        if (ic==2) then
            point=teffects_fit(y,x,t,'aipw',propensity_exog=z,selection_model='PROBIT',inference=.false.)
            if (point%status/=0.or.point%inference_valid.or.allocated(point%cov_params)) error stop 'Point-only fit'
            ov=point%overlap_summary(); bal=point%balance_table()
            if (ov%status/=0.or.bal%status/=0) error stop 'Probit diagnostics'
            fit=teffects_fit(y,x,t,'ipw',propensity=raw,selection_model='probit')
            if (.not.fit%inference_valid.or.fit%fitted_propensity.or.fit%selection_model/='supplied') &
                error stop 'Supplied probabilities'
            fit=teffects_fit(y,x,t,'ipw',propensity_exog=z,selection_model='invalid')
            if (fit%status==0) error stop 'Invalid selection model'
            fit=teffects_fit(y,x,t,'ipw',propensity_exog=z,selection_model='logit')
            point=teffects_fit(y,x,t,'ipw',propensity_exog=z)
            if (.not.fit%inference_valid.or..not.point%inference_valid) error stop 'Logit default'
            call check(fit%ate,point%ate)
            fit=teffects_fit(y,x,t,'ipw',propensity_exog=z,selection_model='probit')
            tr=minval(fit%propensity)
            fit=teffects_fit(y,x,t,'ipw',propensity_exog=z,selection_model='probit',ps_bounds=[tr,0.99999_dp])
            if (fit%status/=0.or.fit%inference_valid) error stop 'Clipping boundary'
            fit=teffects_fit(y,x,t,'ipw',propensity_exog=spread(z(:,1),2,2),selection_model='probit')
            if (fit%status==0) error stop 'Rank deficient Probit'
        end if
        deallocate(y,x,z,raw,beta,t)
    end do
    close(u)
    allocate(y(100000),x(100000,1),t(100000))
    x=1.0_dp
    do i=1,size(y)
        t(i)=mod(i,2)
        y(i)=3.0_dp+2.0_dp*real(t(i),dp)+real(mod((i-1)/2,2),dp)*2.0_dp-1.0_dp
    end do
    fit=teffects_fit(y,x,t,'aipw',propensity_exog=x,selection_model='probit')
    if (.not.fit%inference_valid) error stop 'Large Probit fit failed'
    call check(fit%ate,2.0_dp); call check(fit%pom0,3.0_dp); call check(fit%pom1,5.0_dp)
    call check(fit%cov_params(1,1),4.0_dp/size(y))
    call check(fit%cov_params(2,2),2.0_dp/size(y)); call check(fit%cov_params(3,3),2.0_dp/size(y))
    print '(a,i0,a,i0,a,es14.6,a,es14.6)', 'PASS Probit: datasets=',ncases, ', checks=',checks, &
        ', max scaled discrepancy=',errmax, ', max probability error=',errp
contains
    subroutine check(a,b)
        real(dp), intent(in) :: a,b
        real(dp) :: e
        e=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        checks=checks+1; errmax=max(errmax,e)
        if (.not.(e<=2.0e-7_dp)) then
            print *,ic,clip,m,grp,a,b,e
            error stop 'Probit treatment effects mismatch'
        end if
    end subroutine check
end program test_teffects_probit
