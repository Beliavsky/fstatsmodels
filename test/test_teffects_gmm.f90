! SPDX-License-Identifier: MIT
program test_teffects_gmm
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels, only: teffects_fit, treatment_effects_results
    implicit none
    type(treatment_effects_results) :: fit,point
    real(dp), allocatable :: x(:,:), z(:,:), y(:), p(:)
    integer, allocatable :: t(:)
    real(dp) :: tr,eff(3),cov(3,3),sd(3),zz(3),pv(3),ci(2,3), got(3,2),errmax
    integer :: u,n,k,q,ncases,ic,i,j,m,grp,fitted,checks
    character(len=512) :: path
    character(len=16),parameter :: methods(11)=[character(len=16):: &
        'ipw','ipw','ipw','ra','ra','ra','aipw','aipw_wls','ipw_ra','ipw_ra','ipw_ra']
    integer, parameter :: groups(11)=[-1,0,1,-1,0,1,-1,-1,-1,0,1]
    path='test/fixtures/teffects_gmm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0; errmax=0.0_dp
    do ic=1,ncases
        read(u,*) n,k,q
        allocate(x(n,k),z(n,q),y(n),p(n),t(n))
        do i=1,n
            read(u,*) y(i),tr,x(i,:),z(i,:),p(i)
            t(i)=nint(tr)
        end do
        do fitted=0,1
            do m=1,11
                grp=groups(m)
                read(u,*) eff
                read(u,*) cov
                read(u,*) sd
                read(u,*) zz
                read(u,*) pv
                read(u,*) ci
                if (fitted==0) then
                    fit=teffects_fit(y,x,t,methods(m),propensity=p,effect_group=grp)
                else
                    fit=teffects_fit(y,x,t,methods(m),propensity_exog=z,effect_group=grp)
                end if
                if (fit%status/=0.or..not.fit%inference_valid) then
                    print *,ic,m,fitted,trim(fit%message),' / ',trim(fit%inference_message)
                    error stop 'Fit or inference failed'
                end if
                if (fit%fitted_propensity.neqv.(fitted==1.and.methods(m)/='ra')) error stop 'propensity flag'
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
                call check(fit%ate,eff(1)); call check(fit%pom0,eff(2)); call check(fit%pom1,eff(3))
                do j=1,3
                    call check(fit%cov_params(1,j),fit%cov_params(3,j)-fit%cov_params(2,j))
                end do
                if (ic==1) then
                    point=teffects_fit(y,x,t,methods(m),propensity=p,effect_group=grp,inference=.false.)
                    if (point%status/=0.or.point%inference_valid.or.allocated(point%cov_params)) &
                        error stop 'Point-only interface'
                    if (.not.all(ieee_is_nan(point%conf_int()))) error stop 'No inference CI'
                    if (.not.all(ieee_is_nan(fit%conf_int(alpha=0.0_dp)))) error stop 'Invalid alpha'
                end if
            end do
        end do
        deallocate(x,z,y,p,t)
    end do
    close(u)
    ! Exact intercept-only group means; known propensities and RA agree even
    ! though the full stacked moment covariance is singular.
    allocate(y(100000),x(100000,1),p(100000),t(100000))
    do i=1,size(y)
        t(i)=mod(i,2)
        y(i)=3.0_dp+real(t(i),dp)*2.0_dp+real(mod((i-1)/2,2),dp)*2.0_dp-1.0_dp
    end do
    x=1.0_dp; p=0.5_dp
    fit=teffects_fit(y,x,t,'aipw',propensity=p)
    if (.not.fit%inference_valid) error stop 'Large sample inference failed'
    call check(fit%ate,2.0_dp); call check(fit%pom0,3.0_dp); call check(fit%pom1,5.0_dp)
    call check(fit%cov_params(1,1),4.0_dp/size(y)); call check(fit%cov_params(2,2),2.0_dp/size(y))
    call check(fit%cov_params(3,3),2.0_dp/size(y)); call check(fit%cov_params(2,3),0.0_dp)
    fit=teffects_fit(y,x,t,'ra')
    if (.not.fit%inference_valid) error stop 'Singular moment covariance in intercept-only RA'
    call check(fit%cov_params(1,1),4.0_dp/size(y))
    call check(fit%cov_params(2,2),2.0_dp/size(y))
    call check(fit%cov_params(3,3),2.0_dp/size(y))
    call check(fit%cov_params(2,3),0.0_dp)
    y=0.0_dp
    fit=teffects_fit(y,x,t,'ra')
    if (.not.fit%inference_valid) error stop 'Zero outcome RA failed'
    if (any(fit%cov_params/=0.0_dp)) error stop 'Zero outcome covariance'
    if (.not.all(ieee_is_nan(fit%zvalues))) error stop 'Zero standard errors z statistic'
    print '(a,i0,a,i0,a,es14.6)',  'PASS joint GMM: datasets=',ncases, ', comparisons=',checks, &
        ', max scaled discrepancy=',errmax
contains
    subroutine check(a,b)
        real(dp), intent(in) :: a,b
        real(dp) :: e
        e=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        checks=checks+1
        errmax=max(errmax,e)
        if (.not.(e<=2.0e-7_dp)) then
            print *,ic,m,fitted,a,b,e
            error stop 'Joint GMM mismatch'
        end if
    end subroutine check
end program test_teffects_gmm
