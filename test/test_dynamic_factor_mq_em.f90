! SPDX-License-Identifier: MIT
program test_dynamic_factor_mq_em
    !! Restricted EM maximum likelihood versus independent SciPy optimize.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_fit, dynamic_factor_mq_results
    implicit none
    integer, parameter :: dp=real64
    character(len=40), parameter :: names(5)=[character(len=40) :: &
        'mq_2m1q','mq_missing','mq_white_errors','mq_var3','mq_ragged']
    integer :: j,u,nt,n,nm,m,p,ar1,steps,known
    real(dp), allocatable :: y(:,:),load(:,:),ar(:,:,:),fcov(:,:),rho(:),baseline(:),refv(:)
    real(dp) :: expected_llf,difference
    type(dynamic_factor_mq_results) :: fit,init
    do j=1,size(names)
        open(newunit=u,file='test/data/dynamic_factor_mq_'//trim(names(j))//'.txt',status='old')
        read(u,*) nt,n,nm,m,p,ar1,steps,known
        allocate(y(nt,n),load(n,m),ar(m,m,p),fcov(m,m),rho(n),baseline(n),refv(n))
        read(u,*) y
        read(u,*) load
        read(u,*) ar
        read(u,*) fcov
        read(u,*) rho
        read(u,*) baseline
        close(u)
        open(newunit=u,file='test/data/dynamic_factor_mq_ml_'//trim(names(j))//'.txt',status='old')
        read(u,*) expected_llf
        read(u,*) refv
        close(u)
        init=dynamic_factor_mq_fit(y,nm,k_factors=m,factor_order=p, &
            loadings=load,factor_ar=ar,factor_cov=fcov,idiosyncratic_ar=rho, &
            idiosyncratic_var=baseline,idiosyncratic_ar1=ar1==1,optimized=.false.)
        fit=dynamic_factor_mq_fit(y,nm,k_factors=m,factor_order=p, &
            loadings=load,factor_ar=ar,factor_cov=fcov,idiosyncratic_ar=rho, &
            idiosyncratic_ar1=ar1==1,max_iter=150,tol=1.0e-7_dp)
        if (init%status/=0.or.fit%status/=0) then
            print '(3a)',trim(names(j)),' ',trim(fit%message)
            error stop 'Restricted DynamicFactorMQ EM evaluation failed'
        end if
        if (.not.fit%converged) error stop 'Restricted DynamicFactorMQ EM did not converge'
        difference=abs(fit%llf-expected_llf)
        if (difference>0.08_dp) then
            print '(a,3(1x,f15.7))',trim(names(j)),fit%llf,expected_llf,difference
            error stop 'DynamicFactorMQ EM too far from independent SciPy optimum'
        end if
        if (fit%llf<init%llf-1.0e-6_dp) error stop 'EM reduced the initial likelihood'
        if (.not.all(ieee_is_finite(fit%idiosyncratic_var))) error stop 'Nonfinite EM variance'
        if (maxval(abs(fit%idiosyncratic_var-refv))>0.016_dp) then
            error stop 'DynamicFactorMQ EM variance differs from independent optimum'
        end if
        print '(a,2(1x,f15.7),1x,i0)',trim(names(j)),fit%llf,expected_llf,fit%iterations
        deallocate(y,load,ar,fcov,rho,baseline,refv)
    end do
    call check_full_em()
    print '(a)', 'DynamicFactorMQ: 5 independent restricted EM likelihood comparisons passed'
contains
    subroutine check_full_em()
        !! Unrestricted EM must update all parameter groups and improve likelihood.
        type(dynamic_factor_mq_results) :: initial,final
        real(dp), allocatable :: y(:,:)
        integer :: nt,n,nm,m,p,ar1,steps,known,u
        open(newunit=u,file='test/data/dynamic_factor_mq_mq_2m1q.txt',status='old')
        read(u,*) nt,n,nm,m,p,ar1,steps,known
        allocate(y(nt,n))
        read(u,*) y
        close(u)
        initial=dynamic_factor_mq_fit(y,nm,optimized=.false.)
        final=dynamic_factor_mq_fit(y,nm,max_iter=35,tol=1.0e-7_dp)
        if (initial%status/=0.or.final%status/=0) error stop 'Unrestricted EM fit failed'
        if (final%llf<initial%llf+1.0_dp) error stop 'Unrestricted EM did not improve likelihood'
        if (final%iterations<2) error stop 'Unrestricted EM stopped prematurely'
        print '(a,2(1x,f15.7))','Full EM initial and improved log likelihood:',initial%llf,final%llf
    end subroutine check_full_em
end program test_dynamic_factor_mq_em
