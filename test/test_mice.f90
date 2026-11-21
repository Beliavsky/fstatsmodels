! SPDX-License-Identifier: MIT
program test_mice
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_mice, only : mice_data, mice_ols_results, mice_pooled_results, &
        mice_initialize, mice_ols, mice_pool, mice_fit
    implicit none
    integer, parameter :: dp = real64
    type(mice_data) :: imp, imp2
    type(mice_ols_results) :: fit
    type(mice_pooled_results) :: pooled
    real(dp), allocatable :: x(:,:), expected(:,:), coeff(:), covariance(:,:), &
        params(:,:), cov(:,:,:), pool_b(:), pool_cov(:,:), fmi(:), pvalue_ref(:), ci_ref(:,:)
    integer, allocatable :: order(:), predictors(:)
    logical, allocatable :: predmask(:,:)
    character(len=400) :: line
    integer :: unit,ncases,c,n,p,i,j,k,nvalid,nsweep,norder,n_p,m,ic
    real(dp) :: scaleref, maxerr, nan, val
    real(dp) :: rnd(96,4)

    maxerr = 0.0_dp
    nan = ieee_value(0.0_dp,ieee_quiet_nan)

    open(newunit=unit,file='test/fixtures/mice_initial_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) n,p
        allocate(x(n,p))
        do i=1,n
            read(unit,*) x(i,:)
        end do
        read(unit,*) nvalid,norder
        allocate(expected(nvalid,p),order(norder))
        do i=1,nvalid
            read(unit,*) expected(i,:)
        end do
        read(unit,*) order
        imp=mice_initialize(x,seed=17)
        call check(imp%status == 0, 'initialization '//imp%message,c)
        call check(size(imp%values,1)==nvalid,'dropped all-NaN row count',c)
        call check(size(imp%update_order)==norder,'number of columns to update',c)
        call check(all(imp%update_order==order),'imputation column order',c)
        call compare(imp%values,expected,1.0e-12_dp,'initial donor values',c,maxerr)
        deallocate(x,expected,order)
    end do
    close(unit)
    print '(a,i0,a)', 'MICE initialization: ',ncases,' statsmodels references passed'

    open(newunit=unit,file='test/fixtures/mice_fixed_pmm_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) n,p,nsweep,nvalid
        allocate(x(n,p),expected(nvalid,p))
        do i=1,n
            read(unit,*) x(i,:)
        end do
        do i=1,nvalid
            read(unit,*) expected(i,:)
        end do
        imp=mice_initialize(x,seed=27,k_pmm=1,perturbation='fixed')
        call check(imp%status==0,'fixed PMM initialize',c)
        call imp%update_all(nsweep)
        call check(imp%status==0,'fixed PMM update '//imp%message,c)
        call compare(imp%values,expected,1.0e-11_dp,'fixed PMM values',c,maxerr)
        call check(imp%sweeps==nsweep,'fixed PMM sweep count',c)
        deallocate(x,expected)
    end do
    close(unit)
    print '(a,i0,a)', 'MICE k=1 fixed-PMM: ',ncases,' statsmodels references passed'

    open(newunit=unit,file='test/fixtures/mice_custom_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) n,p,nsweep
        allocate(x(n,p),expected(n,p),predmask(p,2))
        predmask=.false.
        do j=1,2
            read(unit,'(a)') line
            read(line,*) ic, n_p
            call check(ic==j,'Custom predictor target index',c)
            allocate(predictors(n_p))
            read(line,*) ic, k, predictors
            call check(k==n_p,'Custom predictor counts',c)
            predmask(predictors,j)=.true.
            deallocate(predictors)
        end do
        do i=1,n
            read(unit,*) x(i,:)
        end do
        do i=1,n
            read(unit,*) expected(i,:)
        end do
        imp=mice_initialize(x,seed=27,k_pmm=1,perturbation='fixed')
        call check(imp%status==0,'Custom predictor initialize',c)
        do j=1,2
            call imp%set_predictors(j,pack([(i,i=1,p)],predmask(:,j)))
        end do
        call check(imp%status==0,'Custom predictor configuration',c)
        call imp%update_all(nsweep)
        call check(imp%status==0,'Custom predictor PMM '//imp%message,c)
        call compare(imp%values,expected,1.0e-11_dp,'Custom predictor PMM',c,maxerr)
        deallocate(x,expected,predmask)
    end do
    close(unit)
    print '(a,i0,a)', 'MICE custom conditional regressions: ',ncases,' statsmodels references passed'

    open(newunit=unit,file='test/fixtures/mice_ols_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) n,p,n_p,ic
        allocate(predictors(n_p),x(n,p))
        read(unit,*) predictors
        do i=1,n
            read(unit,*) x(i,:)
        end do
        k=n_p+ic
        allocate(coeff(k),covariance(k,k))
        read(unit,*) coeff
        do i=1,k
            read(unit,*) covariance(i,:)
        end do
        read(unit,*) scaleref
        fit=mice_ols(x,1,predictors,add_intercept=(ic/=0))
        call check(fit%status==0,'OLS '//fit%message,c)
        call compare1(fit%params,coeff,1.0e-10_dp,'OLS coefficients',c,maxerr)
        call compare(fit%covariance,covariance,1.0e-10_dp,'OLS covariance',c,maxerr)
        val=abs(fit%scale-scaleref)
        call check(val<1.0e-10_dp*(1+abs(scaleref)),'OLS residual variance',c)
        maxerr=max(maxerr,val/(1+abs(scaleref)))
        deallocate(x,predictors,coeff,covariance)
    end do
    close(unit)
    print '(a,i0,a)', 'MICE analysis OLS: ',ncases,' statsmodels references passed'

    open(newunit=unit,file='test/fixtures/mice_pool_reference.txt',status='old',action='read')
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) k,m
        allocate(params(k,m),cov(k,k,m),pool_b(k),pool_cov(k,k),fmi(k),pvalue_ref(k),ci_ref(k,2))
        do i=1,k
            read(unit,*) params(i,:)
        end do
        do j=1,m
            do i=1,k
                read(unit,*) cov(i,:,j)
            end do
        end do
        read(unit,*) pool_b
        do i=1,k
            read(unit,*) pool_cov(i,:)
        end do
        read(unit,*) fmi
        read(unit,*) pvalue_ref
        do i=1,k
            read(unit,*) ci_ref(i,:)
        end do
        pooled=mice_pool(params,cov)
        call check(pooled%status==0,'Rubin pooling '//pooled%message,c)
        call compare1(pooled%params,pool_b,2.0e-12_dp,'Rubin coefficients',c,maxerr)
        call compare(pooled%covariance,pool_cov,2.0e-12_dp,'Rubin covariance',c,maxerr)
        call compare1(pooled%fraction_missing,fmi,2.0e-12_dp,'Rubin FMI',c,maxerr)
        call compare1(pooled%pvalues,pvalue_ref,2.0e-12_dp,'Rubin p-values',c,maxerr)
        call compare(pooled%ci95,ci_ref,2.0e-12_dp,'Rubin 95% intervals',c,maxerr)
        deallocate(params,cov,pool_b,pool_cov,fmi,pvalue_ref,ci_ref)
    end do
    close(unit)
    print '(a,i0,a)', 'MICE Rubin pooling: ',ncases,' statsmodels references passed'

    ! Stochastic smoke tests, donor provenance, and seeded reproducibility.
    do i=1,96
        rnd(i,1)=0.7_dp + 0.11_dp*real(i,dp) + sin(0.3_dp*real(i,dp))
        rnd(i,2)=cos(0.12_dp*real(i,dp)) + 0.012_dp*real(i,dp)
        rnd(i,3)=sin(0.24_dp*real(i,dp)) + 0.02_dp*real(i,dp)
        rnd(i,4)=rnd(i,1)+0.8_dp*rnd(i,2)-0.5_dp*rnd(i,3)+0.4_dp*sin(0.91_dp*real(i,dp))
    end do
    allocate(x(96,4))
    x=rnd
    do i=1,96
        if (mod(i,7)==0) x(i,1)=nan
        if (mod(i,5)==1) x(i,2)=nan
        if (mod(i,8)==1) x(i,3)=nan
        if (mod(i,11)==3) x(i,4)=nan
    end do
    imp=mice_initialize(x,seed=2468,k_pmm=5,perturbation='gaussian')
    imp2=mice_initialize(x,seed=2468,k_pmm=5,perturbation='gaussian')
    call check(imp%status==0 .and. imp2%status==0,'Gaussian PMM initialize',0)
    call imp%update_all(5)
    call imp2%update_all(5)
    call check(imp%status==0,'Gaussian PMM update '//imp%message,0)
    call check(imp2%status==0,'Gaussian PMM replicated update',0)
    call check(all(abs(imp%values-imp2%values)<=tiny(1.0_dp)),'Deterministic same-seed results',0)
    call donor_check(x,imp,0)
    imp=mice_initialize(x,seed=99,k_pmm=5,perturbation='bootstrap')
    call imp%update_all(5)
    call check(imp%status==0,'Bootstrap PMM '//imp%message,0)
    call donor_check(x,imp,0)
    imp=mice_initialize(x,seed=12345,k_pmm=6,perturbation='gaussian')
    pooled=mice_fit(imp,4,[1,2,3],n_burnin=4,n_imputations=8,n_skip=1)
    call check(pooled%status==0,'End-to-end pooled MICE '//pooled%message,0)
    call check(imp%sweeps==20,'Expected burn-in plus pooled sweeps',0)
    call check(all(ieee_is_finite(pooled%params)),'Finite pooled parameters',0)
    call check(all(pooled%std_errors>0.0_dp),'Positive pooled standard errors',0)
    call check(all(pooled%fraction_missing>=0.0_dp),'Valid pooled FMI',0)
    call check(any(pooled%fraction_missing>0.0_dp),'Detect imputation uncertainty',0)
    call donor_check(x,imp,0)

    x(:,2)=nan
    imp=mice_initialize(x)
    call check(imp%status/=0,'Reject entirely missing predictor',0)
    imp=mice_initialize(rnd,k_pmm=0)
    call check(imp%status/=0,'Reject zero donor window',0)
    print '(a,es12.4)', 'MICE all reference and invariant tests PASSED; max scaled discrepancy ',maxerr
contains
    subroutine check(ok,label,icase)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        integer, intent(in) :: icase
        if (ok) return
        print '(a,i0,2a)', 'FAILED case ',icase,': ',trim(label)
        error stop 1
    end subroutine check

    subroutine compare(a,b,tol,label,icase,err)
        real(dp), intent(in) :: a(:,:),b(:,:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        integer, intent(in) :: icase
        real(dp), intent(inout) :: err
        real(dp) :: discrepancy
        call check(all(shape(a)==shape(b)),label//' shapes',icase)
        discrepancy=maxval(abs(a-b)/(1.0_dp+abs(b)))
        err=max(err,discrepancy)
        call check(discrepancy<=tol,label,icase)
    end subroutine compare

    subroutine compare1(a,b,tol,label,icase,err)
        real(dp), intent(in) :: a(:),b(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        integer, intent(in) :: icase
        real(dp), intent(inout) :: err
        real(dp) :: discrepancy
        call check(size(a)==size(b),label//' shapes',icase)
        discrepancy=maxval(abs(a-b)/(1.0_dp+abs(b)))
        err=max(err,discrepancy)
        call check(discrepancy<=tol,label,icase)
    end subroutine compare1

    subroutine donor_check(raw, imputed, icase)
        real(dp), intent(in) :: raw(:,:)
        type(mice_data), intent(in) :: imputed
        integer, intent(in) :: icase
        integer :: h,j,i
        logical :: found
        do j=1,size(raw,2)
            do i=1,size(raw,1)
                if (.not. ieee_is_finite(raw(i,j))) then
                    found=.false.
                    do h=1,size(raw,1)
                        if (.not. ieee_is_finite(raw(h,j))) cycle
                        if (abs(imputed%values(i,j)-raw(h,j))<=tiny(1.0_dp)) found=.true.
                    end do
                    call check(found,'PMM imputations must be observed donor values',icase)
                else
                    call check(abs(imputed%values(i,j)-raw(i,j))<=tiny(1.0_dp),'Never overwrite observed data',icase)
                end if
            end do
        end do
    end subroutine donor_check
end program test_mice
