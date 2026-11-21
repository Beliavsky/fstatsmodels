! SPDX-License-Identifier: MIT
program test_mediation
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_mediation, only : mediation_fit, mediation_results
    implicit none
    integer, parameter :: dp = real64
    integer :: cas,n,ko,km,eo,em,mo,intcol,nref,i,unit,passed,bootunit,nboot,bcas
    real(dp), allocatable :: y(:),med(:),xo(:,:),xm(:,:),refbo(:),refbm(:), &
        refco(:,:),refcm(:,:)
    real(dp) :: refscale, refmean(10), refl(10), refu(10), err_est,err_ci, &
        bootmean(10), bootlow(10), bootup(10), booterr, bootci
    character(len=200) :: file
    character(len=12) :: yf,mf
    type(mediation_results) :: fit,other
    passed=0
    open(newunit=bootunit,file='test/data/mediation_bootstrap_reference.txt',status='old',action='read')
    read(bootunit,*) nboot
    if (nboot/=2) error stop 'Incorrect bootstrap fixture count'
    do cas=1,8
        write(file,'("test/data/mediation_case_",i2.2,".txt")') cas
        open(newunit=unit,file=trim(file),status='old',action='read')
        read(unit,*) n,ko,km,eo,em,mo,intcol,nref
        read(unit,*) yf,mf
        allocate(y(n),med(n),xo(n,ko),xm(n,km),refbo(ko),refbm(km),refco(ko,ko),refcm(km,km))
        do i=1,n
            read(unit,*) y(i),med(i),xo(i,:),xm(i,:)
        end do
        read(unit,*) refbo
        read(unit,*) refbm
        do i=1,ko
            read(unit,*) refco(i,:)
        end do
        do i=1,km
            read(unit,*) refcm(i,:)
        end do
        read(unit,*) refscale
        read(unit,*) refmean
        read(unit,*) refl
        read(unit,*) refu
        close(unit)
        if (intcol>0) then
            fit=mediation_fit(y,med,xo,xm,eo,em,mo, &
                outcome_family=trim(yf),mediator_family=trim(mf), &
                n_rep=1400,seed=77001_int64+int(cas,int64),interaction_col=intcol)
        else
            fit=mediation_fit(y,med,xo,xm,eo,em,mo, &
                outcome_family=trim(yf),mediator_family=trim(mf), &
                n_rep=1400,seed=77001_int64+int(cas,int64))
        end if
        if (fit%status/=0) then
            print *, 'FAIL ',cas,trim(fit%message)
            error stop 'Mediation model fit failed'
        end if
        call assert_close('Outcome params',fit%outcome_params,refbo,1.0e-6_dp)
        call assert_close('Mediator params',fit%mediator_params,refbm,1.0e-6_dp)
        do i=1,ko
            call assert_close('Outcome covariance',fit%outcome_cov(i,:),refco(i,:),1.0e-6_dp)
        end do
        do i=1,km
            call assert_close('Mediator covariance',fit%mediator_cov(i,:),refcm(i,:),1.0e-6_dp)
        end do
        if (abs(fit%mediator_scale-refscale)>1.0e-7_dp) error stop 'Mediator scale mismatch'
        if (fit%n_rep/=1400 .or. .not.all(ieee_is_finite(fit%draws))) error stop 'Invalid simulated draws'
        if (maxval(abs(fit%draws(:,5)-fit%draws(:,8)-fit%draws(:,9)))>1.0e-11_dp) then
            error stop 'Total effect accounting identity failed'
        end if
        if (maxval(abs(fit%draws(:,8)-0.5_dp*(fit%draws(:,1)+fit%draws(:,2))))>1.0e-11_dp) then
            error stop 'ACME accounting identity failed'
        end if
        if (maxval(abs(fit%draws(:,9)-0.5_dp*(fit%draws(:,3)+fit%draws(:,4))))>1.0e-11_dp) then
            error stop 'ADE accounting identity failed'
        end if
        if (intcol==0.and.yf=='gaussian') then
            if (maxval(abs(fit%draws(:,1)-fit%draws(:,2)))>1.0e-11_dp) &
                error stop 'Linear no-interaction ACME differs across treatment'
            if (maxval(abs(fit%draws(:,3)-fit%draws(:,4)))>1.0e-11_dp) &
                error stop 'Linear no-interaction ADE differs across treatment'
            if (mf=='gaussian') then
                if (abs(fit%acme_average-refbo(mo)*refbm(em))>0.14_dp) &
                    error stop 'Linear analytic mediation product mismatch'
            end if
            if (abs(fit%ade_average-refbo(eo))>0.14_dp) &
                error stop 'Linear analytic direct effect mismatch'
        end if
        ! Independent statsmodels simulations use a different PRNG, so
        ! compare the Monte Carlo summaries to a sampling-error tolerance.
        err_est=maxval(abs(fit%estimate([1,2,3,4,5,8,9])-refmean([1,2,3,4,5,8,9])))
        err_ci=maxval(abs(fit%ci_lower([1,2,3,4,5,8,9])-refl([1,2,3,4,5,8,9])))
        err_ci=max(err_ci,maxval(abs(fit%ci_upper([1,2,3,4,5,8,9])-refu([1,2,3,4,5,8,9]))))
        print '(a,i2,5a,f9.5,a,f9.5)', 'Case ',cas,' ',trim(mf),'/',trim(yf), &
            ' max|effect diff| ',err_est,' max|CI diff| ',err_ci
        if (err_est>0.12_dp) error stop 'Excessive difference from statsmodels mediation summary'
        if (err_ci>0.38_dp) error stop 'Excessive difference from statsmodels mediation confidence intervals'
        if (any(fit%ci_upper<fit%ci_lower)) error stop 'Reversed confidence interval'
        if (any(fit%pvalue<0.0_dp.or.fit%pvalue>1.0_dp)) error stop 'Invalid simulation p-values'
        passed=passed+1
        if (cas==1.or.cas==3) then
            read(bootunit,*) bcas
            if (bcas/=cas) error stop 'Unexpected bootstrap fixture case'
            read(bootunit,*) bootmean
            read(bootunit,*) bootlow
            read(bootunit,*) bootup
            other=mediation_fit(y,med,xo,xm,eo,em,mo,method='bootstrap', &
                outcome_family=trim(yf),mediator_family=trim(mf), &
                n_rep=1000,seed=86601_int64+int(cas,int64))
            if (other%status/=0) then
                print *,trim(other%message)
                error stop 'Bootstrap reference case failed to fit'
            end if
            booterr=maxval(abs(other%estimate([1,2,3,4,5,8,9])-bootmean([1,2,3,4,5,8,9])))
            bootci=maxval(abs(other%ci_lower([1,2,3,4,5,8,9])-bootlow([1,2,3,4,5,8,9])))
            bootci=max(bootci,maxval(abs(other%ci_upper([1,2,3,4,5,8,9])-bootup([1,2,3,4,5,8,9]))))
            print '(a,i0,a,f9.5,a,f9.5)', 'Bootstrap ',cas,' max|effect diff| ',booterr,' max|CI diff| ',bootci
            if (booterr>0.14_dp.or.bootci>0.42_dp) error stop 'Bootstrap statsmodels comparison failed'
        end if
        if (cas==1) then
            other=mediation_fit(y,med,xo,xm,eo,em,mo,n_rep=1400,seed=77002_int64)
            if (other%status/=0) error stop 'Reproducible second fit failed'
            if (any(abs(other%draws-fit%draws)>0.0_dp)) error stop 'Same seed did not produce same draws'
            other=mediation_fit(y,med,xo,xm,eo,em,mo,n_rep=170,seed=55_int64,method='bootstrap')
            if (other%status/=0) error stop 'Gaussian bootstrap fit failed'
            if (abs(other%acme_average-refbo(mo)*refbm(em))>0.18_dp) &
                error stop 'Bootstrap ACME differs from analytic expectation'
            if (abs(other%ade_average-refbo(eo))>0.18_dp) &
                error stop 'Bootstrap ADE differs from analytic expectation'
            other=mediation_fit(y,med,xo,xm,eo,em,mo,n_rep=19)
            if (other%status==0) error stop 'Invalid n_rep accepted'
            other=mediation_fit(y,med,xo,xm,eo,em,ko+1,n_rep=30)
            if (other%status==0) error stop 'Invalid mediator column accepted'
            other=mediation_fit(y,med,xo,xm,eo,em,mo,outcome_family='gamma',n_rep=30)
            if (other%status==0) error stop 'Invalid outcome family accepted'
            other=mediation_fit(y,med,xo,xm,eo,em,mo,alpha=1.1_dp,n_rep=30)
            if (other%status==0) error stop 'Invalid alpha accepted'
        end if
        if (cas==6) then
            other=mediation_fit(y,med,xo,xm,eo,em,mo,outcome_family=trim(yf), &
                mediator_family=trim(mf),method='bootstrap',n_rep=100,seed=99_int64,interaction_col=intcol)
            if (other%status/=0) then
                print *, 'Binary bootstrap failed: ',trim(other%message)
                error stop 'Binary bootstrap fit failed'
            end if
        end if
        deallocate(y,med,xo,xm,refbo,refbm,refco,refcm)
    end do
    close(bootunit)
    print '(a,i0,a)', 'MEDIATION verification PASSED (',passed,' model cases, bootstrap and simulation checks)'
contains
    subroutine assert_close(name,a,b,tol)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: a(:),b(:)
        real(dp), intent(in) :: tol
        if (maxval(abs(a-b))>tol) then
            print *, trim(name),' mismatch: ',maxval(abs(a-b))
            error stop 'Regression reference difference'
        end if
    end subroutine assert_close
end program test_mediation
