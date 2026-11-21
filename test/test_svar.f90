! SPDX-License-Identifier: MIT
! Fixed-matrix and structural MLE comparisons with Python statsmodels 0.14.6.
program test_svar
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_svar, only : svar_fit, svar_fit_from_var, svar_results
    use statsmodels_var, only : var_fit, var_results
    implicit none
    integer, parameter :: dp=real64
    type(svar_results) :: fit, reidentified
    type(var_results) :: reduced
    real(dp), allocatable :: A(:,:),B(:,:),expected_A(:,:),expected_B(:,:), &
        y(:,:),expected_cov(:,:),expected_irf(:,:,:),expected_fevd(:,:,:), &
        irf(:,:,:),fevd(:,:,:),pred(:,:),cov(:,:,:)
    integer, allocatable :: ai(:,:),bi(:,:)
    logical, allocatable :: am(:,:),bm(:,:)
    character(len=100) :: label
    character(len=3) :: trend
    integer :: unit, ios, nc, c, n, k, lag, horizons, i, h, failed, n_fitted
    real(dp) :: refll, errA,errB,errIr,errF,errCov,errLL, tol

    open(newunit=unit,file='test/data/svar_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Open test/data/svar_reference.txt from the package root'
    read(unit,*) nc
    failed=0
    n_fitted=0
    do c=1,nc
        read(unit,*) label,n,k,lag,trend,horizons
        allocate(A(k,k),B(k,k),expected_A(k,k),expected_B(k,k), &
            y(n,k),expected_cov(k,k),expected_irf(k,k,horizons+1), &
            expected_fevd(k,horizons,k),ai(k,k),bi(k,k),am(k,k),bm(k,k))
        do i=1,k
            read(unit,*) A(i,:)
        end do
        do i=1,k
            read(unit,*) B(i,:)
        end do
        do i=1,k
            read(unit,*) ai(i,:)
        end do
        do i=1,k
            read(unit,*) bi(i,:)
        end do
        am=ai/=0
        bm=bi/=0
        do i=1,n
            read(unit,*) y(i,:)
        end do
        do i=1,k
            read(unit,*) expected_A(i,:)
        end do
        do i=1,k
            read(unit,*) expected_B(i,:)
        end do
        do i=1,k
            read(unit,*) expected_cov(i,:)
        end do
        do h=1,horizons+1
            do i=1,k
                read(unit,*) expected_irf(i,:,h)
            end do
        end do
        do h=1,horizons
            do i=1,k
                read(unit,*) expected_fevd(i,h,:)
            end do
        end do
        read(unit,*) refll

        fit=svar_fit(y,lag,A=A,B=B,A_free=am,B_free=bm,trend=trim(trend),max_iter=650)
        if (fit%status/=0) then
            print '(a,2a,i0,2a)','FAIL ',trim(label),' status=',fit%status,' ',trim(fit%message)
            failed=failed+1
        else
            irf=fit%irf(horizons)
            fevd=fit%fevd(horizons)
            errA=maxval(abs(fit%A-expected_A))
            errB=maxval(abs(fit%B-expected_B))
            errIr=maxval(abs(irf-expected_irf))
            errF=maxval(abs(fevd-expected_fevd))
            errCov=maxval(abs(fit%reduced%sigma_u-expected_cov))
            errLL=abs(fit%structural_llf-refll)/real(fit%reduced%nobs,dp)
            tol=2.0e-8_dp
            if (fit%n_parameters>0) tol=6.0e-4_dp
            if (errA>tol .or. errB>tol .or. errIr>tol .or. errF>tol .or. &
                errCov>1.0e-8_dp .or. errLL>3.0e-5_dp) then
                print '(a,a,6(a,es11.3))', 'FAIL ',trim(label), &
                    ' A=',errA,' B=',errB,' irf=',errIr, &
                    ' fevd=',errF,' cov=',errCov,' ll/n=',errLL
                failed=failed+1
            else
                print '(a,a,2(a,es10.2))','PASS ',trim(label), &
                    ' IRFmax=',errIr,' ML/obs=',errLL
            end if
            if (maxval(abs(sum(fevd,dim=3)-1.0_dp))>1.0e-10_dp) then
                print *, 'FAIL FEVD row sums: ',trim(label)
                failed=failed+1
            end if
            pred=fit%forecast(4)
            cov=fit%forecast_cov(4)
            if (size(pred,1)/=4 .or. size(cov,3)/=4) then
                failed=failed+1
            end if
            if (maxval(abs(cov-fit%reduced%forecast_cov(4)))>1.0e-12_dp) then
                failed=failed+1
            end if
            if (fit%n_parameters>0) n_fitted=n_fitted+1
        end if
        deallocate(A,B,expected_A,expected_B,y,expected_cov,expected_irf, &
            expected_fevd,ai,bi,am,bm)
    end do
    close(unit)

    ! Exercise applying structural restrictions to a pre-fitted VAR.
    allocate(y(80,2),A(2,2),B(2,2),am(2,2),bm(2,2))
    do i=1,80
        y(i,1)=sin(real(i,dp)*0.13_dp)+0.1_dp*sin(real(i,dp)*1.34_dp)
        y(i,2)=0.45_dp*y(i,1)+cos(real(i,dp)*0.21_dp)+0.07_dp*cos(real(i,dp)*1.71_dp)
    end do
    reduced=var_fit(y,1)
    A=0.0_dp
    B=0.0_dp
    A(1,1)=1.0_dp
    A(2,2)=1.0_dp
    B(1,1)=1.0_dp
    B(2,2)=1.0_dp
    am=.false.
    bm=.false.
    am(2,1)=.true.
    bm(1,1)=.true.
    bm(2,2)=.true.
    reidentified=svar_fit_from_var(reduced,A,B,am,bm)
    if (reidentified%status/=0 .or. reidentified%identification_rank/=3) then
        print *, 'FAIL svar_fit_from_var recursive identification: ',trim(reidentified%message)
        failed=failed+1
    end if
    if (reidentified%status==0) then
        if (maxval(abs(reidentified%implied_cov-reduced%sigma_u))>1.0e-9_dp) then
            print *, 'FAIL recursive full covariance identification'
            failed=failed+1
        end if
    end if

    am=.true.
    bm=.true.
    fit=svar_fit_from_var(reduced,A,B,am,bm)
    if (fit%status==0) then
        print *, 'FAIL underidentified SVAR accepted'
        failed=failed+1
    end if
    am=.false.
    bm=.false.
    am(1,1)=.true.
    bm(1,1)=.true.
    bm(2,2)=.true.
    fit=svar_fit_from_var(reduced,A,B,am,bm)
    if (fit%status==0) then
        print *, 'FAIL rank-deficient SVAR accepted'
        failed=failed+1
    end if
    am=.false.
    bm=.false.
    B(1,1)=0.0_dp
    fit=svar_fit_from_var(reduced,A,B,am,bm)
    if (fit%status==0) then
        print *, 'FAIL singular structural B accepted'
        failed=failed+1
    end if
    print '(a,i0,a,i0,a,i0)', 'SVAR statsmodels cases: ',nc, &
        ', ML models: ',n_fitted,', failures: ',failed
    if (failed>0) error stop 'SVAR numerical verification failed'
end program test_svar
