! SPDX-License-Identifier: MIT
program test_recursive_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_recursive_ls, only : recursive_ls_results, recursive_ls_bounds_results, &
        recursive_ls_fit, recursive_ls
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: alphas_cusum(3)=[0.01_dp,0.05_dp,0.10_dp]
    real(dp), parameter :: alphas_sq(5)=[0.20_dp,0.10_dp,0.05_dp,0.02_dp,0.01_dp]
    type(recursive_ls_results) :: fit, alias
    type(recursive_ls_bounds_results) :: bounds
    real(dp), allocatable :: y(:),x(:,:),beta(:),cov(:,:),bs(:),cs(:)
    real(dp), allocatable :: z(:), ref_cov(:,:)
    real(dp) :: scale, ssr,llf, rr, fv, maxerr, maxerr_well, reference_tolerance
    integer :: iu,ncases,c,n,k,t,j,h,comparisons,checks
    comparisons=0
    checks=0
    maxerr=0.0_dp
    maxerr_well=0.0_dp
    open(newunit=iu,file='test/fixtures/recursive_ls_reference.dat',status='old',action='read')
    read(iu,*) ncases
    do c=1,ncases
        read(iu,*) n,k,reference_tolerance
        allocate(y(n),x(n,k),beta(k),cov(k,k),ref_cov(k,k))
        allocate(bs(n-k),cs(n-k),z(k))
        do t=1,n
            read(iu,*) y(t),x(t,:)
        end do
        fit=recursive_ls_fit(y,x)
        if (fit%status/=0) then
            print *, 'Case',c,' failed: ',trim(fit%message)
            error stop 1
        end if
        call assert(fit%nobs==n .and. fit%k_exog==k .and. fit%nobs_diffuse==k,'nobs/k metadata')
        call assert(all(shape(fit%filtered)==[k,n]),'recursive beta dimensions')
        call assert(all(shape(fit%filtered_cov)==[k,k,n]),'recursive covariance dimensions')
        read(iu,*) scale,ssr,llf
        if (reference_tolerance>1.0e-7_dp) then
            ! Independently recomputing expanding regressions using QR gives
            ! these more accurate values than statsmodels' diffuse filter
            ! for the nearly collinear first two rows in case 44.
            call assert(n==76 .and. k==2,'conditioned reference geometry')
            call assert(abs(fit%ssr-26.25795184591954_dp)<1.0e-7_dp, &
                'conditioned QR SSR agreement')
        end if
        call compare(fit%scale,scale,'scale')
        call compare(fit%ssr,ssr,'ssr')
        call compare(fit%llf,llf,'llf')
        read(iu,*) beta
        do j=1,k
            call compare(fit%params(j),beta(j),'final coefficients')
        end do
        read(iu,*) cov
        do j=1,k
            do h=1,k
                call compare(fit%cov_params(j,h),cov(j,h),'final covariance')
            end do
        end do
        do t=1,n
            read(iu,*) z,ref_cov,rr,fv
            do j=1,k
                call compare(fit%filtered(j,t),z(j),'filtered coefficients')
            end do
            do j=1,k
                do h=1,k
                    call compare(fit%filtered_cov(j,h,t),ref_cov(j,h),'filtered covariance')
                end do
            end do
            call compare(fit%resid_recursive(t),rr,'recursive residual')
            if (t>k) call compare(fit%forecast_variance(t),fv,'forecast variance')
        end do
        read(iu,*) bs
        read(iu,*) cs
        if (reference_tolerance>1.0e-7_dp) call assert( &
            abs(fit%cusum(n-k)-13.904210099873744_dp)<1.0e-4_dp, &
            'conditioned QR CUSUM agreement')
        do t=1,n-k
            call compare(fit%cusum(t),bs(t),'cusum')
            call compare(fit%cusum_squares(t),cs(t),'cusum squares')
        end do
        do j=1,size(alphas_cusum)
            bounds=fit%cusum_bounds(alphas_cusum(j))
            call assert(bounds%status==0,'CUSUM bounds status')
            block
                real(dp) :: ref(4)
                read(iu,*) ref
                call compare(bounds%lower(1),ref(1),'CUSUM lower start')
                call compare(bounds%lower(2),ref(2),'CUSUM lower end')
                call compare(bounds%upper(1),ref(3),'CUSUM upper start')
                call compare(bounds%upper(2),ref(4),'CUSUM upper end')
            end block
        end do
        do j=1,size(alphas_sq)
            bounds=fit%cusum_squares_bounds(alphas_sq(j))
            call assert(bounds%status==0,'CUSUMSQ bounds status')
            block
                real(dp) :: ref(4)
                read(iu,*) ref
                call compare(bounds%lower(1),ref(1),'CUSUMSQ lower start')
                call compare(bounds%lower(2),ref(2),'CUSUMSQ lower end')
                call compare(bounds%upper(1),ref(3),'CUSUMSQ upper start')
                call compare(bounds%upper(2),ref(4),'CUSUMSQ upper end')
            end block
        end do
        call assert(maxval(abs(fit%resid-(y-fit%fittedvalues)))<1.0e-12_dp,'fitted residuals')
        if (c==1) then
            alias=recursive_ls(y,x)
            call assert(alias%status==0,'alias result')
            call assert(maxval(abs(alias%params-fit%params))<1.0e-13_dp,'alias estimates')
            block
                real(dp), allocatable :: pred(:)
                pred=fit%predict(x)
                call assert(maxval(abs(pred-fit%fittedvalues))<1.0e-12_dp,'prediction')
            end block
        end if
        deallocate(y,x,beta,cov,ref_cov,bs,cs,z)
    end do
    close(iu)
    call check_invalid()
    print '(a,i0,a,i0,a,es12.4,a,es12.4)', 'RecursiveLS: ', ncases, &
        ' cases, ',comparisons,' numerical comparisons; maximum scaled error ',maxerr, &
        '; well-conditioned maximum ',maxerr_well
contains
    subroutine assert(ok,description)
        logical, intent(in) :: ok              !! desired assertion
        character(len=*), intent(in) :: description !! diagnostic label
        if (.not.ok) then
            print *, 'FAILED ASSERTION: ',trim(description)
            error stop 1
        end if
        checks=checks+1
    end subroutine assert
    subroutine compare(actual,expected,description)
        real(dp), intent(in) :: actual         !! computed numerical result
        real(dp), intent(in) :: expected       !! independent statsmodels reference
        character(len=*), intent(in) :: description !! comparison name
        real(dp) :: err
        if (actual/=actual .or. expected/=expected) then
            print *, 'Nonfinite comparison: ',trim(description), actual,expected
            error stop 2
        end if
        err=abs(actual-expected)/(1.0_dp+abs(expected))
        maxerr=max(err,maxerr)
        if (reference_tolerance<=1.0e-7_dp) maxerr_well=max(err,maxerr_well)
        if (err>reference_tolerance) then
            print *, 'MISMATCH case',c,trim(description),err,' actual=',actual,'ref=',expected
            error stop 3
        end if
        comparisons=comparisons+1
    end subroutine compare
    subroutine check_invalid()
        type(recursive_ls_results) :: q
        type(recursive_ls_bounds_results) :: b
        real(dp) :: ya(8),xa(8,2)
        integer :: i
        ya=[1.0_dp,2.0_dp,3.1_dp,4.0_dp,5.2_dp,6.1_dp,7.4_dp,8.2_dp]
        xa(:,1)=1.0_dp
        xa(:,2)=[(real(i,dp),i=1,8)]
        q=recursive_ls_fit(ya,xa)
        call assert(q%status==0,'valid deterministic fit') ! roundoff gives small residuals
        b=q%cusum_bounds(0.15_dp)
        call assert(b%status/=0,'invalid CUSUM alpha')
        b=q%cusum_squares_bounds(0.15_dp)
        call assert(b%status/=0,'invalid CUSUMSQ alpha')
        b=q%cusum_bounds(0.05_dp,points=[0.0_dp,2.0_dp])
        call assert(b%status/=0,'invalid points')
        q=recursive_ls_fit(ya(:3),xa(:3,:))
        call assert(q%status/=0,'too few observations')
        xa(:,2)=1.0_dp
        q=recursive_ls_fit(ya,xa)
        call assert(q%status/=0,'rank-deficient initial X')
        xa(:,2)=[(real(i,dp),i=1,8)]
        ya(4)=ieee_value(0.0_dp,ieee_quiet_nan)
        q=recursive_ls_fit(ya,xa)
        call assert(q%status/=0,'nonfinite y')
    end subroutine check_invalid
end program test_recursive_ls
