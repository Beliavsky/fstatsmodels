! SPDX-License-Identifier: MIT
! Reference values: statsmodels 0.14.6 KDEMultivariateConditional.
program test_conditional_kde
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: kde_conditional_fit, kde_conditional_results
    implicit none
    integer, parameter :: dp=real64, n=60
    integer :: i
    real(dp) :: x(n,3), y(n,1), z(n,2), z2(n,2), xp(4,3), yp(4,1), zp(4,2)
    real(dp) :: xcv(28,1),ycv(28,1)
    real(dp), allocatable :: values(:)
    type(kde_conditional_results) :: fit
    real(dp), parameter :: ref_pdf(4) = [ &
         8.79431468778764769e-01_dp, 1.04317070038551840e+00_dp, &
         1.49491716170079229e-02_dp, 7.59602194496505012e-01_dp ]
    real(dp), parameter :: ref_cdf(4) = [ &
         2.68851325061774948e-01_dp, 4.80950834109094949e-01_dp, &
         1.94076793507285067e-03_dp, 7.82133716901844189e-01_dp ]
    do i=1,n
        x(i,1)=sin(0.22_dp*real(i,dp))+0.025_dp*real(i,dp)
        x(i,2)=real(mod(i/5,3),dp)
        x(i,3)=real(mod(i/8,4),dp)
        y(i,1)=0.8_dp*sin(x(i,1))+merge(0.3_dp,0.0_dp,x(i,2)==1.0_dp) &
            +0.13_dp*x(i,3)+0.11_dp*cos(0.3_dp*real(i,dp))
        z(i,1)=real(mod(i/4,3),dp)
        z(i,2)=real(mod(i/6,5),dp)
        z2(i,1)=y(i,1)
        z2(i,2)=cos(0.17_dp*real(i,dp))+0.22_dp*x(i,1)
    end do
    xp(1,:)=[0.10_dp,0.0_dp,1.0_dp]
    xp(2,:)=[0.82_dp,1.0_dp,2.0_dp]
    xp(3,:)=[1.40_dp,2.0_dp,3.0_dp]
    xp(4,:)=[1.20_dp,0.0_dp,0.0_dp]
    yp(:,1)=[0.20_dp,0.80_dp,-0.10_dp,1.0_dp]
    zp(1,:)=[0.0_dp,1.0_dp]
    zp(2,:)=[1.0_dp,2.0_dp]
    zp(3,:)=[2.0_dp,3.0_dp]
    zp(4,:)=[0.0_dp,4.0_dp]

    fit=kde_conditional_fit(y,x,'c','cuo',bw=[0.33_dp,0.48_dp,0.22_dp,0.47_dp])
    call ok(fit,'continuous response, mixed conditioning variables')
    call close('c|cuo pdf',fit%pdf(yp,xp),ref_pdf,1.0e-11_dp)
    call close('c|cuo cdf',fit%cdf_at(yp,xp),ref_cdf,1.0e-11_dp)
    values=fit%pdf()
    call close('training pdf',values(:3), [ &
        9.75165721307321820e-01_dp,1.04984045212624322e+00_dp, &
        1.04818136263062733e+00_dp ],1.0e-11_dp)
    values=fit%cdf_at()
    call close('training cdf',values(:3), [ &
        3.27259129373596747e-01_dp,4.38943832966482650e-01_dp, &
        5.09324037588465339e-01_dp ],1.0e-11_dp)

    fit=kde_conditional_fit(z,x(:,1:1),'uo','c',bw=[0.25_dp,0.52_dp,0.42_dp])
    call ok(fit,'categorical response')
    call close('uo|c pdf',fit%pdf(zp,xp(:,1:1)),[ &
        3.71794837643584022e-02_dp,6.25959994591798186e-02_dp, &
        3.15593117501510173e-02_dp,2.24663119420162420e-02_dp ],1.0e-12_dp)
    call close('uo|c cdf',fit%cdf_at(zp,xp(:,1:1)),[ &
        8.52828717482686238e-02_dp,3.38339525877110858e-01_dp, &
        6.58500030364129407e-01_dp,1.74989675474703121e-01_dp ],1.0e-12_dp)

    fit=kde_conditional_fit(z2,x(:,1:1),'cc','c',bw=[0.35_dp,0.48_dp,0.40_dp])
    call ok(fit,'multivariate continuous responses')
    call close('cc|c pdf',fit%pdf(z2(:4,:),xp(:,1:1)),[ &
        1.04564625126726221e-01_dp,2.07034621351458697e-01_dp, &
        3.21287834274376627e-01_dp,3.68532881676165602e-01_dp ],1.0e-11_dp)
    call close('cc|c cdf',fit%cdf_at(z2(:4,:),xp(:,1:1)),[ &
        3.06982894305616261e-01_dp,1.99561637632471728e-01_dp, &
        1.20183788264973557e-01_dp,1.99516860885029901e-01_dp ],1.0e-11_dp)

    fit=kde_conditional_fit(y,x(:,1:1),'c','c')
    call ok(fit,'normal-reference bandwidth')
    call close('normal bandwidth',fit%bw,[ &
        1.66019626547121768e-01_dp,3.73080762278838907e-01_dp ],1.0e-12_dp)
    call close('normal pdf',fit%pdf(yp,xp(:,1:1)),[ &
        9.41823201332484095e-01_dp,1.31264704411518740e+00_dp, &
        2.52232040627113402e-04_dp,1.58569185373985766e+00_dp ],1.0e-11_dp)

    fit=kde_conditional_fit(y(:32,:),x(:32,1:1),'c','c',bw_method='cv_ml')
    call ok(fit,'conditional CV-ML')
    call close('conditional cv_ml bandwidth',fit%bw, &
        [7.35627847913810917e-02_dp,2.37223982510997689e-01_dp],3.0e-3_dp)
    call close('conditional cv_ml pdf',fit%pdf(yp,xp(:,1:1)),[ &
        1.50551982571302134e+00_dp,9.09304541221622076e-01_dp, &
        1.03605429373117347e-11_dp,3.19827170870450406e+00_dp ],6.0e-2_dp)

    do i=1,28
        xcv(i,1)=sin(0.73_dp*real(i,dp))+0.04_dp*real(i,dp)
        ycv(i,1)=sin(0.3_dp*real(i,dp))+0.25_dp*sin(2.3_dp*real(i,dp))
    end do
    fit=kde_conditional_fit(ycv,xcv,'c','c',bw_method='cv_ls')
    call ok(fit,'conditional CV-LS')
    call close('conditional cv_ls bandwidth',fit%bw, &
        [0.29988221841467072_dp,0.81777400517513332_dp],3.0e-3_dp)
    if (abs(fit%cv_score-(-0.37583902886158344_dp))>3.0e-6_dp) &
        error stop 'Conditional CV-LS convolution objective mismatch'
    if (.not.ieee_is_finite(fit%cv_score)) error stop 'CV-LS objective not finite'

    fit=kde_conditional_fit(y,x,'c','co',bw=[0.4_dp,0.4_dp,0.4_dp,0.4_dp])
    if (fit%status==0) error stop 'invalid variable type length accepted'
    fit=kde_conditional_fit(y,x,'c','cuo',bw=[0.4_dp,0.4_dp,0.99_dp,0.4_dp])
    if (fit%status==0) error stop 'invalid unordered bandwidth accepted'
    fit=kde_conditional_fit(y,x,'c','cuo',bw=[0.4_dp,0.4_dp,0.2_dp,0.4_dp])
    call ok(fit,'prediction validation')
    values=fit%pdf(yp,xp(:,:2))
    if (size(values)/=0) error stop 'invalid evaluation shape accepted'
    print *, 'test_conditional_kde: passed'
contains
    subroutine ok(fit,label)
        type(kde_conditional_results), intent(in) :: fit
        character(len=*), intent(in) :: label
        if (fit%status/=0) then
            print *, trim(label), ': ', trim(fit%message)
            error stop 'Conditional KDE fit failure'
        end if
    end subroutine ok
    subroutine close(label,got,want,tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got(:),want(:),tol
        if (size(got)/=size(want)) then
            print *, trim(label), ': shape mismatch'
            error stop 'conditional KDE reference mismatch'
        end if
        if (any(abs(got-want)>tol) .or. .not.all(ieee_is_finite(got))) then
            print *, trim(label), ' got ', got, ' expected ', want
            error stop 'conditional KDE reference mismatch'
        end if
    end subroutine close
end program test_conditional_kde
