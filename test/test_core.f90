! SPDX-License-Identifier: MIT
program test_core
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_core, only : covariance_reduction_model, covariance_reduction_results, &
        covariance_reduction_prepare, covariance_reduction_fit, core_fit
    implicit none
    integer, parameter :: dp = real64
    type(covariance_reduction_model) :: m
    type(covariance_reduction_results) :: fit
    real(dp), allocatable :: y(:), x(:,:), pmat(:,:), covm(:,:), covs(:,:,:), score(:,:), calc(:,:)
    integer, allocatable :: ns(:)
    real(dp) :: ll, got, e1, e2, maxcov, maxll, maxgrad, dx, fd, maxfd, eye_err
    integer :: u, ios, ncase, k, num, n, p, g, d, s, i, j, numfit, numconverged
    character(len=400) :: path
    real(dp) :: xb(16,3), yb(16), temp(3,2)
    integer :: yi(16)

    path = 'test/fixtures/core_statsmodels_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open CORE reference fixture'
    read(u,*,iostat=ios) ncase
    if (ios /= 0 .or. ncase /= 100) error stop 'Invalid CORE fixture header'
    maxcov = 0.0_dp
    maxll = 0.0_dp
    maxgrad = 0.0_dp
    maxfd = 0.0_dp
    numfit = 0
    numconverged = 0
    do k = 1,ncase
        read(u,*,iostat=ios) num,n,p,g,d
        if (ios /= 0 .or. num /= k) error stop 'Invalid CORE case header'
        allocate(y(n),x(n,p),pmat(p,d),covm(p,p),covs(p,p,g),ns(g),score(p,d))
        read(u,*,iostat=ios) y
        read(u,*,iostat=ios) x
        read(u,*,iostat=ios) pmat
        read(u,*,iostat=ios) covm
        read(u,*,iostat=ios) covs
        read(u,*,iostat=ios) ns
        read(u,*,iostat=ios) ll
        read(u,*,iostat=ios) score
        if (ios /= 0) error stop 'Cannot read CORE fixture'
        m = covariance_reduction_prepare(y,x)
        if (m%status /= 0) then
            print *, k,trim(m%message)
            error stop 'Failed CORE model preparation'
        end if
        if (m%nobs /= n .or. m%nvars /= p .or. m%ngroups /= g) error stop 'Wrong CORE model dimensions'
        if (any(m%group_sizes /= ns)) error stop 'Wrong CORE group counts'
        e1 = maxval(abs(m%covm-covm))/(1.0_dp+maxval(abs(covm)))
        e2 = maxval(abs(m%covs-covs))/(1.0_dp+maxval(abs(covs)))
        maxcov = max(maxcov,e1,e2)
        if (max(e1,e2) > 4.0e-12_dp) then
            print *, 'COV case/error',k,e1,e2
            error stop 'CORE sample covariance differs from statsmodels'
        end if
        got = m%loglike(pmat,s)
        if (s /= 0) error stop 'CORE loglike rejected valid params'
        e1 = abs(got-ll)/(1.0_dp+abs(ll))
        maxll = max(maxll,e1)
        if (e1 > 2.0e-10_dp) then
            print *, 'LL case/value/expected/error',k,got,ll,e1
            error stop 'CORE likelihood differs from statsmodels'
        end if
        calc = m%score(pmat,s)
        if (s /= 0) error stop 'CORE score rejected valid params'
        e1 = maxval(abs(calc-score))/(1.0_dp+maxval(abs(score)))
        maxgrad = max(maxgrad,e1)
        if (e1 > 2.0e-9_dp) then
            print *, 'GRAD case/error',k,e1
            error stop 'CORE score differs from statsmodels'
        end if
        if (mod(k,10) == 0) then
            ! Central differences independently check the analytical score.
            do i = 1,p
                do j = 1,d
                    dx = 1.0e-6_dp*max(1.0_dp,abs(pmat(i,j)))
                    pmat(i,j) = pmat(i,j) + dx
                    e1 = m%loglike(pmat,s)
                    if (s /= 0) error stop 'Failed forward finite difference'
                    pmat(i,j) = pmat(i,j) - 2.0_dp*dx
                    e2 = m%loglike(pmat,s)
                    if (s /= 0) error stop 'Failed backward finite difference'
                    pmat(i,j) = pmat(i,j) + dx
                    fd = (e1-e2)/(2.0_dp*dx)
                    maxfd = max(maxfd,abs(fd-calc(i,j))/(1.0_dp+abs(calc(i,j))))
                    if (abs(fd-calc(i,j)) > 3.0e-5_dp*(1.0_dp+abs(calc(i,j)))) then
                        print *, 'FD case/row/col/estimated/actual',k,i,j,fd,calc(i,j)
                        error stop 'CORE gradient fails finite-difference check'
                    end if
                end do
            end do
        end if
        if (mod(k,2) == 0) then
            ! Start with nonorthonormal statsmodels reference projection;
            ! the Fortran solver orthonormalizes internally.
            fit = core_fit(y,x,d,start_params=pmat,maxiter=500,gtol=1.0e-4_dp)
            if (fit%status /= 0 .and. fit%status /= 4) then
                print *, k,fit%status,trim(fit%message)
                error stop 'CORE optimizer failed'
            end if
            if (.not. allocated(fit%params)) error stop 'CORE optimizer omitted result'
            if (size(fit%params,1) /= p .or. size(fit%params,2) /= d) error stop 'Wrong CORE solution shape'
            eye_err = 0.0_dp
            do i = 1,d
                do j = 1,d
                    e1 = dot_product(fit%params(:,i),fit%params(:,j))
                    if (i == j) e1 = e1-1.0_dp
                    eye_err = max(eye_err,abs(e1))
                end do
            end do
            if (eye_err > 1.0e-10_dp) error stop 'CORE directions not orthonormal'
            got = m%loglike(fit%params,s)
            if (s /= 0) error stop 'CORE fitted projection is not SPD'
            if (abs(got-fit%llf) > 2.0e-9_dp*(1.0_dp+abs(got))) error stop 'CORE fitted llf mismatch'
            if (fit%llf < ll-1.0e-8_dp*(1.0_dp+abs(ll))) then
                print *, 'FIT case/initial/fitted',k,ll,fit%llf
                error stop 'CORE optimizer decreased likelihood'
            end if
            if (fit%converged .neqv. (fit%status == 0)) error stop 'CORE convergence flag mismatch'
            if (fit%converged) then
                if (fit%grad_norm > 1.0e-4_dp*1.01_dp) error stop 'Converged CORE fit has large tangent score'
                numconverged = numconverged+1
            end if
            numfit = numfit+1
        end if
        deallocate(y,x,pmat,covm,covs,ns,score)
    end do
    close(u)
    if (numfit /= 50 .or. numconverged < 40) then
        print *, 'FIT total/converged:',numfit,numconverged
        error stop 'Too few successful CORE optimizations'
    end if

    ! Negative tests, including nonfinite and group-size safeguards.
    yi = [(merge(1,2,i<=8),i=1,16)]
    yb = real(yi,dp)
    do i = 1,16
        xb(i,:) = [real(i,dp),sin(real(i,dp)),cos(real(i,dp))]
    end do
    m = covariance_reduction_prepare(yi,xb)
    if (m%status /= 0 .or. any(m%group_sizes /= [8,8])) error stop 'CORE integer labels failed'
    fit = covariance_reduction_fit(yi,xb,dim=1,maxiter=0)
    if (fit%status /= 4 .and. fit%status /= 0) error stop 'CORE maxiter=0 invalid'
    fit = covariance_reduction_fit(yb,xb,dim=0)
    if (fit%status /= 1) error stop 'CORE accepted dimension 0'
    fit = covariance_reduction_fit(yb,xb,dim=4)
    if (fit%status /= 1) error stop 'CORE accepted dimension > p'
    fit = covariance_reduction_fit(yb,xb,dim=1,gtol=0.0_dp)
    if (fit%status /= 1) error stop 'CORE accepted zero gradient tolerance'
    temp = 0.0_dp
    fit = covariance_reduction_fit(yb,xb,dim=2,start_params=temp)
    if (fit%status /= 3) error stop 'CORE accepted rank deficient initial projection'
    yb(3) = ieee_value(1.0_dp,ieee_quiet_nan)
    m = covariance_reduction_prepare(yb,xb)
    if (m%status /= 1) error stop 'CORE accepted nonfinite labels'
    yb = real(yi,dp)
    xb(1,1) = ieee_value(1.0_dp,ieee_quiet_nan)
    m = covariance_reduction_prepare(yb,xb)
    if (m%status /= 1) error stop 'CORE accepted nonfinite predictor'
    xb(1,1) = 1.0_dp
    yb = 1.0_dp
    m = covariance_reduction_prepare(yb,xb)
    if (m%status /= 1) error stop 'CORE accepted one group'
    yb(1) = 2.0_dp
    m = covariance_reduction_prepare(yb,xb)
    if (m%status /= 1) error stop 'CORE accepted singleton group'
    print '(a,i0,a,es11.3)', 'CORE statsmodels cases: ',ncase,', max scaled covariance error ',maxcov
    print '(a,es11.3,a,es11.3)', 'Max scaled likelihood error ',maxll,', score error ',maxgrad
    print '(a,es11.3,a,i0,a,i0)', 'Max finite-difference error ',maxfd,', fits ',numfit,', converged ',numconverged
    print *, 'ALL CORE CHECKS PASSED'
end program test_core
