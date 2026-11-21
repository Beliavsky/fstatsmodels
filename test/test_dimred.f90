! SPDX-License-Identifier: MIT
program test_dimred
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_dimred, only : dimred_results, sir_fit, phd_fit, save_fit
    implicit none
    integer, parameter :: dp = real64
    integer :: u, ios, ncase, k, im, n, p, slice_n, j, dirs_compared, cases_passed
    real(dp), allocatable :: y(:), x(:,:), evals(:), basis(:,:)
    type(dimred_results) :: fit
    real(dp) :: eig_error, dir_error, max_eig_error, max_dir_error, gap, scale
    real(dp) :: xbad(10,2), ybad(10)
    character(len=400) :: path

    path = 'test/fixtures/dimred_statsmodels_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),action='read',status='old',iostat=ios)
    if (ios /= 0) error stop 'Cannot open dimred reference fixture'
    read(u,*,iostat=ios) ncase
    if (ios /= 0) error stop 'Cannot read dimred fixture header'
    max_eig_error = 0.0_dp
    max_dir_error = 0.0_dp
    dirs_compared = 0
    cases_passed = 0
    do k = 1,ncase
        read(u,*,iostat=ios) im,n,p,slice_n
        if (ios /= 0) error stop 'Missing dimred case header'
        allocate(y(n),x(n,p),evals(p),basis(p,p))
        read(u,*,iostat=ios) y
        if (ios /= 0) error stop 'Missing response data'
        read(u,*,iostat=ios) x
        if (ios /= 0) error stop 'Missing predictors'
        read(u,*,iostat=ios) evals
        if (ios /= 0) error stop 'Missing reference eigenvalues'
        read(u,*,iostat=ios) basis
        if (ios /= 0) error stop 'Missing reference eigenvectors'
        select case(im)
        case(1)
            fit = sir_fit(y,x,slice_n)
        case(2)
            fit = phd_fit(y,x)
        case(3)
            fit = phd_fit(y,x,resid=.true.)
        case(4)
            fit = save_fit(y,x,slice_n)
        case(5)
            fit = save_fit(y,x,slice_n,bc=.true.)
        case default
            error stop 'Invalid method in fixture'
        end select
        if (fit%status /= 0) then
            print *, 'FAIL case/method/status:',k,im,fit%status,trim(fit%message)
            error stop 'Fortran method failed'
        end if
        if (size(fit%eigs) /= p .or. size(fit%params,1) /= p .or. size(fit%params,2) /= p) &
            error stop 'Incorrect result shape'
        if (im == 1 .or. im >= 4) then
            if (fit%n_slices /= n/slice_n) error stop 'Incorrect number of slices'
            if (sum(fit%slice_sizes) /= n) error stop 'Incorrect slice partition sizes'
        end if
        do j = 1,p
            eig_error = abs(fit%eigs(j)-evals(j))/(1.0_dp+abs(evals(j)))
            max_eig_error = max(max_eig_error,eig_error)
            if (eig_error > 2.0e-8_dp) then
                print *, 'EIG FAIL case/method/dir/error:',k,im,j,eig_error
                print *, 'Fortran/reference:',fit%eigs(j),evals(j)
                error stop 'Eigenvalues differ from statsmodels'
            end if
            ! A basis is not unique at zero or repeated eigenvalues.
            ! Only compare separated, nontrivial eigen-directions up to sign.
            scale = max(1.0_dp,maxval(abs(evals)))
            gap = huge(1.0_dp)
            if (j > 1) then
                if (im == 2 .or. im == 3) then
                    gap = min(gap,abs(abs(evals(j))-abs(evals(j-1))))
                else
                    gap = min(gap,abs(evals(j)-evals(j-1)))
                end if
            end if
            if (j < p) then
                if (im == 2 .or. im == 3) then
                    gap = min(gap,abs(abs(evals(j))-abs(evals(j+1))))
                else
                    gap = min(gap,abs(evals(j)-evals(j+1)))
                end if
            end if
            if (gap > 1.0e-5_dp*scale .and. abs(evals(j)) > 1.0e-8_dp*scale) then
                dir_error = min(maxval(abs(fit%params(:,j)-basis(:,j))), &
                    maxval(abs(fit%params(:,j)+basis(:,j))))/(1.0_dp+maxval(abs(basis(:,j))))
                max_dir_error = max(max_dir_error,dir_error)
                dirs_compared = dirs_compared+1
                if (dir_error > 2.0e-8_dp) then
                    print *, 'DIR FAIL case/method/dir/error:',k,im,j,dir_error
                    print *, 'Fortran:',fit%params(:,j)
                    print *, 'Python: ',basis(:,j)
                    error stop 'Eigenvectors differ from statsmodels'
                end if
            end if
        end do
        cases_passed = cases_passed+1
        deallocate(y,x,evals,basis)
    end do
    close(u)
    if (cases_passed /= 150 .or. dirs_compared < 350) error stop 'Insufficient reference coverage'

    ybad = [(real(j,dp),j=1,10)]
    xbad(:,1) = 1.0_dp
    xbad(:,2) = 2.0_dp
    fit = sir_fit(ybad,xbad,slice_n=2)
    if (fit%status /= 2) error stop 'SIR failed to reject singular design'
    fit = phd_fit(ybad,xbad)
    if (fit%status /= 2) error stop 'PHD failed to reject singular design'
    fit = save_fit(ybad,xbad,slice_n=2)
    if (fit%status /= 2) error stop 'SAVE failed to reject singular design'
    xbad(:,1) = ybad
    fit = sir_fit(ybad,xbad,slice_n=0)
    if (fit%status /= 1) error stop 'SIR accepted invalid slice size'
    fit = save_fit(ybad,xbad,slice_n=1)
    if (fit%status /= 1) error stop 'SAVE accepted singleton slices'
    fit = phd_fit(ybad(1:9),xbad)
    if (fit%status /= 1) error stop 'PHD accepted response length mismatch'
    xbad(1,1) = ieee_value(1.0_dp,ieee_quiet_nan)
    fit = sir_fit(ybad,xbad,slice_n=2)
    if (fit%status /= 1) error stop 'SIR accepted nonfinite predictor'

    write(*,'(a,i0,a,i0)') 'PASS dimred statsmodels reference cases=',cases_passed, &
        ', separated eigen-directions=',dirs_compared
    write(*,'(a,es14.6,a,es14.6)') 'Max scaled eig error=',max_eig_error, &
        ', max direction error=',max_dir_error
    print *, 'PASS invalid-input and singular-design tests'
end program test_dimred
