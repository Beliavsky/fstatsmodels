program test_kernel_survival
    use, intrinsic :: iso_fortran_env, only : dp => real64, error_unit
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : kernel_survfunc_right, kernel_survival_from_scores, kernel_survival_results
    implicit none
    integer :: un, ios, ncase, c, n, k, m, mode, i, checked, n_python, n_ties
    real(dp) :: factor, errmax, nan
    character(len=500) :: path
    real(dp), allocatable :: t(:), x(:,:), w(:), be(:), bc(:), scores(:,:), grid(:), prob(:), queries(:)
    integer, allocatable :: e(:)
    type(kernel_survival_results) :: got, direct, rev, bad

    path = 'test/fixtures/kernel_survival_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=un,file=trim(path),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open kernel survival fixture'
    read(un,*) ncase
    checked = 0
    n_python = 0
    n_ties = 0
    errmax = 0.0_dp
    do c = 1, ncase
        read(un,*) mode,n,k,m,factor
        allocate(t(n),e(n),w(n),x(n,k),be(k),bc(k),scores(n,2),grid(m),prob(m),queries(m+2))
        read(un,*) t
        read(un,*) e
        read(un,*) w
        do i = 1, n
            read(un,*) x(i,:)
        end do
        read(un,*) be
        read(un,*) bc
        do i = 1, n
            read(un,*) scores(i,:)
        end do
        read(un,*) grid
        read(un,*) prob
        if (mode == 0) then
            got = kernel_survfunc_right(t,e,x,bw_factor=factor)
        else
            got = kernel_survfunc_right(t,e,x,bw_factor=factor,freq_weights=w)
        end if
        if (got%status /= 0) then
            write(error_unit,*) 'Case ',c,': ',trim(got%message)
            error stop 'Kernel survival fit failed'
        end if
        if (mode < 3) then
            n_python = n_python+1
        else
            n_ties = n_ties+1
        end if
        call compare('event params',got%event_params,be)
        call compare('censor params',got%censor_params,bc)
        call compare('event scores',got%scores(:,1),scores(:,1))
        call compare('censor scores',got%scores(:,2),scores(:,2))
        call compare('grid',got%surv_times,grid)
        call compare('survival',got%surv_prob,prob)
        call compare('bandwidth',[got%bandwidth],[real(n,dp)**(-1.0_dp/3.0_dp)*factor])
        if (any(got%surv_prob(2:) > got%surv_prob(:m-1)+1e-13_dp)) error stop 'Not monotone'
        queries = [grid(1)-1.0_dp,grid,grid(m)+1.0_dp]
        call compare('step prediction',got%predict(queries),[1.0_dp,prob,prob(m)])
        direct = kernel_survival_from_scores(t,e,scores,factor,w)
        if (direct%status /= 0) error stop 'Direct score fit failed'
        call compare('direct scores',direct%surv_prob,prob)
        rev = kernel_survival_from_scores(t(n:1:-1),e(n:1:-1),scores(n:1:-1,:),factor,w(n:1:-1))
        if (rev%status /= 0) error stop 'Permuted fit failed'
        call compare('permutation',rev%surv_prob,direct%surv_prob)
        if (abs(factor-1.0_dp) < 1e-15_dp) then
            rev = kernel_survfunc_right(t,e,x,freq_weights=w)
            if (rev%status /= 0) error stop 'Default bandwidth failed'
            call compare('default bandwidth',rev%surv_prob,got%surv_prob)
        end if
        if (c == 1) then
            bad = kernel_survfunc_right(t,e,x(:,1:0))
            if (bad%status == 0) error stop 'Empty covariates accepted'
            bad = kernel_survfunc_right(t,e,0.0_dp*x)
            if (bad%status /= 2) error stop 'Singular Cox model accepted'
            bad = kernel_survival_from_scores(t,e,scores,bw_factor=0.0_dp)
            if (bad%status == 0) error stop 'Zero bandwidth accepted'
            bad = kernel_survival_from_scores(t,e,scores,freq_weights=0.0_dp*w)
            if (bad%status == 0) error stop 'Zero weights accepted'
            bad = kernel_survival_from_scores(t,e,scores,freq_weights=-w)
            if (bad%status == 0) error stop 'Negative weights accepted'
            bad = kernel_survival_from_scores(t,0*e,scores)
            if (bad%status == 0) error stop 'No events accepted'
            bad = kernel_survival_from_scores(t,e(2:),scores)
            if (bad%status == 0) error stop 'Bad event shape accepted'
            bad = kernel_survival_from_scores(t,e,scores(2:,:))
            if (bad%status == 0) error stop 'Bad score shape accepted'
            nan = ieee_value(0.0_dp,ieee_quiet_nan)
            bad = kernel_survival_from_scores(t,e,scores,bw_factor=nan)
            if (bad%status == 0) error stop 'NaN bandwidth accepted'
            if (.not. all(ieee_is_nan(bad%predict([1.0_dp])))) error stop 'Invalid prediction not NaN'
        end if
        deallocate(t,e,w,x,be,bc,scores,grid,prob,queries)
    end do
    close(un)
    ! Constant scores give ordinary KM with a simultaneous event/censor tie.
    got = kernel_survival_from_scores([1.0_dp,1.0_dp,2.0_dp,3.0_dp],[1,0,1,0], &
        reshape([0.0_dp,0.0_dp,0.0_dp,0.0_dp],[4,1]))
    if (got%status /= 0) error stop 'Constant score tie failed'
    call compare('hand tied KM',got%surv_prob,[0.75_dp,0.375_dp])
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'Kernel survival: ',n_python,' upstream and ',n_ties, &
        ' tied cases, ',checked,' scalar comparisons; max scaled error ',errmax
contains
    subroutine compare(tag,actual,expected)
        character(len=*), intent(in) :: tag
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp) :: err
        if (size(actual) /= size(expected)) error stop 'Reference shape differs'
        if (any(ieee_is_nan(actual))) error stop 'Unexpected NaN'
        err = maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        if (err > 3e-8_dp) then
            write(error_unit,*) 'Mismatch ',tag,' case ',c,' scaled error=',err
            error stop 'Kernel survival reference mismatch'
        end if
        errmax = max(errmax,err)
        checked = checked+size(actual)
    end subroutine compare
end program test_kernel_survival
