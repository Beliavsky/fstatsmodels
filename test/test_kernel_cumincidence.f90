program test_kernel_cumincidence
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
    use statsmodels, only : kernel_cumincidence_right, kernel_cumincidence_from_scores, &
        kernel_cumincidence_results, cumincidence_right, cumincidence_results
    implicit none
    type(kernel_cumincidence_results) :: fit, direct, perm, bad
    type(cumincidence_results) :: ordinary
    real(dp), allocatable :: t(:), x(:,:), w(:), be(:), bc(:), scores(:,:), grid(:), ref(:,:), surv(:), q(:)
    integer, allocatable :: e(:), rev(:), relabel(:)
    integer :: un, ios, cases, icase, mode, n, k, nc, p, m, i, count_checks
    real(dp) :: factor, cutoff, maxerr, nan
    logical :: reduce, first
    character(len=1024) :: path
    count_checks = 0
    maxerr = 0.0_dp
    path = 'test/fixtures/kernel_cumincidence_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=un,file=trim(path),status='old',iostat=ios)
    if (ios /= 0) error stop 'Cannot open kernel cumulative incidence reference fixture'
    read(un,*) cases
    do icase = 1, cases
        read(un,*) mode,n,k,nc,p,m,factor,cutoff
        allocate(t(n),e(n),x(n,k),w(n),be(k),bc(k),scores(n,p),grid(m),ref(m,nc),surv(m),q(m+1),rev(n),relabel(n))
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
        do i = 1, m
            read(un,*) ref(i,:)
        end do
        read(un,*) surv
        reduce = mode /= 0 .and. mode /= 5
        first = mode == 1 .or. mode == 2
        if (mode <= 1) then
            fit = kernel_cumincidence_right(t,e,x,bw_factor=factor,dimred=reduce,first_cause_scores=first,min_risk=cutoff)
        else
            fit = kernel_cumincidence_right(t,e,x,bw_factor=factor,freq_weights=w,dimred=reduce, &
                first_cause_scores=first,min_risk=cutoff)
        end if
        if (fit%status /= 0) then
            print *, icase,trim(fit%message)
            error stop 'Reference fit failed'
        end if
        if (fit%nobs /= n .or. fit%n_causes /= nc .or. size(fit%times) /= m) error stop 'Output shape mismatch'
        if (fit%dimension_reduced .neqv. reduce) error stop 'Dimension reduction flag mismatch'
        if (fit%first_cause_scores .neqv. first) error stop 'First cause flag mismatch'
        call check(fit%times,grid,'Time grid')
        call check([fit%bandwidth,fit%min_risk],[real(n,dp)**(-1.0_dp/3.0_dp)*factor,cutoff],'Bandwidth, cutoff')
        call check(reshape(fit%cinc,[m*nc]),reshape(ref,[m*nc]),'Cumulative incidence')
        call check(fit%survival,surv,'Marginal event-free survival')
        call check(reshape(fit%scores,[n*p]),reshape(scores,[n*p]),'Scores')
        if (reduce) then
            call check(fit%event_params,be,'Event Cox parameters')
            call check(fit%censor_params,bc,'Complement Cox parameters')
        else
            if (allocated(fit%event_params) .or. allocated(fit%censor_params)) error stop 'Unexpected Cox coefficients'
        end if
        call invariants(fit)
        direct = kernel_cumincidence_from_scores(t,e,scores,bw_factor=factor,freq_weights=w,min_risk=cutoff)
        if (direct%status /= 0) error stop 'Direct scores failed'
        call check(reshape(direct%cinc,[m*nc]),reshape(ref,[m*nc]),'Direct scores CIF')
        call check(direct%survival,surv,'Direct scores survival')
        rev = [(n-i+1,i=1,n)]
        perm = kernel_cumincidence_from_scores(t(rev),e(rev),scores(rev,:),bw_factor=factor, &
            freq_weights=w(rev),min_risk=cutoff)
        if (perm%status /= 0) error stop 'Permuted fit failed'
        call check(reshape(perm%cinc,[m*nc]),reshape(direct%cinc,[m*nc]),'Permutation invariance')
        call check(perm%survival,direct%survival,'Permuted survival')
        q(1) = -1.0_dp
        q(2:) = grid
        call check(reshape(fit%predict(grid),[m*nc]),reshape(ref,[m*nc]),'Step predictions')
        call check(reshape(fit%predict([-1.0_dp]),[nc]),[(0.0_dp,i=1,nc)],'Before first time')
        call check(fit%predict_survival(q),[1.0_dp,surv],'Step survival')
        if (mode == 3 .or. mode == 4) then
            ! Default all-cause scores do not depend on the cause numbering.
            relabel = e
            where (e > 0) relabel = nc+1-e
            perm = kernel_cumincidence_right(t,relabel,x,bw_factor=factor,freq_weights=w)
            if (perm%status /= 0) error stop 'Cause relabel fit failed'
            call check(reshape(perm%cinc(:,nc:1:-1),[m*nc]),reshape(fit%cinc,[m*nc]),'Cause label invariance')
            call check(perm%survival,fit%survival,'Relabel survival')
        end if
        deallocate(t,e,x,w,be,bc,scores,grid,ref,surv,q,rev,relabel)
    end do
    close(un)

    ! Constant scores with simultaneous events/censoring give ordinary Aalen-Johansen.
    fit = kernel_cumincidence_from_scores([1.0_dp,1.0_dp,1.0_dp,2.0_dp,3.0_dp], &
        [1,2,0,2,0],reshape([0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp],[5,1]))
    if (fit%status /= 0) error stop 'Hand calculation failed'
    call check(fit%cinc(:,1),[0.2_dp,0.2_dp,0.2_dp],'Hand cause 1')
    call check(fit%cinc(:,2),[0.2_dp,0.5_dp,0.5_dp],'Hand cause 2')
    call check(fit%survival,[0.6_dp,0.3_dp,0.3_dp],'Hand survival')
    ordinary = cumincidence_right([1.0_dp,1.0_dp,1.0_dp,2.0_dp,3.0_dp],[1,2,0,2,0])
    call check(reshape(fit%cinc,[6]),reshape(ordinary%cinc,[6]),'Ordinary Aalen-Johansen')
    call invariants(fit)
    ! Local risk cutoff is applied to both incidence and survival.
    fit = kernel_cumincidence_from_scores([1.0_dp,2.0_dp],[0,1],reshape([0.0_dp,1.0_dp],[2,1]), &
        freq_weights=[1.0_dp,0.0_dp])
    call check(fit%cinc(:,1),[0.0_dp,0.0_dp],'Risk cutoff')
    call check(fit%survival,[1.0_dp,1.0_dp],'Risk cutoff survival')
    fit = kernel_cumincidence_from_scores([1.0_dp,2.0_dp],[0,1],reshape([0.0_dp,1.0_dp],[2,1]), &
        freq_weights=[1.0_dp,0.0_dp],min_risk=0.0_dp)
    call check(fit%cinc(:,1),[0.0_dp,1.0_dp],'No cutoff')
    call check(fit%survival,[1.0_dp,0.0_dp],'No cutoff survival')
    fit = kernel_cumincidence_right([1.0_dp,2.0_dp],[0,0],reshape([0.0_dp,1.0_dp],[2,1]))
    if (fit%status /= 0 .or. fit%n_causes /= 0) error stop 'All censored failed'
    call check(fit%survival,[1.0_dp,1.0_dp],'All censored survival')
    fit = kernel_cumincidence_from_scores([1.0_dp,2.0_dp],[2,2],reshape([0.0_dp,0.0_dp],[2,1]))
    if (fit%status /= 0 .or. fit%n_causes /= 2) error stop 'Empty cause failed'
    call check(fit%cinc(:,1),[0.0_dp,0.0_dp],'Absent cause')
    call check(fit%cinc(:,2),[0.5_dp,1.0_dp],'All events')
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    if (.not. all(ieee_is_nan(fit%predict([nan])))) error stop 'NaN query accepted'
    if (.not. all(ieee_is_nan(fit%predict_survival([nan])))) error stop 'NaN survival query accepted'
    t = [1.0_dp,2.0_dp]
    e = [0,1]
    scores = reshape([0.0_dp,1.0_dp],[2,1])
    bad = kernel_cumincidence_from_scores(t,[0,-1],scores)
    if (bad%status == 0) error stop 'Negative cause accepted'
    bad = kernel_cumincidence_from_scores(t,[0,huge(1)],scores)
    if (bad%status == 0) error stop 'Huge cause code accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores,min_risk=-1.0_dp)
    if (bad%status == 0) error stop 'Negative cutoff accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores,min_risk=nan)
    if (bad%status == 0) error stop 'NaN cutoff accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores,bw_factor=0.0_dp)
    if (bad%status == 0) error stop 'Zero bandwidth accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores,freq_weights=[0.0_dp,0.0_dp])
    if (bad%status == 0) error stop 'Zero weights accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores,freq_weights=[-1.0_dp,1.0_dp])
    if (bad%status == 0) error stop 'Negative weights accepted'
    bad = kernel_cumincidence_from_scores(t,e(:1),scores)
    if (bad%status == 0) error stop 'Invalid status length accepted'
    bad = kernel_cumincidence_from_scores(t,e,scores(:1,:))
    if (bad%status == 0) error stop 'Invalid score shape accepted'
    bad = kernel_cumincidence_from_scores([nan,2.0_dp],e,scores)
    if (bad%status == 0) error stop 'NaN time accepted'
    bad = kernel_cumincidence_right(t,e,0.0_dp*scores)
    if (bad%status == 0) error stop 'Unidentifiable Cox model accepted'
    if (.not. all(ieee_is_nan(bad%predict_survival([1.0_dp])))) error stop 'Failed fit prediction not NaN'
    print '(a,i0,a,i0,a,es13.6)', 'PASS: ',cases,' datasets; ',count_checks,' comparisons; max scaled error ',maxerr
contains
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(a) /= size(b)) error stop 'Check shape mismatch'
        if (.not. all(ieee_is_finite(a))) error stop 'Nonfinite output'
        if (size(a) == 0) return
        err = maxval(abs(a-b)/(1.0_dp+abs(b)))
        maxerr = max(maxerr,err)
        count_checks = count_checks+size(a)
        if (err > 2.0e-7_dp) then
            print *, 'Case ',icase,': ',label,err
            error stop 'Reference mismatch'
        end if
    end subroutine check

    subroutine invariants(r)
        type(kernel_cumincidence_results), intent(in) :: r
        integer :: m
        m = size(r%times)
        call check(r%survival+sum(r%cinc,dim=2),spread(1.0_dp,1,m),'Probability conservation')
        if (any(r%cinc < 0.0_dp) .or. any(r%cinc > 1.0_dp)) error stop 'Invalid incidence bounds'
        if (any(r%cinc(2:,:) < r%cinc(:m-1,:)-1.0e-14_dp)) error stop 'Decreasing incidence'
        if (any(r%survival(2:) > r%survival(:m-1)+1.0e-14_dp)) error stop 'Increasing survival'
    end subroutine invariants
end program test_kernel_cumincidence
