program test_mddm_lag_selection
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : mddm_select_lag, mddm_lag_selection, lagged_mddm_test_results, &
        lagged_mddm_test, var_mddm_test, mddm_refit_results, mdd_success, mdd_invalid, mdd_budget
    implicit none
    integer, parameter :: dp = real64
    type(lagged_mddm_test_results) :: fit
    type(mddm_refit_results) :: refitted
    type(mddm_lag_selection) :: out, single
    integer :: u, ncase, c, k, b, nc, mode, nn, sel_lag, sel_norm, checks, i
    integer, allocatable :: lags(:)
    real(dp), allocatable :: stat(:,:), p(:,:), adjusted(:,:), null(:)
    real(dp) :: global, y(72,2)
    character(len=1024) :: path
    character(len=10), parameter :: norms(0:2) = [character(len=10) :: 'both','frobenius','spectral']
    path = 'test/fixtures/mddm_lag_selection_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    checks = 0
    do c = 1,ncase
        read(u,*) k,b,nc,mode,sel_lag,sel_norm
        nn = merge(2,1,mode==0)
        allocate(lags(nc),stat(nn,nc),p(nn,nc),adjusted(nn,nc),null(b))
        fit = lagged_mddm_test_results()
        fit%status = mdd_success
        fit%max_lag = k
        fit%nresamples = b
        fit%completed_resamples = b
        allocate(fit%lag_weights(k),fit%scaled_lag_statistic(2,k),fit%scaled_lag_draws(2,k,b))
        read(u,*) lags
        read(u,*) fit%lag_weights
        read(u,*) fit%scaled_lag_statistic
        read(u,*) fit%scaled_lag_draws
        read(u,*) stat
        read(u,*) p
        read(u,*) adjusted
        read(u,*) null
        read(u,*) global
        out = mddm_select_lag(fit,lags,norms(mode))
        call require(out%status==mdd_success,'status')
        call require(out%selected_lag==sel_lag .and. out%selected_norm==sel_norm,'selected lag and norm')
        call require(all(out%lags==lags),'candidate lags')
        call require(all(abs(out%scaled_statistic-stat)<=1.0e-12_dp*max(abs(stat),tiny(1.0_dp))), 'statistics')
        call require(all(abs(out%pvalue-p)<1.0e-14_dp),'marginal probabilities')
        call require(all(abs(out%adjusted_pvalue-adjusted)<1.0e-14_dp),'adjusted probabilities')
        call require(all(abs(out%null_min_pvalue-null)<1.0e-14_dp),'bootstrap minima')
        call require(abs(out%global_pvalue-global)<1.0e-14_dp,'global probability')
        call require(all(out%adjusted_pvalue>=out%pvalue),'adjustment monotonicity')
        call require(abs(out%global_pvalue-minval(out%adjusted_pvalue))<1.0e-14_dp,'global minimum')
        checks = checks+nn*nc*3+b
        deallocate(lags,stat,p,adjusted,null)
    end do
    close(u)
    ! Integration with both original bootstrap sources and all default lags.
    do i = 1,size(y,1)
        y(i,1) = sin(real(i,dp)*1.37_dp)+0.15_dp*cos(real(i,dp)*0.29_dp)
        y(i,2) = cos(real(i,dp)*0.74_dp)+0.35_dp*sin(real(i,dp)*1.98_dp)
    end do
    fit = lagged_mddm_test(y,y,5,known_mean=.true.,joint=.false.,nresamples=49,seed=78)
    call check_integration(fit)
    refitted = var_mddm_test(y,2,5,joint=.false.,nresamples=49,seed=78,wild='mammen')
    call check_integration(refitted)
    out = mddm_select_lag(fit,[2,2])
    call require(out%status==mdd_invalid,'duplicate candidates')
    out = mddm_select_lag(fit,[0])
    call require(out%status==mdd_invalid,'zero candidate')
    out = mddm_select_lag(fit,[6])
    call require(out%status==mdd_invalid,'candidate out of range')
    out = mddm_select_lag(fit,[integer::])
    call require(out%status==mdd_invalid,'empty candidates')
    out = mddm_select_lag(fit,norm='unknown')
    call require(out%status==mdd_invalid,'unknown norm')
    fit%scaled_lag_draws(1,1,1) = ieee_value(0.0_dp,ieee_quiet_nan)
    out = mddm_select_lag(fit)
    call require(out%status==mdd_invalid .and. ieee_is_nan(out%global_pvalue),'nonfinite draws')
    fit%status = mdd_budget
    out = mddm_select_lag(fit)
    call require(out%status==mdd_budget,'upstream failure')
    fit = lagged_mddm_test(y,y,5,joint=.false.)
    out = mddm_select_lag(fit)
    call require(out%status==mdd_invalid,'statistics only')
    ! Large bootstrap count verifies sorting and exact conservative ties.
    fit = lagged_mddm_test_results()
    fit%status = mdd_success
    fit%max_lag = 3
    fit%nresamples = 100000
    fit%completed_resamples = 100000
    fit%lag_weights = [1.0_dp,0.2_dp,0.1_dp]
    allocate(fit%scaled_lag_draws(2,3,100000),fit%scaled_lag_statistic(2,3))
    fit%scaled_lag_draws = 1.0_dp
    fit%scaled_lag_statistic = 1.0_dp
    out = mddm_select_lag(fit)
    call require(out%status==mdd_success .and. out%global_pvalue==1.0_dp,'large tied bootstrap')
    call require(out%selected_lag==1 .and. out%selected_norm==1,'large tie selection')
    do i = 1,100000
        fit%scaled_lag_draws(:,:,i) = real(i,dp)
    end do
    fit%scaled_lag_statistic = 50001.0_dp
    out = mddm_select_lag(fit)
    call require(out%status==mdd_success,'large distinct bootstrap')
    call require(abs(out%global_pvalue-50001.0_dp/100001.0_dp)<1.0e-14_dp,'large distinct rank')
    print '(a,i0,a,i0,a)', 'PASS: ',ncase,' pooled-rank datasets, ',checks,' numerical and validation checks'
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'FAIL: ',label,' case ',c
            error stop 1
        end if
        checks = checks+1
    end subroutine require
    subroutine check_integration(f)
        class(lagged_mddm_test_results), intent(in) :: f
        type(mddm_lag_selection) :: a, s
        integer :: r
        call require(f%status==mdd_success,'upstream fit')
        a = mddm_select_lag(f)
        call require(a%status==mdd_success,'integration status')
        call require(all(a%lags==[1,2,3,4,5]),'all candidates')
        call require(a%first==f%first .and. a%nobs==f%nobs,'common alignment')
        do r = 1,2
            s = mddm_select_lag(f,[5],norms(r))
            call require(s%status==mdd_success,'single candidate status')
            call require(abs(s%global_pvalue-f%pvalue(r))<1.0e-14_dp,'single test equivalence')
            call require(abs(s%scaled_statistic(1,1)-f%scaled_statistic(r))<1.0e-14_dp,'aggregate equivalence')
            call require(abs(a%pvalue(r,5)-s%global_pvalue)<1.0e-14_dp,'same marginal p')
        end do
        call require(a%global_pvalue>=minval(a%pvalue),'multiplicity correction')
    end subroutine check_integration
end program test_mddm_lag_selection
