program test_genpareto
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use statsmodels, only : genpareto_pdf, genpareto_logpdf, genpareto_cdf, genpareto_logcdf, genpareto_sf, genpareto_logsf, &
        genpareto_ppf, genpareto_isf, genpareto_moment, genpareto_entropy, genpareto_rvs, &
        genpareto2_pdf, genpareto2_logpdf, genpareto2_cdf, genpareto2_sf, genpareto2_ppf, genpareto2_isf, &
        paramstopot, paramsfrompot, meanexcess, meanexcess_emp, genpareto_fit, genpareto_fit_results, &
        pot_fit, pot_results, pot_threshold_diagnostics, pot_threshold_result
    implicit none
    type(genpareto_fit_results) :: fit, rescaled
    type(pot_results) :: pot
    type(pot_threshold_result), allocatable :: diag(:)
    real(dp) :: xi,b,a,x,p,q,r,ref(3),err,maxerr,fiterr,qerr,lo,hi,fixed,s1,b1,s2,b2,inf,avg,es
    real(dp), allocatable :: data(:),threshold(:),excess(:),condmean(:),draws(:)
    integer, allocatable :: counts(:),seed(:)
    integer :: i,n,j,m,unit,nfit,flag,ncheck,nseed,nfit_boundary,nfit_regular
    character(512) :: path
    path = 'test/fixtures/genpareto_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) n
    maxerr = 0.0_dp
    fiterr = 0.0_dp
    qerr = 0.0_dp
    ncheck = 0
    nfit_boundary = 0
    nfit_regular = 0
    do i=1,n
        read(unit,*) xi,b,a,x,ref
        call check([genpareto_logpdf(x,xi,b,a),genpareto_logcdf(x,xi,b,a),genpareto_logsf(x,xi,b,a)], &
            ref,2.0e-10_dp,'log probabilities')
        call check([genpareto_pdf(x,xi,b,a),genpareto_cdf(x,xi,b,a),genpareto_sf(x,xi,b,a)], &
            exp(ref),2.0e-10_dp,'probabilities')
        call check([genpareto2_pdf(x,-xi,b,a),genpareto2_logpdf(x,-xi,b,a),genpareto2_cdf(x,-xi,b,a), &
            genpareto2_sf(x,-xi,b,a)], [exp(ref(1)),ref(1),exp(ref(2)),exp(ref(3))],2.0e-10_dp,'reversed sign')
        call check([genpareto_cdf(x,xi,b,a)+genpareto_sf(x,xi,b,a)],[1.0_dp],1.0e-14_dp,'complement')
    end do
    print '(a,i0,a,es12.4)', 'PASS ',n,' probability cases; max scaled discrepancy ',maxerr
    read(unit,*) m
    do i=1,m
        read(unit,*) xi,b,p,q,r
        call check_quantile(genpareto_ppf(p,xi,b),q)
        call check_quantile(genpareto_isf(p,xi,b),r)
        call check_quantile(genpareto2_ppf(p,-xi,b),q)
        call check_quantile(genpareto2_isf(p,-xi,b),r)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',2*m,' quantiles; max relative discrepancy ',qerr
    read(unit,*) nfit
    do i=1,nfit
        read(unit,*) j,flag
        read(unit,*) lo,hi,fixed,ref
        allocate(data(j))
        read(unit,*) data
        if (flag == 1) then
            fit = genpareto_fit(data,lo,hi,fixed_shape=fixed)
            rescaled = genpareto_fit(100.0_dp*data,lo,hi,fixed_shape=fixed)
        else
            fit = genpareto_fit(data,lo,hi)
            rescaled = genpareto_fit(100.0_dp*data,lo,hi)
        end if
        err = maxval(abs([fit%shape,fit%scale,fit%loglike]-ref)/max(1.0_dp,abs(ref)))
        fiterr = max(fiterr,err)
        if (.not. fit%converged .or. err > 5.0e-6_dp .or. .not. ieee_is_finite(err)) then
            print *, 'fit ',i,' status ',fit%status,fit%message
            print *, 'actual ',fit%shape,fit%scale,fit%loglike
            print *, 'ref ',ref,'err ',err
            error stop 'GPD MLE'
        end if
        ncheck = ncheck+3
        call check([fit%loglike],[sum(genpareto_logpdf(data,fit%shape,fit%scale))],1.0e-10_dp,'likelihood at result')
        call check([rescaled%shape,rescaled%scale/100.0_dp,rescaled%loglike+real(j,dp)*log(100.0_dp)], &
            [fit%shape,fit%scale,fit%loglike],2.0e-9_dp,'rescaling fit')
        if (fit%at_boundary) nfit_boundary = nfit_boundary+1
        if (fit%inference_valid) then
            nfit_regular = nfit_regular+1
            xi = fit%shape
            b = fit%scale
            if (flag == 0) then
                call check([fit%cov(1,1),fit%cov(1,2),fit%cov(2,2)], &
                    [(1.0_dp+xi)**2,-b*(1.0_dp+xi),2.0_dp*b*b*(1.0_dp+xi)]/real(j,dp),1.0e-13_dp,'Fisher covariance')
            else
                call check([fit%cov(1,1),fit%cov(1,2),fit%cov(2,2)], &
                    [0.0_dp,0.0_dp,b*b*(1.0_dp+2.0_dp*xi)/real(j,dp)],1.0e-13_dp,'fixed shape covariance')
            end if
        else
            if (.not. all(ieee_is_nan(fit%bse))) error stop 'unavailable inference'
        end if
        deallocate(data)
    end do
    close(unit)
    print '(a,i0,a,es12.4,a,i0,a,i0)', 'PASS ',nfit,' fits; max scaled error ',fiterr, &
        '; boundary ',nfit_boundary,'; regular inference ',nfit_regular
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    call check([genpareto_cdf(-1.0_dp,0.5_dp),genpareto_sf(-1.0_dp,0.5_dp), &
        genpareto_pdf(-1.0_dp,0.5_dp),genpareto_pdf(2.0_dp,-0.5_dp)], [0.0_dp,1.0_dp,0.0_dp,0.0_dp], &
        1.0e-14_dp,'support')
    call check([genpareto_pdf(1.0_dp,-1.0_dp),genpareto_sf(1.0_dp,-1.0_dp)], &
        [1.0_dp,0.0_dp],1.0e-14_dp,'uniform endpoint')
    if (genpareto_pdf(0.5_dp,-2.0_dp) /= inf) error stop 'singular endpoint'
    if (genpareto_ppf(1.0_dp,0.0_dp) /= inf .or. genpareto_isf(0.0_dp,0.2_dp) /= inf) error stop 'infinite endpoint'
    if (.not. ieee_is_nan(genpareto_cdf(0.0_dp,0.1_dp,0.0_dp))) error stop 'invalid scale'
    if (.not. ieee_is_nan(genpareto_ppf(-0.1_dp,0.0_dp))) error stop 'invalid probability'
    call check([genpareto_moment(0,0.7_dp),genpareto_moment(1,0.25_dp,3.0_dp), &
        genpareto_moment(2,0.25_dp,3.0_dp),genpareto_entropy(-0.5_dp,2.0_dp)], &
        [1.0_dp,4.0_dp,48.0_dp,0.5_dp+log(2.0_dp)],1.0e-13_dp,'moments and entropy')
    if (genpareto_moment(2,0.5_dp) /= inf .or. meanexcess(1.0_dp,1.0_dp,2.0_dp) /= inf) error stop 'infinite moment'
    call check([meanexcess(5.0_dp,0.5_dp,10.0_dp),meanexcess(5.0_dp,-0.5_dp,10.0_dp,.true.)], &
        [25.0_dp,25.0_dp],1.0e-14_dp,'mean excess')
    call paramstopot(2.0_dp,0.3_dp,3.0_dp,s1,b1)
    call paramsfrompot(2.0_dp,s1,b1,s2,b2)
    call check([s1,b1,s2,b2],[0.3_dp,3.6_dp,0.3_dp,3.0_dp],1.0e-14_dp,'threshold conversion')
    call paramstopot(2.0_dp,-0.3_dp,3.0_dp,s1,b1,legacy_sign=.true.)
    call paramsfrompot(2.0_dp,s1,b1,s2,b2,legacy_sign=.true.)
    call check([s1,b1,s2,b2],[-0.3_dp,3.6_dp,-0.3_dp,3.0_dp],1.0e-14_dp,'legacy threshold conversion')
    if (.not. ieee_is_nan(meanexcess(10.0_dp,-0.5_dp,1.0_dp))) error stop 'threshold outside support'
    data = [1.0_dp,7.0_dp,3.0_dp,1.0_dp,5.0_dp,3.0_dp,9.0_dp,9.0_dp,0.0_dp]
    do j=1,2
        call meanexcess_emp(data,threshold,excess,condmean,counts,inclusive=j==2)
        do i=1,size(data)
            if (j == 1) then
                draws = pack(data,data>threshold(i))
            else
                draws = pack(data,data>=threshold(i))
            end if
            if (counts(i) /= size(draws)) error stop 'exceedance count'
            if (size(draws) == 0) then
                if (.not. ieee_is_nan(excess(i))) error stop 'empty tail'
            else
                avg = sum(draws-threshold(i))/real(size(draws),dp)
                call check([excess(i),condmean(i)],[avg,avg+threshold(i)],1.0e-14_dp,'empirical mean excess')
            end if
        end do
    end do
    ! Exact fixed-shape exponential fit with two tied threshold values.
    data = [0.0_dp,1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp]
    pot = pot_fit(data,2.0_dp,fixed_shape=0.0_dp)
    if (.not. pot%fit%converged .or. pot%nexceed /= 6 .or. pot%nobs /= 10) error stop 'POT counts'
    call check([pot%fit%scale,pot%exceedance_rate,pot%sf(2.0_dp),pot%var(0.4_dp)], &
        [3.5_dp,0.6_dp,0.6_dp,2.0_dp],1.0e-14_dp,'POT fixed-shape fit')
    q = 2.0_dp+3.5_dp*log(60.0_dp)
    es = q+3.5_dp
    call check([pot%var(0.99_dp),pot%expected_shortfall(0.99_dp),pot%return_level(100.0_dp),pot%isf(0.01_dp)], &
        [q,es,q,q],1.0e-14_dp,'tail risk')
    call check([pot%sf(q)],[0.01_dp],1.0e-14_dp,'tail probability')
    if (.not. ieee_is_nan(pot%var(0.2_dp)) .or. .not. ieee_is_nan(pot%sf(1.0_dp))) error stop 'outside modeled tail'
    ! Positive, bounded and infinite-mean fitted tails.
    pot = pot_fit(data,2.0_dp,fixed_shape=-0.25_dp)
    if (.not. pot%fit%converged) error stop 'bounded POT fit'
    q = pot%var(0.99_dp)
    call check([pot%sf(q),pot%expected_shortfall(0.99_dp)], &
        [0.01_dp,q+(pot%fit%scale-0.25_dp*(q-pot%threshold))/1.25_dp],1.0e-13_dp,'bounded tail risk')
    pot = pot_fit(data,2.0_dp,fixed_shape=1.2_dp)
    if (.not. pot%fit%converged .or. pot%expected_shortfall(0.99_dp) /= inf) error stop 'infinite expected shortfall'
    diag = pot_threshold_diagnostics(data,[0.0_dp,2.0_dp,8.0_dp])
    call check([diag(1)%empirical_mean_excess,diag(2)%empirical_mean_excess], &
        [sum(data)/9.0_dp,3.5_dp],1.0e-14_dp,'threshold diagnostics')
    if (diag(3)%model%nexceed /= 0 .or. diag(3)%model%fit%converged) error stop 'empty threshold diagnostic'
    fit = genpareto_fit([0.0_dp,1.0_dp,2.0_dp])
    if (fit%converged) error stop 'zero exceedance'
    fit = genpareto_fit([1.0_dp,1.0_dp,1.0_dp])
    if (fit%converged) error stop 'constant data'
    ! Fixed scale likelihood with a ratio of largest to typical observations > 1e80.
    data = [1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,1.0e80_dp]
    fit = genpareto_fit(data,fixed_shape=2.0_dp)
    if (.not. fit%converged .or. fit%scale < 0.01_dp .or. fit%scale > 20.0_dp) error stop 'wide range fit'
    call check([3.0_dp*sum(data/(fit%scale+2.0_dp*data))/real(size(data),dp)], &
        [1.0_dp],2.0e-13_dp,'wide range scale score')
    call check([genpareto_logsf(1.0e200_dp,1.0_dp,1.0e-200_dp)], &
        [-400.0_dp*log(10.0_dp)],1.0e-14_dp,'overflow-safe log survival')
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = 295
    call random_seed(put=seed)
    draws = genpareto_rvs(200000,-0.25_dp,2.0_dp)
    if (any(draws < 0.0_dp) .or. any(draws > 8.0_dp)) error stop 'random variate support'
    call check([sum(draws)/real(size(draws),dp),sum(draws**2)/real(size(draws),dp)], &
        [genpareto_moment(1,-0.25_dp,2.0_dp),genpareto_moment(2,-0.25_dp,2.0_dp)],0.012_dp,'random variate moments')
    print '(a,i0,a)', 'PASS ',ncheck,' scalar checks, including 200000 random variates and POT diagnostics'
contains
    subroutine check(actual,target,tol,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: target(:)
        real(dp), intent(in) :: tol
        character(*), intent(in) :: label
        real(dp) :: e
        e = maxval(abs(actual-target)/max(1.0_dp,abs(target)))
        ncheck = ncheck+size(actual)
        if (tol < 0.01_dp) maxerr = max(maxerr,e)
        if (e > tol .or. .not. all(ieee_is_finite(actual))) then
            print *, label, ' case ',i,' discrepancy ',e
            print *, 'actual ',actual
            print *, 'target ',target
            error stop 'numerical check'
        end if
    end subroutine check
    subroutine check_quantile(actual,target)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: target
        real(dp) :: e
        e = abs(actual-target)/max(tiny(1.0_dp),abs(target))
        ncheck = ncheck+1
        qerr = max(qerr,e)
        if (e > 2.0e-10_dp .or. .not. ieee_is_finite(actual)) then
            print *, 'quantile ',i,' xi scale p ',xi,b,p,' actual ',actual,' expected ',target
            error stop 'quantile check'
        end if
    end subroutine check_quantile
end program test_genpareto
