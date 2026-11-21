program test_kernel_bandwidth
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_kernel_regression, only : kernel_regression_bandwidth, kernel_regression_fit_auto, &
        kernel_regression_aic, kernel_regression_cv, kernel_bandwidth_results, &
        kernel_regression_results, kernel_aic_results, kernel_cv_results
    implicit none
    integer, parameter :: dp = real64
    integer :: u, nc, ic, id, n, k, i, j, st, errors, accepted
    real(dp), allocatable :: y(:), x(:,:), expected(:)
    real(dp) :: obj, scaled, maxbw, maxobj
    character(len=8) :: reg_type, types, criterion
    type(kernel_bandwidth_results) :: selected, selected_vector, bad
    type(kernel_regression_results) :: fitted, fitted_vector
    type(kernel_aic_results) :: aic
    type(kernel_cv_results) :: cv
    errors = 0
    accepted = 0
    maxbw = 0.0_dp
    maxobj = 0.0_dp
    open(newunit=u,file='test/data/kernel_bandwidth_reference.txt',status='old',iostat=st)
    if (st/=0) error stop 'Missing kernel bandwidth Python statsmodels reference fixture'
    read(u,*) nc
    do ic=1,nc
        read(u,*) id,n,k,reg_type,types,criterion
        allocate(y(n),x(n,k),expected(k))
        read(u,*) expected, obj
        read(u,*) y
        do i=1,n
            read(u,*) (x(i,j),j=1,k)
        end do
        if (criterion=='aic') then
            aic=kernel_regression_aic(y,x,expected,reg_type,types)
            if (aic%status/=0) then
                print *, 'AIC failure ',id,trim(aic%message)
                errors=errors+1
            else
                scaled=abs(aic%aic-obj)/max(1.0_dp,abs(obj))
                maxobj=max(maxobj,scaled)
                if (scaled>2.0e-8_dp) then
                    print *, 'AIC mismatch ',id,aic%aic,obj,scaled
                    errors=errors+1
                end if
            end if
        else
            cv=kernel_regression_cv(y,x,expected,reg_type,types)
            if (cv%status/=0) then
                print *, 'CV failure ',id,trim(cv%message)
                errors=errors+1
            else
                scaled=abs(cv%cv_ls-obj)/max(1.0_dp,abs(obj))
                maxobj=max(maxobj,scaled)
                if (scaled>2.0e-8_dp) then
                    print *, 'CV mismatch ',id,cv%cv_ls,obj,scaled
                    errors=errors+1
                end if
            end if
        end if
        selected=kernel_regression_bandwidth(y,x,criterion,reg_type,types)
        if (selected%status/=0) then
            print *, 'Optimization failure ',id,trim(selected%message)
            errors=errors+1
        else
            accepted=accepted+1
            scaled=maxval(abs(selected%bandwidth-expected)/max(1.0_dp,abs(expected)))
            maxbw=max(maxbw,scaled)
            if (scaled>1.0e-2_dp) then
                print *, 'OPT mismatch ',id,trim(criterion),trim(reg_type),trim(types), &
                    ' scale=',scaled,' got:',selected%bandwidth,' ref:',expected, &
                    ' objectives:',selected%objective,obj
                errors=errors+1
            end if
            if (.not. ieee_is_finite(selected%objective)) errors=errors+1
            fitted=kernel_regression_fit_auto(y,x,criterion,reg_type,var_type=types)
            if (fitted%status/=0) then
                print *, 'Auto fit failure ',id,trim(fitted%message)
                errors=errors+1
            else
                if (maxval(abs(fitted%bandwidth-selected%bandwidth))>1.0e-10_dp) errors=errors+1
            end if
            if (k==1) then
                selected_vector=kernel_regression_bandwidth(y,x(:,1),criterion,reg_type,types)
                fitted_vector=kernel_regression_fit_auto(y,x(:,1),criterion,reg_type,var_type=types)
                if (selected_vector%status/=0 .or. fitted_vector%status/=0) then
                    errors=errors+1
                else
                    if (abs(selected_vector%bandwidth(1)-selected%bandwidth(1))>1.0e-10_dp) errors=errors+1
                    if (abs(fitted_vector%bandwidth(1)-selected%bandwidth(1))>1.0e-10_dp) errors=errors+1
                end if
            end if
        end if
        deallocate(y,x,expected)
    end do
    close(u)
    bad=kernel_regression_bandwidth([1.0_dp,2.0_dp], [0.0_dp,1.0_dp], method='aic')
    if (bad%status==0) errors=errors+1
    bad=kernel_regression_bandwidth([1.0_dp,2.0_dp,3.0_dp], [0.0_dp,1.0_dp,2.0_dp],method='bad')
    if (bad%status==0) errors=errors+1
    bad=kernel_regression_bandwidth([1.0_dp,2.0_dp,3.0_dp], [0.0_dp,1.0_dp,2.0_dp], max_evals=1)
    if (bad%status==0) errors=errors+1
    print '(a,i0,a,i0,a,es13.5,a,es13.5,a,i0)', &
        'KernelReg automatic-bandwidth cases=',nc,' optimized=',accepted, &
        ' maximum objective error=',maxobj,' maximum bandwidth error=',maxbw,' errors=',errors
    if (errors/=0) error stop 'KernelReg automatic-bandwidth verification failed'
    print *, 'PASS kernel regression automatic bandwidth'
end program test_kernel_bandwidth
