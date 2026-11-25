! SPDX-License-Identifier: MIT
program test_censored_kernel_regression
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : censored_kernel_fit, censored_kernel_cv, &
        censored_kernel_weights, censored_kernel_fit_auto, censored_kernel_bandwidth, &
        censored_kernel_results, censored_kernel_cv_results, censored_kernel_bandwidth_results
    implicit none
    integer :: unit, io, ncases, c, n, k, m, i, j, checks, status
    real(dp) :: cap, exp_cv, largest, nan
    real(dp), parameter :: query(3)=[0.1_dp,1.7_dp,3.6_dp]
    real(dp), allocatable :: bw(:), y(:), x(:,:), xpred(:,:), target_w(:), &
        target_mu(:), target_slopes(:,:), weights(:)
    type(censored_kernel_results) :: fit, automatic
    type(censored_kernel_cv_results) :: cv
    type(censored_kernel_bandwidth_results) :: chosen
    character(len=512) :: filename

    call get_command_argument(1,filename,status=io)
    if (io/=0 .or. len_trim(filename)==0) filename='test/fixtures/censored_kernel_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=io)
    if (io/=0) error stop 'Cannot open censored-kernel fixture'
    read(unit,*) ncases
    checks=0
    largest=0.0_dp
    do c=1,ncases
        read(unit,*) n,k,m,cap
        allocate(bw(k),y(n),x(n,k),xpred(m,k),target_w(n),target_mu(m),target_slopes(m,k))
        read(unit,*) bw
        read(unit,*) y
        do j=1,k
            read(unit,*) x(:,j)
        end do
        do j=1,k
            read(unit,*) xpred(:,j)
        end do
        read(unit,*) target_w
        read(unit,*) target_mu
        do j=1,k
            read(unit,*) target_slopes(:,j)
        end do
        read(unit,*) exp_cv
        call censored_kernel_weights(y,cap,weights,status)
        if (status/=0) error stop 'Invalid event weight status'
        do i=1,n
            call near(weights(i),target_w(i),'KM weight')
        end do
        fit=censored_kernel_fit(y,x,bw,censor_value=cap,reg_type='ll',xvals=xpred)
        if (fit%status/=0) then
            print *, 'case',c,' failed:',trim(fit%message)
            error stop 'Local-linear fit failed'
        end if
        if (fit%nobs/=n .or. fit%nvars/=k .or. fit%npred/=m) error stop 'Fit metadata mismatch'
        do i=1,n
            call near(fit%censor_weights(i),target_w(i),'Fit KM weight')
        end do
        do i=1,m
            call near(fit%mean(i),target_mu(i),'Predicted mean')
            do j=1,k
                call near(fit%marginal_effects(i,j),target_slopes(i,j),'Local slope')
            end do
        end do
        cv=censored_kernel_cv(y,x,bw,cap,'ll')
        if (cv%status/=0) then
            print *, 'case',c,' failed:',trim(cv%message)
            error stop 'LOO CV failed'
        end if
        call near(cv%cv_ls,exp_cv,'LOO CV')
        deallocate(bw,y,x,xpred,target_w,target_mu,target_slopes,weights)
    end do
    close(unit)

    ! Independent 1D linear-system check: the local-linear slopes of a perfect
    ! affine regression must equal its true slope without censoring.
    fit=censored_kernel_fit([1.5_dp,3.5_dp,5.5_dp,7.5_dp,9.5_dp], &
        [0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp],0.8_dp, &
        xvals=query)
    if (fit%status/=0) error stop 'Univariate fit failed'
    do i=1,3
        call near(fit%mean(i),1.5_dp+2.0_dp*query(i),'Univariate affine mean')
        call near(fit%marginal_effects(i,1),2.0_dp,'Univariate affine slope')
    end do
    fit=censored_kernel_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp,3.0_dp],0.8_dp,censor_value=4.0_dp,reg_type='lc',xvals=[0.5_dp])
    if (fit%status/=0) error stop 'Local constant censored fit failed'
    if (.not.ieee_is_finite(fit%mean(1))) error stop 'Local constant returned nonfinite mean'
    if (fit%censor_weights(4)/=0.0_dp) error stop 'Censored outcome must have zero KM weight'
    chosen=censored_kernel_bandwidth([2.0_dp,3.0_dp,4.0_dp,5.0_dp,4.0_dp,6.0_dp,5.0_dp,7.0_dp,8.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp], &
        initial_bw=1.0_dp,max_iterations=2)
    if (chosen%status/=0 .or. chosen%objective<0.0_dp) error stop 'Auto bandwidth failed'
    cv=censored_kernel_cv([2.0_dp,3.0_dp,4.0_dp,5.0_dp,4.0_dp,6.0_dp,5.0_dp,7.0_dp,8.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp],1.0_dp)
    if (cv%status/=0) error stop 'Initial CV failed'
    if (chosen%objective>cv%cv_ls+1.0e-10_dp) error stop 'Bandwidth search worsened CV'
    automatic=censored_kernel_fit_auto([2.0_dp,3.0_dp,4.0_dp,5.0_dp,4.0_dp,6.0_dp,5.0_dp,7.0_dp,8.0_dp], &
        [0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp], &
        initial_bw=1.0_dp,max_iterations=2)
    if (automatic%status/=0) error stop 'Auto fit failed'
    call near(automatic%cv_ls,chosen%objective,'Auto-fit CV')
    fit=censored_kernel_fit([real(dp)::],reshape([real(dp)::],[0,1]),[0.6_dp])
    if (fit%status==0) error stop 'Empty data accepted'
    fit=censored_kernel_fit([1.0_dp,2.0_dp],[0.0_dp,1.0_dp],-1.0_dp)
    if (fit%status==0) error stop 'Negative bandwidth accepted'
    fit=censored_kernel_fit([3.0_dp,3.0_dp,3.0_dp],[0.0_dp,1.0_dp,2.0_dp],0.7_dp,censor_value=3.0_dp)
    if (fit%status==0) error stop 'All-censored data accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=censored_kernel_fit([1.0_dp,nan,3.0_dp],[0.0_dp,1.0_dp,2.0_dp],0.7_dp)
    if (fit%status==0) error stop 'Nonfinite y accepted'
    fit=censored_kernel_fit([1.0_dp,2.0_dp],[0.0_dp,1.0_dp],0.7_dp,reg_type='bad')
    if (fit%status==0) error stop 'Invalid regression type accepted'
    print '(a,i0,a,i0,a,es12.4)', 'PASS ',ncases,' reference cases, ',checks, &
        ' scalar comparisons; largest scaled discrepancy ',largest
contains
    subroutine near(got,want,what)
        real(dp), intent(in) :: got                 !! Fortran numerical result
        real(dp), intent(in) :: want                !! Python reference
        character(len=*), intent(in) :: what        !! Quantity compared
        real(dp) :: discrepancy
        checks=checks+1
        discrepancy=abs(got-want)/(1.0_dp+abs(want))
        largest=max(largest,discrepancy)
        if (.not.ieee_is_finite(got) .or. discrepancy>1.0e-9_dp) then
            print *, 'case ',c,' ',trim(what),' got ',got,' want ',want
            error stop 'Censored kernel reference discrepancy'
        end if
    end subroutine near
end program test_censored_kernel_regression
