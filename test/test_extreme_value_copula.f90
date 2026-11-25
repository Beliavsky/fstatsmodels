program test_extreme_value_copula
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : extreme_value_copula, extreme_value_fit_results, &
        ev_asym_logistic, ev_husler_reiss, ev_asym_mixed, ev_fit_mle
    implicit none
    integer, parameter :: dp=real64
    type(extreme_value_copula) :: model
    type(extreme_value_fit_results) :: fit
    character(len=400) :: filename,filename_fit
    real(dp) :: p1,p2,p3,tail,t,u(2),a,d1,d2,ra,rd1,rd2,rc,rp,rl,rc21,rc12,bestll
    real(dp), allocatable :: data(:,:)
    integer :: unit,ncase,nobs,kind,i,j,points,comparisons,nfit
    real(dp) :: worst,scaled

    filename='test/fixtures/extreme_value_copula_reference.dat'
    filename_fit='test/fixtures/extreme_value_copula_fit_reference.dat'
    call get_command_argument(1,filename,status=i)
    if (i/=0.or.len_trim(filename)==0) filename='test/fixtures/extreme_value_copula_reference.dat'
    call get_command_argument(2,filename_fit,status=i)
    if (i/=0.or.len_trim(filename_fit)==0) filename_fit='test/fixtures/extreme_value_copula_fit_reference.dat'
    comparisons=0;worst=0.0_dp;points=0
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ncase
    do i=1,ncase
        read(unit,*) kind,p1,p2,p3,tail,nobs
        select case(kind)
        case(1)
            model=ev_asym_logistic(p1,p2,p3)
        case(2)
            model=ev_husler_reiss(p1)
        case(3)
            model=ev_asym_mixed(p1,p2)
        case default
            error stop 'unknown reference family'
        end select
        if (model%status/=0) then
            print *,trim(model%message)
            error stop 'invalid reference copula'
        end if
        call check(model%upper_tail_dependence(),tail,1.0e-11_dp)
        do j=1,nobs
            read(unit,*) t,u(1),u(2),ra,rd1,rd2,rc,rp,rl,rc21,rc12
            call model%pickands(t,a,d1,d2)
            call check(a,ra,1.0e-10_dp)
            call check(d1,rd1,1.0e-10_dp)
            call check(d2,rd2,1.0e-10_dp)
            call check(model%cdf(u),rc,1.0e-10_dp)
            call check(model%pdf(u),rp,1.0e-10_dp)
            call check(model%logpdf(u),rl,1.0e-10_dp)
            call check(model%conditional_2_given_1(u),rc21,1.0e-10_dp)
            call check(model%conditional_1_given_2(u),rc12,1.0e-10_dp)
            points=points+1
        end do
    end do
    close(unit)
    model=ev_asym_logistic(0.5_dp,0.5_dp,0.0_dp)
    if (model%status==0) error stop 'invalid theta should be rejected'
    model=ev_asym_logistic(1.1_dp,0.5_dp,0.8_dp)
    if (model%status==0) error stop 'invalid a1 should be rejected'
    model=ev_husler_reiss(0.0_dp)
    if (model%status==0) error stop 'invalid lambda should be rejected'
    model=ev_asym_mixed(0.9_dp,-0.4_dp)
    if (model%status==0) error stop 'invalid mixed parameters should be rejected'
    model=ev_asym_logistic(1.0_dp,1.0_dp,1.0_dp)
    u=[0.31_dp,0.72_dp]
    call check(model%cdf(u),product(u),1.0e-14_dp)
    call check(model%pdf(u),1.0_dp,1.0e-14_dp)
    call check(model%conditional_2_given_1(u),u(2),1.0e-14_dp)
    call check(model%conditional_1_given_2(u),u(1),1.0e-14_dp)
    call check(model%upper_tail_dependence(),0.0_dp,1.0e-14_dp)

    open(newunit=unit,file=trim(filename_fit),status='old',action='read')
    read(unit,*) nfit
    do i=1,nfit
        read(unit,*) kind,nobs,p1,p2,p3,bestll
        allocate(data(nobs,2))
        do j=1,nobs
            read(unit,*) data(j,:)
        end do
        select case(kind)
        case(1)
            fit=ev_fit_mle(data,'asym_logistic',start_params=[p1,p2,p3],max_iter=1800,tol=1.0e-9_dp)
        case(2)
            fit=ev_fit_mle(data,'husler_reiss',start_params=[p1],max_iter=1800,tol=1.0e-9_dp)
        end select
        if (fit%status/=0) then
            print *, 'Fit',i,' status=',fit%status,' message=',trim(fit%message),' iter=',fit%iterations
            error stop 'EV pseudo-likelihood fit failed'
        end if
        if (fit%loglik<bestll-2.0e-3_dp) then
            print *, 'Fit',i,' LL=',fit%loglik,' reference=',bestll
            error stop 'Fitted EV pseudo-likelihood falls below scipy reference'
        end if
        call check(fit%loglik,fit%model%loglik(data),1.0e-14_dp)
        deallocate(data)
    end do
    close(unit)
    print '(a,i0,a,i0,a,i0,a,es12.4)', &
        'PASS: extreme-value copulas ',ncase,' models, ',points,' points, ', &
        comparisons,' comparisons; max scaled error=',worst
    print '(a,i0,a)', 'PASS: ',nfit,' pseudo-MLE reference cases'
contains
    subroutine check(value,reference,tolerance)
        real(dp), intent(in) :: value        !! calculated value
        real(dp), intent(in) :: reference    !! Python oracle
        real(dp), intent(in) :: tolerance    !! absolute difference / (1+abs(reference)) threshold
        if (.not.ieee_is_finite(value)) then
            print *, 'Nonfinite result, expected',reference
            error stop 'nonfinite copula result'
        end if
        scaled=abs(value-reference)/(1.0_dp+abs(reference))
        worst=max(worst,scaled)
        comparisons=comparisons+1
        if (scaled>tolerance) then
            print *, 'Mismatch case=',i,' point=',j,' comparison=',comparisons,' kind=',kind, &
                ' t=',t,' u=',u,' value=',value,' ref=',reference,' scaled error=',scaled, &
                ' tolerance=',tolerance
            error stop 'copula reference mismatch'
        end if
    end subroutine check
end program test_extreme_value_copula
