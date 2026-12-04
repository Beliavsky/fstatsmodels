! SPDX-License-Identifier: MIT
program test_multiple_breaks
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : bai_perron_fit, multiple_break_results, bp_success, bp_invalid, bp_infeasible, bp_budget
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ncase,icase,checks
    real(dp) :: maxerr=0.0_dp
    character(len=512) :: path
    path='test/fixtures/multiple_breaks_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    checks=0
    do icase=1,ncase
        call dataset(unit)
    end do
    close(unit)
    call edges()
    print *, 'PASS: ',ncase,' exhaustive partition datasets, ',checks,' checks; max scaled error=',maxerr
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'Dataset ',icase,': ',label
            error stop 'Multiple-break regression test failed'
        end if
        checks=checks+1
    end subroutine check

    subroutine near(a,b,sc,label)
        real(dp), intent(in) :: a,b,sc
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=abs(a-b)/max(abs(b),sc,tiny(1.0_dp))
        maxerr=max(maxerr,err)
        if (.not.(err<=2.0e-9_dp)) then
            print *, 'Actual, expected, scaled error:',a,b,err
            call check(.false.,label)
        end if
        checks=checks+1
    end subroutine near

    subroutine dataset(u)
        integer, intent(in) :: u
        integer :: n,p,h,m,mode,fixed,selected,i,j,k,feasible,a,e
        real(dp), allocatable :: x(:,:),y(:),b(:),xs(:)
        real(dp) :: ssr,ls,aic,bic,ys
        integer, allocatable :: dates(:)
        type(multiple_break_results) :: fit
        read(u,*) n,p,h,m,mode,fixed,selected
        allocate(x(n,p),y(n),b(p),xs(p))
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        ys=maxval(abs(y))
        xs=maxval(abs(x),dim=1)
        select case(mode)
        case(0)
            fit=bai_perron_fit(y,x,max_breaks=m,min_size=h)
        case(1)
            fit=bai_perron_fit(y,x,max_breaks=m,min_size=h,criterion='AIC')
        case(2)
            fit=bai_perron_fit(y,x,max_breaks=m,min_size=h,nbreaks=fixed)
        end select
        call check(fit%nobs==n.and.fit%nvars==p.and.fit%min_size==h.and.fit%max_breaks==m,'metadata')
        call check(lbound(fit%ssr_path,1)==0.and.ubound(fit%ssr_path,1)==m,'path bounds')
        do k=0,m
            read(u,*) feasible
            call check(fit%feasible(k).eqv.(feasible==1),'path feasibility')
            if (feasible==0) then
                call check(ieee_is_nan(fit%ssr_path(k)),'missing SSR')
                cycle
            end if
            allocate(dates(k))
            read(u,*) ssr,ls,aic,bic,dates
            call near(fit%ssr_path(k),ssr,0.0_dp,'optimal path SSR')
            call near(fit%log_ssr_path(k),ls,1.0_dp,'log SSR')
            call near(fit%aic(k),aic,1.0_dp,'path AIC')
            call near(fit%bic(k),bic,1.0_dp,'path BIC')
            call check(all(fit%break_path(1:k,k)==dates),'globally optimal dates')
            call check(all(fit%break_path(k+1:m,k)==0),'unused path slots')
            deallocate(dates)
        end do
        if (selected<0) then
            call check(fit%status==bp_infeasible,'infeasible fixed count')
            return
        end if
        call check(fit%status==bp_success,'status')
        call check(fit%nbreaks==selected,'selected count')
        call check(all(fit%breaks==fit%break_path(1:selected,selected)),'selected dates')
        call near(fit%ssr,sum(fit%segment_ssr),0.0_dp,'segment sum of squares')
        a=1
        do k=1,selected+1
            e=n
            if (k<=selected) e=fit%breaks(k)
            call check(e-a+1>=h,'minimum segment length')
            read(u,*) ssr,b
            call near(fit%segment_ssr(k),ssr,0.0_dp,'segment SSR')
            do j=1,p
                call near(fit%params(j,k),b(j),ys/xs(j),'regime coefficients')
            end do
            do i=a,e
                call check(fit%regime(i)==k,'regime membership')
                call near(fit%fittedvalues(i),dot_product(x(i,:),b),ys,'fitted values')
                call near(fit%resid(i),y(i)-dot_product(x(i,:),b),ys,'residuals')
            end do
            a=e+1
        end do
    end subroutine dataset

    subroutine edges()
        type(multiple_break_results) :: fit
        real(dp) :: y(24),x(24,2),nan,large(12000),sing(24,2)
        integer :: i
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        y(1:8)=1.0_dp
        y(9:16)=4.0_dp
        y(17:24)=-3.0_dp
        fit=bai_perron_fit(y,max_breaks=4,min_size=4)
        call check(fit%status==bp_success.and.fit%nbreaks==2,'noiseless mean changes')
        call check(all(fit%breaks==[8,16]),'break after observation convention')
        call check(maxval(abs(fit%params(1,:)-[1.0_dp,4.0_dp,-3.0_dp]))<1e-13_dp,'mean coefficients')
        fit=bai_perron_fit(y,nbreaks=2,min_size=4)
        call check(fit%status==bp_success.and.fit%max_breaks==2,'fixed count without max_breaks')
        fit=bai_perron_fit(y,max_breaks=0)
        call check(fit%status==bp_success.and.size(fit%breaks)==0,'no break')
        call near(fit%params(1,1),sum(y)/24.0_dp,1.0_dp,'single mean')
        fit=bai_perron_fit(spread(0.0_dp,1,24),max_breaks=4,min_size=4)
        call check(fit%status==bp_success.and.fit%nbreaks==0,'zero response')
        call check(all(fit%ssr_path==0.0_dp),'exact zero SSR')
        fit=bai_perron_fit(spread(7.0_dp,1,24),max_breaks=4,min_size=4)
        call check(fit%status==bp_success.and.fit%nbreaks==0,'constant response')
        sing=1.0_dp
        fit=bai_perron_fit(y,sing,max_breaks=2,min_size=4)
        call check(fit%status==bp_infeasible.and..not.any(fit%feasible),'globally singular design')
        x(:,1)=1.0_dp
        x(:,2)=0.0_dp
        x(12,2)=1.0_dp
        fit=bai_perron_fit(y,x,max_breaks=3,min_size=4)
        call check(fit%status==bp_success.and.fit%nbreaks==0,'only zero-break model feasible')
        call check(.not.any(fit%feasible(1:3)),'rank restriction for each regime')
        fit=bai_perron_fit(y,x,max_breaks=3,min_size=4,nbreaks=1)
        call check(fit%status==bp_infeasible,'fixed infeasible rank')
        fit=bai_perron_fit(y,x(1:23,:),max_breaks=2)
        call check(fit%status==bp_invalid,'shape mismatch')
        fit=bai_perron_fit(y,x,max_breaks=2,min_size=2)
        call check(fit%status==bp_invalid,'too short for model')
        fit=bai_perron_fit(y,max_breaks=10,min_size=4)
        call check(fit%status==bp_invalid,'too many breaks')
        fit=bai_perron_fit(y,max_breaks=1,nbreaks=2)
        call check(fit%status==bp_invalid,'fixed count out of range')
        fit=bai_perron_fit(y,criterion='other')
        call check(fit%status==bp_invalid,'unknown criterion')
        y(3)=nan
        fit=bai_perron_fit(y)
        call check(fit%status==bp_invalid,'nonfinite response')
        y(3)=1.0_dp
        x(3,2)=nan
        fit=bai_perron_fit(y,x)
        call check(fit%status==bp_invalid,'nonfinite design')
        do i=1,size(large)
            large(i)=cos(real(i,dp))
        end do
        fit=bai_perron_fit(large,max_breaks=3,min_size=10)
        call check(fit%status==bp_budget,'quadratic work guard')
        fit=bai_perron_fit(large,max_breaks=0)
        call check(fit%status==bp_success,'linear-time zero-break fit')
        call near(fit%params(1,1),sum(large)/real(size(large),dp),1.0_dp,'large zero-break fit')
    end subroutine edges
end program test_multiple_breaks
