! SPDX-License-Identifier: MIT
program test_varmax
    !! Compare fixed-parameter VARMAX output with independent statsmodels 0.14.6 fixtures.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels_varmax, only : varmax_fit, varmax_results, varmax_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,i
    character(len=100) :: name
    open(newunit=u,file='test/data/varmax_cases.txt',action='read',status='old')
    read(u,*) ncases
    do i=1,ncases
        read(u,'(a)') name
        call check_case(trim(name))
    end do
    close(u)
    call check_invalid()
    print '(a,i0,a)', 'VARMAX: ',ncases,' fixed-parameter statsmodels reference cases passed'
contains
    subroutine read_vec(unit,a)
        integer, intent(in) :: unit        !! Fixture unit
        real(dp), intent(out) :: a(:)     !! Vector, Fortran order
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_vec

    subroutine read_mat(unit,a)
        integer, intent(in) :: unit        !! Fixture unit
        real(dp), intent(out) :: a(:,:)   !! Matrix, column major
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_mat

    subroutine read_cube(unit,a)
        integer, intent(in) :: unit       !! Fixture unit
        real(dp), intent(out) :: a(:,:,:) !! Cubic tensor, column major
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_cube

    subroutine read_hyper(unit,a)
        integer, intent(in) :: unit        !! Fixture unit
        real(dp), intent(out) :: a(:,:,:,:) !! 4-dimensional tensor
        character(len=1) :: skip
        if (size(a)>0) then
            read(unit,*) a
        else
            read(unit,'(a)') skip
        end if
    end subroutine read_hyper

    subroutine check_close(name,a,b)
        character(len=*), intent(in) :: name !! Quantity tested
        real(dp), intent(in) :: a(:)           !! Fortran values
        real(dp), intent(in) :: b(:)           !! statsmodels references
        real(dp) :: err,scale
        logical, allocatable :: valid(:)
        if (size(a)/=size(b)) error stop 'Wrong reference array size'
        valid=.not.ieee_is_nan(b)
        if (any(ieee_is_nan(a).neqv.ieee_is_nan(b))) then
            print '(a)', 'NaN mismatch in '//trim(name)
            error stop 'VARMAX NaN mismatch'
        end if
        if (.not.all(ieee_is_finite(pack(a,valid)))) error stop 'VARMAX nonfinite numerical value'
        if (count(valid)==0) return
        err=maxval(abs(pack(a-b,valid)))
        scale=1.0_dp+maxval(abs(pack(b,valid)))
        if (err>5.0e-7_dp*scale) then
            print '(a,a,a,es15.7,a,es15.7)', 'Mismatch in ',trim(name),': ',err,' tolerance ',5.0e-7_dp*scale
            error stop 'VARMAX statsmodels reference mismatch'
        end if
    end subroutine check_close

    subroutine check_case(name)
        character(len=*), intent(in) :: name !! Fixture basename
        integer :: u,nobs,n,p,q,nx,kt,measure,known,off,steps,ns
        character(len=20) :: ctype
        character(len=2) :: trend
        character(len=200) :: path
        real(dp), allocatable :: y(:,:),ar(:,:,:),ma(:,:,:),coef(:,:),beta(:,:),cov(:,:),meas(:)
        real(dp), allocatable :: exog(:,:),future(:,:),a0(:),p0(:,:),pred(:,:),filt(:,:),smooth(:,:)
        real(dp), allocatable :: pred_cov(:,:,:),fitted(:,:),fe(:,:,:),llobs(:),fmean(:,:),fvar(:,:)
        real(dp), allocatable :: fcov(:,:,:,:),trans(:,:),noise(:,:),lastcov(:,:)
        real(dp) :: llf
        type(varmax_results) :: res
        type(varmax_forecast_results) :: fc
        path='test/data/varmax_'//name//'.txt'
        open(newunit=u,file=path,action='read',status='old')
        read(u,*) nobs,n,p,q,nx,kt,trend,ctype,measure,known,off,steps
        ns=n*(max(1,p)+q)
        allocate(y(nobs,n),ar(n,n,p),ma(n,n,q),coef(n,kt),beta(n,nx),cov(n,n),meas(n), &
            exog(nobs,nx),future(steps,nx),a0(ns),p0(ns,ns),pred(ns,nobs),filt(ns,nobs),smooth(ns,nobs), &
            pred_cov(ns,ns,nobs),fitted(nobs,n),fe(n,n,nobs),llobs(nobs),fmean(steps,n),fvar(steps,n), &
            fcov(n,n,steps,steps),trans(ns,ns),noise(ns,ns),lastcov(ns,ns))
        call read_mat(u,y)
        call read_cube(u,ar)
        call read_cube(u,ma)
        call read_mat(u,coef)
        call read_mat(u,beta)
        call read_mat(u,cov)
        call read_vec(u,meas)
        call read_mat(u,exog)
        call read_mat(u,future)
        call read_vec(u,a0)
        call read_mat(u,p0)
        read(u,*) llf
        call read_mat(u,pred)
        call read_mat(u,filt)
        call read_mat(u,smooth)
        call read_cube(u,pred_cov)
        call read_mat(u,fitted)
        call read_cube(u,fe)
        call read_vec(u,llobs)
        call read_mat(u,fmean)
        call read_mat(u,fvar)
        call read_hyper(u,fcov)
        call read_mat(u,trans)
        call read_mat(u,noise)
        call read_mat(u,lastcov)
        close(u)
        if (measure/=0) then
            if (known/=0) then
                res=varmax_fit(y,p,q,ar=ar,ma=ma,trend=trim(trend),trend_coeff=coef, &
                    exog=exog,beta=beta,error_cov=cov,error_cov_type=trim(ctype), &
                    measurement_error=.true.,measurement_variance=meas,optimized=.false., &
                    initial_state=a0,initial_covariance=p0,trend_offset=off)
            else
                res=varmax_fit(y,p,q,ar=ar,ma=ma,trend=trim(trend),trend_coeff=coef, &
                    exog=exog,beta=beta,error_cov=cov,error_cov_type=trim(ctype), &
                    measurement_error=.true.,measurement_variance=meas,optimized=.false.,trend_offset=off)
            end if
        else if (known/=0) then
            res=varmax_fit(y,p,q,ar=ar,ma=ma,trend=trim(trend),trend_coeff=coef, &
                exog=exog,beta=beta,error_cov=cov,error_cov_type=trim(ctype), &
                optimized=.false.,initial_state=a0,initial_covariance=p0,trend_offset=off)
        else
            res=varmax_fit(y,p,q,ar=ar,ma=ma,trend=trim(trend),trend_coeff=coef, &
                exog=exog,beta=beta,error_cov=cov,error_cov_type=trim(ctype), &
                optimized=.false.,trend_offset=off)
        end if
        if (res%status/=0) then
            print '(a)', name//': '//res%message
            error stop 'VARMAX model evaluation failed'
        end if
        call check_close(name//' llf',[res%llf],[llf])
        call check_close(name//' predicted',reshape(res%predicted_state,[size(pred)]),reshape(pred,[size(pred)]))
        call check_close(name//' filtered',reshape(res%filtered_state,[size(filt)]),reshape(filt,[size(filt)]))
        call check_close(name//' smoothed',reshape(res%smoothed_state,[size(smooth)]),reshape(smooth,[size(smooth)]))
        call check_close(name//' predicted P',reshape(res%predicted_cov,[size(pred_cov)]), &
            reshape(pred_cov,[size(pred_cov)]))
        call check_close(name//' fitted',reshape(res%fittedvalues,[size(fitted)]),reshape(fitted,[size(fitted)]))
        call check_close(name//' F',reshape(res%forecast_error_cov,[size(fe)]),reshape(fe,[size(fe)]))
        call check_close(name//' loglikeobs',res%loglikeobs,llobs)
        call check_close(name//' transition',reshape(res%transition,[size(trans)]),reshape(trans,[size(trans)]))
        call check_close(name//' noise',reshape(res%state_noise,[size(noise)]),reshape(noise,[size(noise)]))
        call check_close(name//' final P',reshape(res%last_covariance,[size(lastcov)]), &
            reshape(lastcov,[size(lastcov)]))
        if (nx>0) then
            fc=res%forecast(steps,exog_future=future)
        else
            fc=res%forecast(steps)
        end if
        if (fc%status/=0) then
            print '(a)',name//': '//fc%message
            error stop 'VARMAX forecasting failed'
        end if
        call check_close(name//' fc mean',reshape(fc%mean,[size(fmean)]),reshape(fmean,[size(fmean)]))
        call check_close(name//' fc variance',reshape(fc%variance,[size(fvar)]),reshape(fvar,[size(fvar)]))
        call check_close(name//' fc covariance',reshape(fc%covariance,[size(fcov)]),reshape(fcov,[size(fcov)]))
        print '(a)', 'PASS '//name
    end subroutine check_case

    subroutine check_invalid()
        type(varmax_results) :: res
        real(dp) :: y(10,2),a(2,2,1),q(2,2)
        y=0.5_dp
        a=0.0_dp
        q=0.0_dp
        q(1,1)=.5_dp;q(2,2)=.8_dp
        res=varmax_fit(y,0,0)
        if (res%status==0) error stop 'VARMAX must reject p=q=0'
        res=varmax_fit(y,1,0,ar=a,error_cov=q,trend='bad',optimized=.false.)
        if (res%status==0) error stop 'VARMAX must reject invalid trend'
        res=varmax_fit(y,1,0,ar=a,error_cov=q,trend='n',error_cov_type='diagonal', &
            measurement_variance=[1.0_dp,1.0_dp],optimized=.false.)
        if (res%status==0) error stop 'VARMAX must reject measurement variance without measurement_error'
        res=varmax_fit(y,1,0,ar=a,error_cov=q,trend='n',error_cov_type='diagonal', &
            measurement_error=.true.,measurement_variance=[-1.0_dp,0.1_dp],optimized=.false.)
        if (res%status==0) error stop 'VARMAX must reject negative measurement variance'
        res=varmax_fit(y,1,0,ar=a,error_cov=q,trend='n',error_cov_type='diagonal',optimized=.false.)
        if (res%status/=0) error stop 'VARMAX fixed parameters without trend should succeed'
    end subroutine check_invalid
end program test_varmax
