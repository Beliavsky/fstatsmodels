! SPDX-License-Identifier: MIT
program test_dynamic_factor_mq
    !! Compare a new mixed-frequency Kalman implementation with statsmodels 0.14.6.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_fit, &
        dynamic_factor_mq_results, dynamic_factor_mq_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,i
    character(len=120) :: name
    open(newunit=u,file='test/data/dynamic_factor_mq_cases.txt',action='read',status='old')
    read(u,*) ncases
    do i=1,ncases
        read(u,'(a)') name
        call check_case(trim(name))
    end do
    close(u)
    call check_invalid()
    print '(a,i0,a)', 'DynamicFactorMQ: ',ncases,' fixed-parameter Python reference cases passed'
contains
    subroutine read_vec(unit,a)
        integer, intent(in) :: unit     !! Text fixture unit
        real(dp), intent(out) :: a(:)  !! Vector in Fortran order
        if (size(a)>0) read(unit,*) a
    end subroutine read_vec

    subroutine read_mat(unit,a)
        integer, intent(in) :: unit     !! Text fixture unit
        real(dp), intent(out) :: a(:,:) !! Matrix in Fortran order
        if (size(a)>0) read(unit,*) a
    end subroutine read_mat

    subroutine read_cube(unit,a)
        integer, intent(in) :: unit     !! Text fixture unit
        real(dp), intent(out) :: a(:,:,:) !! Rank-three array in Fortran order
        if (size(a)>0) read(unit,*) a
    end subroutine read_cube

    subroutine check_close(name,a,b)
        character(len=*), intent(in) :: name !! Compared statistic
        real(dp), intent(in) :: a(:) !! Fortran result
        real(dp), intent(in) :: b(:) !! Independent Python reference
        real(dp) :: err,scale
        logical, allocatable :: valid(:)
        if (size(a)/=size(b)) error stop 'Unexpected fixture size'
        if (any(ieee_is_nan(a).neqv.ieee_is_nan(b))) then
            print '(a)', 'NaN mismatch: '//trim(name)
            error stop 'DynamicFactorMQ NaN mismatch'
        end if
        valid=.not.ieee_is_nan(b)
        if (count(valid)==0) return
        if (.not.all(ieee_is_finite(pack(a,valid)))) error stop 'Nonfinite DynamicFactorMQ result'
        err=maxval(abs(pack(a-b,valid)))
        scale=1.0_dp+maxval(abs(pack(b,valid)))
        if (err>5.0e-7_dp*scale) then
            print '(a,a,2(1x,es17.9))', 'Difference ',trim(name),err,5.0e-7_dp*scale
            error stop 'DynamicFactorMQ statsmodels mismatch'
        end if
    end subroutine check_close

    subroutine check_case(name)
        character(len=*), intent(in) :: name !! Case basename
        type(dynamic_factor_mq_results) :: r
        type(dynamic_factor_mq_forecast_results) :: fc
        integer :: u,nt,n,nm,m,p,ar1,steps,known,ns,nq
        character(len=220) :: filename
        real(dp) :: llf
        real(dp), allocatable :: y(:,:),load(:,:),ar(:,:,:),fcov(:,:),rho(:),variance(:)
        real(dp), allocatable :: a0(:),p0(:,:),z(:,:),tmat(:,:),w(:,:),h(:,:)
        real(dp), allocatable :: pred(:,:),filt(:,:),smooth(:,:),pcov(:,:,:),smcov(:,:,:)
        real(dp), allocatable :: fitted(:,:),ferr(:,:,:),llobs(:),mean(:,:),v(:,:),fcross(:,:,:,:)
        filename='test/data/dynamic_factor_mq_'//trim(name)//'.txt'
        open(newunit=u,file=filename,action='read',status='old')
        read(u,*) nt,n,nm,m,p,ar1,steps,known
        nq=n-nm
        ns=m*max(1,p)
        if (nq>0) ns=m*max(5,p)
        if (ar1==1) ns=ns+nm
        ns=ns+5*nq
        allocate(y(nt,n),load(n,m),ar(m,m,p),fcov(m,m),rho(n),variance(n), &
            a0(ns),p0(ns,ns),z(n,ns),tmat(ns,ns),w(ns,ns),h(n,n), &
            pred(ns,nt),filt(ns,nt),smooth(ns,nt),pcov(ns,ns,nt),smcov(ns,ns,nt), &
            fitted(nt,n),ferr(n,n,nt),llobs(nt),mean(steps,n),v(steps,n),fcross(n,n,steps,steps))
        call read_mat(u,y)
        call read_mat(u,load)
        call read_cube(u,ar)
        call read_mat(u,fcov)
        call read_vec(u,rho)
        call read_vec(u,variance)
        call read_vec(u,a0)
        call read_mat(u,p0)
        call read_mat(u,z)
        call read_mat(u,tmat)
        call read_mat(u,w)
        call read_mat(u,h)
        call read_mat(u,pred)
        call read_mat(u,filt)
        call read_mat(u,smooth)
        call read_cube(u,smcov)
        call read_cube(u,pcov)
        call read_mat(u,fitted)
        call read_cube(u,ferr)
        call read_vec(u,llobs)
        call read_mat(u,mean)
        call read_mat(u,v)
        read(u,*) fcross
        read(u,*) llf
        close(u)
        if (known==1) then
            r=dynamic_factor_mq_fit(y,nm,k_factors=m,factor_order=p,loadings=load, &
                factor_ar=ar,factor_cov=fcov,idiosyncratic_ar=rho, &
                idiosyncratic_var=variance,idiosyncratic_ar1=ar1==1, &
                optimized=.false.,initial_state=a0,initial_covariance=p0)
        else
            r=dynamic_factor_mq_fit(y,nm,k_factors=m,factor_order=p,loadings=load, &
                factor_ar=ar,factor_cov=fcov,idiosyncratic_ar=rho, &
                idiosyncratic_var=variance,idiosyncratic_ar1=ar1==1,optimized=.false.)
        end if
        if (r%status/=0) then
            print '(3a)', 'Failed ',trim(name),' '//trim(r%message)
            error stop 'DynamicFactorMQ fit failed'
        end if
        call check_close(name//' llf',[r%llf],[llf])
        call check_close(name//' design',reshape(r%design,[size(z)]),reshape(z,[size(z)]))
        call check_close(name//' transition',reshape(r%transition,[size(tmat)]),reshape(tmat,[size(tmat)]))
        call check_close(name//' state_noise',reshape(r%state_noise,[size(w)]),reshape(w,[size(w)]))
        call check_close(name//' obs_noise',reshape(r%obs_noise,[size(h)]),reshape(h,[size(h)]))
        call check_close(name//' predicted',reshape(r%predicted_state,[size(pred)]),reshape(pred,[size(pred)]))
        call check_close(name//' filtered',reshape(r%filtered_state,[size(filt)]),reshape(filt,[size(filt)]))
        call check_close(name//' smoothed',reshape(r%smoothed_state,[size(smooth)]),reshape(smooth,[size(smooth)]))
        call check_close(name//' smoothed covariance',reshape(r%smoothed_cov,[size(smcov)]), &
            reshape(smcov,[size(smcov)]))
        call check_close(name//' predicted covariance',reshape(r%predicted_cov,[size(pcov)]), &
            reshape(pcov,[size(pcov)]))
        call check_close(name//' fitted',reshape(r%fittedvalues,[size(fitted)]),reshape(fitted,[size(fitted)]))
        call check_close(name//' forecast error covariance',reshape(r%forecast_error_cov,[size(ferr)]), &
            reshape(ferr,[size(ferr)]))
        call check_close(name//' pointwise log likelihood',r%loglikeobs,llobs)
        fc=r%forecast(steps)
        if (fc%status/=0) error stop 'DynamicFactorMQ forecast failed'
        call check_close(name//' forecast mean',reshape(fc%mean,[size(mean)]),reshape(mean,[size(mean)]))
        call check_close(name//' forecast variance',reshape(fc%variance,[size(v)]),reshape(v,[size(v)]))
        call check_close(name//' cross horizon',reshape(fc%covariance,[size(fcross)]), &
            reshape(fcross,[size(fcross)]))
        print '(a,1x,es17.9)', trim(name),r%llf
    end subroutine check_case

    subroutine check_invalid()
        !! Invalid input must give informative status rather than stopping.
        type(dynamic_factor_mq_results) :: r
        real(dp) :: y(12,2),bad_ar(1,1,1),bad_v(2)
        y=1.0_dp
        bad_ar=1.1_dp
        bad_v=[0.3_dp,0.4_dp]
        r=dynamic_factor_mq_fit(y,1,factor_ar=bad_ar,idiosyncratic_var=bad_v,optimized=.false.)
        if (r%status==0) error stop 'Unstable factor AR accepted'
        r=dynamic_factor_mq_fit(y,0,optimized=.false.)
        if (r%status==0) error stop 'Invalid monthly count accepted'
    end subroutine check_invalid
end program test_dynamic_factor_mq
