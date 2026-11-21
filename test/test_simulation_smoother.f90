program test_simulation_smoother
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : simulation_smoother,simulation_smoother_results
    implicit none
    real(dp), allocatable :: y(:,:),z(:,:,:),tmat(:,:,:),q(:,:,:),h(:,:,:),m0(:),p0(:,:), &
        c(:,:),d(:,:),g0(:),gw(:,:),gv(:,:),ref_state(:,:),ref_w(:,:),ref_v(:,:), &
        ref_generated(:,:),ref_obs(:,:),ref_mean(:,:)
    type(simulation_smoother_results) :: fit
    integer :: i,nc,icase,n,nv,ns,checks
    logical :: full_measurement
    real(dp) :: maxerr
    character(len=500) :: path
    call get_command_argument(1,path)
    if (len_trim(path)==0) path='test/data/simulation_smoother_reference_0195.txt'
    full_measurement=index(trim(path),'dense')/=0
    open(32,file=trim(path),status='old',action='read')
    read(32,*) nc
    checks=0;maxerr=0.0_dp
    do icase=1,nc
        read(32,*) n,nv,ns
        allocate(y(n,nv),z(nv,ns,n),tmat(ns,ns,n),q(ns,ns,n),h(nv,nv,n),m0(ns),p0(ns,ns), &
            c(ns,n),d(nv,n),g0(ns),gw(ns,n-1),gv(nv,n),ref_state(ns,n),ref_w(ns,n-1), &
            ref_v(nv,n),ref_generated(ns,n),ref_obs(nv,n),ref_mean(ns,n))
        read(32,*) y
        read(32,*) z
        read(32,*) tmat
        read(32,*) q
        read(32,*) h
        read(32,*) m0
        read(32,*) p0
        read(32,*) c
        read(32,*) d
        read(32,*) g0
        read(32,*) gw
        read(32,*) gv
        read(32,*) ref_state
        read(32,*) ref_w
        read(32,*) ref_v
        read(32,*) ref_generated
        read(32,*) ref_obs
        read(32,*) ref_mean
        fit=simulation_smoother(y,z,tmat,q,h,m0,p0,c,d,g0,gw,gv)
        if (fit%status/=0) then
            print *, 'FAIL ',icase,trim(fit%message)
            error stop 'Simulation smoother failed'
        end if
        call check(fit%simulated_state,ref_state,'state',icase)
        call check(fit%simulated_state_disturbance,ref_w,'state disturbance',icase)
        if (full_measurement) then
            call check(fit%simulated_measurement_disturbance,ref_v,'measurement disturbance',icase)
        else
            call check_measurement(fit%simulated_measurement_disturbance,ref_v,y,icase)
        end if
        call check(fit%generated_state,ref_generated,'generated state',icase)
        call check(fit%generated_observations,ref_obs,'generated obs',icase)
        call check(fit%smoothed_state,ref_mean,'smoothed mean',icase)
        do i=1,n
            if (any(ieee_is_finite(y(i,:)))) then
                call invariant(fit%simulated_measurement_disturbance(:,i), &
                    y(i,:),fit%simulated_state(:,i),z(:,:,i),d(:,i),icase)
            end if
        end do
        deallocate(y,z,tmat,q,h,m0,p0,c,d,g0,gw,gv,ref_state,ref_w,ref_v,ref_generated,ref_obs,ref_mean)
    end do
    call edge_cases()
    print '(a,i0,a,i0,a,es12.5)','PASS ',nc,' datasets, ',checks,' checks; maximum scaled difference ',maxerr
contains
    subroutine edge_cases()
        !! Broadcasting, all-missing observations, invalid covariance,
        !! random-number repeatability, and a long linear-memory series.
        real(dp) :: ym(2,1),zmat(1,1,1),tm(1,1,1),qm(1,1,1),hm(1,1,1), &
            mm(1),pm(1,1),g(1),sw(1,1),sv(1,2)
        type(simulation_smoother_results) :: a,b
        integer :: nseed
        integer, allocatable :: seed(:)
        real(dp), allocatable :: longy(:,:)
        zmat=1.0_dp;tm=0.7_dp;qm=0.2_dp;hm=0.3_dp;mm=2.0_dp;pm=1.0_dp
        g=0.5_dp;sw=0.25_dp;sv=0.1_dp
        ym=ieee_value(0.0_dp,ieee_quiet_nan)
        a=simulation_smoother(ym,zmat,tm,qm,hm,mm,pm, &
            initial_variates=g,state_variates=sw,measurement_variates=sv)
        if (a%status/=0) error stop 'Missing-only simulation failed'
        if (maxval(abs(a%simulated_state-a%generated_state))>1.0e-12_dp) &
            error stop 'Missing-only states must be unconditional'
        checks=checks+1
        ym(1,1)=1.25_dp
        b=simulation_smoother(ym,zmat,tm,qm,hm,mm,pm, &
            initial_variates=g,state_variates=sw,measurement_variates=sv)
        if (b%status/=0) error stop 'Nonzero-mean simulation failed'
        if (abs(b%simulated_state(1,1)+b%simulated_measurement_disturbance(1,1)-ym(1,1))>1.0e-12_dp) &
            error stop 'Measurement reconstruction failed'
        checks=checks+1
        qm=-0.3_dp
        a=simulation_smoother(ym,zmat,tm,qm,hm,mm,pm, &
            initial_variates=g,state_variates=sw,measurement_variates=sv)
        if (a%status==0) error stop 'Negative process variance must be rejected'
        qm=0.2_dp
        checks=checks+1
        call random_seed(size=nseed)
        allocate(seed(nseed));seed=4321
        call random_seed(put=seed)
        a=simulation_smoother(ym,zmat,tm,qm,hm,mm,pm)
        call random_seed(put=seed)
        b=simulation_smoother(ym,zmat,tm,qm,hm,mm,pm)
        if (a%status/=0.or.b%status/=0) error stop 'Default RNG simulation failed'
        if (any(a%simulated_state/=b%simulated_state)) error stop 'Re-seeded draw differs'
        checks=checks+1
        allocate(longy(1800,1));longy=ieee_value(0.0_dp,ieee_quiet_nan)
        longy(2:1800:3,1)=0.1_dp
        a=simulation_smoother(longy,zmat,tm,qm,hm,mm,pm)
        if (a%status/=0.or.size(a%simulated_state,2)/=1800) error stop 'Long history failed'
        checks=checks+1
    end subroutine edge_cases
    subroutine check(got,expected,name,case_number)
        real(dp), intent(in) :: got(:,:)       !! Fortran result
        real(dp), intent(in) :: expected(:,:)  !! Python statsmodels reference
        character(len=*), intent(in) :: name   !! Label
        integer, intent(in) :: case_number    !! Dataset
        real(dp) :: err
        if (size(got)==0) return
        err=maxval(abs(got-expected)/(1.0_dp+abs(expected)))
        if (.not.ieee_is_finite(err).or.err>3.0e-8_dp) then
            print *, 'FAIL ',case_number,' ',name,' scaled error ',err
            print *, 'values: ',got(:,1),' expected: ',expected(:,1)
            error stop 'Simulation-smoother numerical mismatch'
        end if
        checks=checks+size(got)
        maxerr=max(maxerr,err)
    end subroutine check
    subroutine check_measurement(got,expected,y,case_number)
        real(dp), intent(in) :: got(:,:),expected(:,:),y(:,:)
        integer, intent(in) :: case_number
        real(dp) :: err
        integer :: t,j
        do t=1,size(y,1)
            do j=1,size(y,2)
                if (ieee_is_nan(y(t,j))) cycle
                err=abs(got(j,t)-expected(j,t))/(1.0_dp+abs(expected(j,t)))
                if (.not.ieee_is_finite(err).or.err>3.0e-8_dp) then
                    print *, 'FAIL measurement disturbance',case_number,t,j,err
                    error stop
                end if
                maxerr=max(maxerr,err)
                checks=checks+1
            end do
        end do
    end subroutine check_measurement
    subroutine invariant(shock,actual,state,zmat,intercept,case_number)
        real(dp), intent(in) :: shock(:)      !! Simulated measurement shocks
        real(dp), intent(in) :: actual(:)     !! Data with missing markers
        real(dp), intent(in) :: state(:)      !! Conditional state
        real(dp), intent(in) :: zmat(:,:)     !! Observation design
        real(dp), intent(in) :: intercept(:) !! Observation offset
        integer, intent(in) :: case_number   !! Dataset
        integer :: j
        do j=1,size(actual)
            if (ieee_is_nan(actual(j))) cycle
            if (abs(shock(j)+dot_product(zmat(j,:),state)+intercept(j)-actual(j))>1.0e-8_dp) then
                print *,'FAIL measurement reconstruction',case_number
                error stop
            end if
            checks=checks+1
        end do
    end subroutine invariant
end program test_simulation_smoother
