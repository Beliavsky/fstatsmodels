program test_arma_simulation
    !! Compare ARMA simulation and spectral analysis against Python statsmodels fixtures.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : arma_generate_sample, arma_generate_sample_result, &
        arma_periodogram, arma_periodogram_result, arma_periodogram_results, arma_simulation_results
    use statsmodels_arma_process, only : arma_generate_sample_from_process => arma_generate_sample
    implicit none
    integer, parameter :: dp = real64
    real(dp), parameter :: tol=6.0e-10_dp
    integer :: unit, ncases, i, j, nar, nma, n, drop, status, checks, ax, d1, d2, wnum, whole, custom
    integer :: sh(2)
    real(dp) :: scale, max_error, err
    real(dp), allocatable :: ar(:), ma(:), noise(:), expected(:), actual(:), wref(:), sdref(:), w(:), sd(:)
    real(dp), allocatable :: noise2(:,:), expected2(:,:), actual2(:,:)
    type(arma_simulation_results) :: sims
    type(arma_periodogram_results) :: spectrum
    character(len=1024) :: datafile

    if (command_argument_count()>=1) then
        call get_command_argument(1,datafile)
    else
        datafile='test/fixtures/arma_simulation_reference.dat'
    end if
    open(newunit=unit,file=trim(datafile),action='read',status='old')
    checks=0
    max_error=0.0_dp

    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) nar,nma,n,drop,scale
        allocate(ar(nar),ma(nma),noise(n+drop),expected(n))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) noise
        read(unit,*) expected
        actual=arma_generate_sample(ar,ma,nsample=n,scale=scale,burnin=drop,innovations=noise,status=status)
        call demand(status==0,'scalar simulation status')
        call compare(actual,expected,'scalar simulation',i)
        if (mod(i,19)==0) then
            sims=arma_generate_sample_result(ar,ma,n,scale=scale,burnin=drop,innovations=noise)
            call demand(sims%status==0,'scalar result status')
            call compare(sims%values,expected,'scalar result',i)
        end if
        deallocate(ar,ma,noise,expected,actual)
    end do
    print '(a,i0,a,es11.3)', 'scalar simulation cases=',ncases,', max scaled error=',max_error

    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) nar,nma,d1,d2,ax,drop,scale
        allocate(ar(nar),ma(nma),expected2(d1,d2))
        sh=[d1,d2]
        sh(ax)=sh(ax)+drop
        allocate(noise2(sh(1),sh(2)))
        read(unit,*) ar
        read(unit,*) ma
        read(unit,*) noise2
        read(unit,*) expected2
        actual2=arma_generate_sample(ar,ma,nsample=[d1,d2],axis=ax,scale=scale, &
                                     burnin=drop,innovations=noise2,status=status)
        call demand(status==0,'matrix simulation status')
        call demand(all(shape(actual2)==[d1,d2]),'matrix shape')
        do j=1,d2
            call compare(actual2(:,j),expected2(:,j),'matrix simulation',i)
        end do
        deallocate(ar,ma,noise2,expected2,actual2)
    end do
    print '(a,i0,a,es11.3)', 'matrix simulation cases=',ncases,', max scaled error=',max_error

    read(unit,*) ncases
    do i=1,ncases
        read(unit,*) nar,nma,wnum,whole,custom
        allocate(ar(nar),ma(nma),wref(wnum),sdref(wnum))
        read(unit,*) ar
        read(unit,*) ma
        if (custom/=0) then
            allocate(w(wnum))
            read(unit,*) w
        end if
        read(unit,*) wref
        read(unit,*) sdref
        if (custom/=0) then
            spectrum=arma_periodogram_result(ar,ma,whole=whole==1,frequencies=w)
        else
            spectrum=arma_periodogram_result(ar,ma,worn=wnum,whole=whole==1)
        end if
        call demand(spectrum%status==0,'spectral status')
        call compare(spectrum%frequencies,wref,'spectral frequencies',i)
        call compare(spectrum%spectral_density,sdref,'spectral densities',i)
        if (allocated(w)) deallocate(w)
        if (mod(i,13)==0) then
            if (custom/=0) then
                call arma_periodogram(ar,ma,w,sd,frequencies=wref,whole=whole==1,status=status)
            else
                call arma_periodogram(ar,ma,w,sd,worn=wnum,whole=whole==1,status=status)
            end if
            call demand(status==0,'spectral subroutine status')
            call compare(w,wref,'spectral subroutine freq',i)
            call compare(sd,sdref,'spectral subroutine density',i)
            deallocate(w,sd)
        end if
        deallocate(ar,ma,wref,sdref)
    end do
    close(unit)
    print '(a,i0,a,es11.3)', 'spectral cases=',ncases,', max scaled error=',max_error

    actual=arma_generate_sample([1.0_dp,-0.4_dp],[1.0_dp,0.2_dp],0,status=status)
    call demand(status==0 .and. size(actual)==0,'zero sample')
    actual=arma_generate_sample([1.0_dp],[1.0_dp],4,distrvs=draw_ones,scale=0.5_dp,status=status)
    call demand(status==0,'callback generator')
    call compare(actual,[0.5_dp,0.5_dp,0.5_dp,0.5_dp],'callback values',0)
    actual=arma_generate_sample_from_process([1.0_dp],[1.0_dp],4,innovations=[1.0_dp,2.0_dp,3.0_dp,4.0_dp], &
                                             status=status)
    call demand(status==0,'process module alias')
    call compare(actual,[1.0_dp,2.0_dp,3.0_dp,4.0_dp],'process module export',0)
    actual=arma_generate_sample([0.0_dp],[1.0_dp],4,status=status)
    call demand(status==1 .and. size(actual)==0,'invalid leading AR zero')
    actual=arma_generate_sample([1.0_dp],[1.0_dp],4,burnin=-1,status=status)
    call demand(status==1,'negative burnin')
    actual=arma_generate_sample([1.0_dp],[1.0_dp],4,innovations=[1.0_dp,2.0_dp],status=status)
    call demand(status==1,'invalid innovations length')
    actual2=arma_generate_sample([1.0_dp],[1.0_dp],nsample=[2,3],axis=3,status=status)
    call demand(status==1 .and. size(actual2)==0,'invalid matrix axis')
    call arma_periodogram([1.0_dp],[1.0_dp],w,sd,worn=0,status=status)
    call demand(status==0 .and. size(w)==0 .and. size(sd)==0,'zero spectral grid')
    call arma_periodogram([1.0_dp],[1.0_dp],w,sd,worn=3,status=status)
    call demand(status==0,'white-noise spectrum status')
    call compare(sd,spread(1.0_dp/sqrt(2.0_dp*acos(-1.0_dp)),1,3),'white-noise spectrum',0)
    call arma_periodogram([1.0_dp,-1.0_dp],[1.0_dp],w,sd,frequencies=[0.0_dp],status=status)
    call demand(status==3 .and. size(w)==0 .and. size(sd)==0,'unit-root pole')
    call arma_periodogram([1.0_dp],[1.0_dp],w,sd,worn=-1,status=status)
    call demand(status==1,'invalid spectral size')

    print '(a,i0,a,es12.4)', 'PASS: numerical/interface checks=',checks,', maximum scaled discrepancy=',max_error

contains

    subroutine demand(ok,description)
        logical, intent(in) :: ok                   !! assertion condition
        character(len=*), intent(in) :: description !! brief failure message
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL: ',trim(description)
            error stop 1
        end if
    end subroutine demand

    subroutine compare(got,reference,name,case_number)
        real(dp), intent(in) :: got(:)             !! Fortran result
        real(dp), intent(in) :: reference(:)       !! statsmodels reference result
        character(len=*), intent(in) :: name       !! diagnostic label
        integer, intent(in) :: case_number        !! reference data index
        integer :: k
        call demand(size(got)==size(reference),name//' output length')
        do k=1,size(got)
            checks=checks+1
            if (.not.ieee_is_finite(got(k))) then
                print *, 'nonfinite result in ',trim(name),case_number,k
                error stop 1
            end if
            err=abs(got(k)-reference(k))/(1.0_dp+abs(reference(k)))
            max_error=max(max_error,err)
            if (err>tol) then
                print *, 'FAIL: ',trim(name),case_number,k,got(k),reference(k),err
                error stop 1
            end if
        end do
    end subroutine compare

    subroutine draw_ones(values)
        real(dp), intent(out) :: values(:)  !! deterministic callback innovations
        values=1.0_dp
    end subroutine draw_ones
end program test_arma_simulation
