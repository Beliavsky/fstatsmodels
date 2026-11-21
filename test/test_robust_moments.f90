! SPDX-License-Identifier: MIT
program test_robust_moments
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : robust_skewness, robust_kurtosis, expected_robust_kurtosis
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: ab_custom(2)=[7.5_dp,40.0_dp]
    real(dp), parameter :: dg_custom(2)=[10.0_dp,30.0_dp]
    integer :: unit, ios, n, k, ncases, nchecks, status, reference_count
    real(dp) :: reference_sk(4), reference_kr(4), reference_raw(4), reference_custom(4)
    real(dp) :: actual(4), maximum_error, ab(2), dg(2), baseline_reference(4)
    real(dp) :: matrix(21,3), sample(21), nan_value
    real(dp), allocatable :: y(:), reduced(:,:)
    character(len=1024) :: fixture, baselines

    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    maximum_error=0.0_dp
    nchecks=0
    ncases=0
    fixture='test/fixtures/robust_moments_reference.dat'
    ios=0
    if (command_argument_count()>=1) call get_command_argument(1,fixture,status=ios)
    if (ios/=0 .or. len_trim(fixture)==0) error stop 'Provide robust moments reference fixture filename'
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open robust moments reference fixture'
    do
        read(unit,*,iostat=ios) n
        if (ios<0) exit
        if (ios/=0 .or. n<2) error stop 'Corrupt reference header'
        allocate(y(n))
        read(unit,*,iostat=ios) y
        if (ios/=0) error stop 'Corrupt reference sample'
        read(unit,*,iostat=ios) reference_sk
        if (ios/=0) error stop 'Corrupt reference robust skewness'
        read(unit,*,iostat=ios) reference_kr
        if (ios/=0) error stop 'Corrupt reference robust excess kurtosis'
        read(unit,*,iostat=ios) reference_raw
        if (ios/=0) error stop 'Corrupt reference raw kurtosis'
        read(unit,*,iostat=ios) reference_custom
        if (ios/=0) error stop 'Corrupt reference custom kurtosis'

        actual=robust_skewness(y,status)
        if (status/=0) then
            print *, 'Unexpected skewness diagnostic: case ',ncases+1,' n ',n,' status ',status
            error stop 'robust_skewness regression failure'
        end if
        call check_vector(actual,reference_sk,'skewness')
        actual=robust_kurtosis(y,status=status)
        if (status/=0) then
            print *, 'Unexpected kurtosis diagnostic: case ',ncases+1,' n ',n,' status ',status
            error stop 'robust_kurtosis regression failure'
        end if
        call check_vector(actual,reference_kr,'kurtosis default excess')
        actual=robust_kurtosis(y,excess=.false.,status=status)
        if (status/=0) error stop 'robust_kurtosis raw status'
        call check_vector(actual,reference_raw,'kurtosis raw')
        actual=robust_kurtosis(y,ab=ab_custom,dg=dg_custom,status=status)
        if (status/=0) error stop 'robust_kurtosis custom status'
        call check_vector(actual,reference_custom,'kurtosis custom')
        ncases=ncases+1
        deallocate(y)
    end do
    close(unit)

    baselines='test/fixtures/robust_kurtosis_baselines.dat'
    ios=0
    if (command_argument_count()>=2) call get_command_argument(2,baselines,status=ios)
    if (ios/=0 .or. len_trim(baselines)==0) error stop 'Provide normal reference baseline fixture'
    open(newunit=unit,file=trim(baselines),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open expected robust kurtosis fixture'
    reference_count=0
    do
        read(unit,*,iostat=ios) ab, dg
        if (ios<0) exit
        if (ios/=0) error stop 'Corrupt normal reference header'
        read(unit,*,iostat=ios) baseline_reference
        if (ios/=0) error stop 'Corrupt normal reference row'
        actual=expected_robust_kurtosis(ab,dg,status)
        if (status/=0) error stop 'Unexpected normal-reference diagnostic'
        call check_vector(actual,baseline_reference,'normal-reference baseline')
        reference_count=reference_count+1
    end do
    close(unit)
    if (reference_count<5) error stop 'Too few baseline reference sets'

    sample=[(-4.0_dp+real(k,dp)**2/55.0_dp,k=1,21)]
    do k=1,3
        matrix(:,k)=sample*real(k,dp)+real(k,dp)**2
    end do
    reduced=robust_skewness(matrix,status=status)
    if (status/=0 .or. any(shape(reduced)/=[4,3])) error stop 'skewness matrix shape/axis error'
    do k=1,3
        call check_vector(reduced(:,k),robust_skewness(matrix(:,k)),'skewness columns')
    end do
    reduced=robust_skewness(transpose(matrix),axis=2,status=status)
    if (status/=0 .or. any(shape(reduced)/=[4,3])) error stop 'skewness row reduction failed'
    do k=1,3
        call check_vector(reduced(:,k),robust_skewness(matrix(:,k)),'skewness rows')
    end do
    reduced=robust_kurtosis(matrix,ab=ab_custom,dg=dg_custom,status=status)
    if (status/=0 .or. any(shape(reduced)/=[4,3])) error stop 'kurtosis matrix shape/axis error'
    do k=1,3
        call check_vector(reduced(:,k), &
            robust_kurtosis(matrix(:,k),ab=ab_custom,dg=dg_custom),'kurtosis columns')
    end do
    reduced=robust_kurtosis(transpose(matrix),axis=2,ab=ab_custom,dg=dg_custom, &
                           excess=.false.,status=status)
    if (status/=0 .or. any(shape(reduced)/=[4,3])) error stop 'kurtosis row reduction failed'
    do k=1,3
        call check_vector(reduced(:,k), &
            robust_kurtosis(matrix(:,k),ab=ab_custom,dg=dg_custom,excess=.false.),'kurtosis rows')
    end do
    reduced=robust_skewness(matrix(:,1:0),status=status)
    if (status/=1 .or. any(shape(reduced)/=[4,0])) error stop 'empty skewness columns not handled'
    reduced=robust_kurtosis(transpose(matrix),axis=0,status=status)
    if (status/=3 .or. size(reduced)/=0) error stop 'invalid kurtosis axis not rejected'
    reduced=robust_skewness(matrix,axis=3,status=status)
    if (status/=3 .or. size(reduced)/=0) error stop 'invalid skewness axis not rejected'

    actual=robust_skewness([real(dp)::],status)
    if (status/=1 .or. .not.all(ieee_is_nan(actual))) error stop 'empty skewness sample not rejected'
    actual=robust_kurtosis([real(dp)::],status=status)
    if (status/=1 .or. .not.all(ieee_is_nan(actual))) error stop 'empty kurtosis sample not rejected'
    actual=robust_skewness([1.0_dp,1.0_dp,1.0_dp],status)
    if (status/=4 .or. .not.all(ieee_is_nan(actual))) error stop 'constant skewness sample not rejected'
    actual=robust_kurtosis([1.0_dp,1.0_dp,1.0_dp],status=status)
    if (status/=4 .or. .not.all(ieee_is_nan(actual))) error stop 'constant kurtosis sample not rejected'
    actual=robust_skewness([1.0_dp,nan_value,3.0_dp],status)
    if (status/=2 .or. .not.all(ieee_is_nan(actual))) error stop 'nan skewness input not rejected'
    actual=robust_kurtosis([1.0_dp,nan_value,3.0_dp],status=status)
    if (status/=2 .or. .not.all(ieee_is_nan(actual))) error stop 'nan kurtosis input not rejected'
    actual=robust_kurtosis([1.0_dp,2.0_dp,3.0_dp],ab=[20.0_dp,5.0_dp],status=status)
    if (status/=3 .or. .not.all(ieee_is_nan(actual))) error stop 'invalid ab not rejected'
    actual=robust_kurtosis([1.0_dp,2.0_dp,3.0_dp],dg=[-1.0_dp,25.0_dp],status=status)
    if (status/=3 .or. .not.all(ieee_is_nan(actual))) error stop 'invalid dg not rejected'
    actual=expected_robust_kurtosis(dg=[0.0_dp,25.0_dp],status=status)
    if (status/=3 .or. .not.all(ieee_is_nan(actual))) error stop 'invalid baseline parameters not rejected'
    actual=robust_kurtosis([0.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp],status=status)
    if (status/=4 .or. .not.ieee_is_nan(actual(3))) error stop 'empty strict tail cuts not rejected'

    print '(a,i0,a,i0,a,i0,a,es12.4)', 'robust moments PASS: ', ncases, &
        ' reference datasets, ',nchecks,' numerical checks, ',reference_count, &
        ' Gaussian baselines, max scaled difference ',maximum_error
contains
    subroutine check_vector(found,expected,label)
        real(dp), intent(in) :: found(4)      !! Fortran four-measure result
        real(dp), intent(in) :: expected(4)   !! statsmodels reference result
        character(len=*), intent(in) :: label !! Test block being checked
        real(dp) :: scaled
        integer :: j
        do j=1,4
            if (.not.ieee_is_finite_value(found(j))) then
                print *, trim(label), ' nonfinite component ',j,' case ',ncases+1
                error stop 'Nonfinite robust statistics result'
            end if
            scaled=abs(found(j)-expected(j))/(1.0_dp+abs(expected(j)))
            maximum_error=max(maximum_error,scaled)
            if (scaled>3.0e-11_dp) then
                print *, 'MISMATCH: ',trim(label),' measure=',j, ' n=',ncases+1
                print *, 'reference=',expected(j),' found=',found(j),' scaled difference=',scaled
                error stop 'Robust statistics numerical mismatch'
            end if
            nchecks=nchecks+1
        end do
    end subroutine check_vector

    pure logical function ieee_is_finite_value(x)
        use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
        real(dp), intent(in) :: x             !! Statistic to validate
        ieee_is_finite_value=ieee_is_finite(x)
    end function ieee_is_finite_value
end program test_robust_moments
