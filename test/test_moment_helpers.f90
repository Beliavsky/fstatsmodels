! SPDX-License-Identifier: MIT
program test_moment_helpers
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : mc2mnc, mnc2mc, mnc2cum, cum2mc, mc2cum, &
        mvsk2mc, mvsk2mnc, mc2mvsk, mnc2mvsk, cov2corr, corr2cov, se_cov
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: raw(:),cen(:),cum(:),got(:), previous(:)
    real(dp), allocatable :: matrix(:,:),expected(:,:),cov(:,:),cor(:,:),sd(:),back(:,:)
    real(dp), allocatable :: std(:), corr(:,:)
    real(dp) :: maxdiff
    integer :: io,ncases,nc,i,j,k,status,nchecks
    integer :: invalid_status
    maxdiff=0.0_dp
    nchecks=0

    open(newunit=io,file='test/fixtures/moment_helpers_reference.dat',status='old',action='read')
    read(io,*) ncases
    if (ncases<200) error stop 'Insufficient moment fixture coverage'
    do i=1,ncases
        read(io,*) nc
        allocate(raw(nc),cen(nc),cum(nc))
        read(io,*) raw
        read(io,*) cen
        read(io,*) cum
        got=mc2mnc(cen,status)
        call check_vector('mc2mnc',got,raw,status,2.0e-9_dp)
        got=mnc2mc(raw,status=status)
        call check_vector('mnc2mc',got,cen,status,2.0e-9_dp)
        got=mnc2cum(raw,status)
        call check_vector('mnc2cum',got,cum,status,2.0e-9_dp)
        got=cum2mc(cum,status)
        call check_vector('cum2mc',got,cen,status,2.0e-9_dp)
        got=mc2cum(cen,status)
        call check_vector('mc2cum',got,cum,status,2.0e-9_dp)
        got=mnc2mc(raw,wmean=.false.,status=status)
        if (status/=0 .or. abs(got(1))>1.0e-14_dp) error stop 'mnc2mc wmean=false'
        nchecks=nchecks+1
        call check_vector('mnc2mc wmean=false',got(2:),cen(2:),status,2.0e-9_dp)
        ! Verify column-wise matrix overloads, including mixed input columns.
        if (mod(i,24)/=1 .and. allocated(previous)) then
            if (size(previous)==nc) then
                allocate(matrix(nc,2))
                matrix(:,1)=raw
                matrix(:,2)=previous
                expected=mnc2mc(matrix,status=status)
                if (status/=0 .or. any(shape(expected)/=[nc,2])) error stop 'Matrix central shape'
                got=mnc2mc(previous,status=status)
                call check_vector('mnc2mc matrix column2',expected(:,2),got,status,1.0e-10_dp)
                call check_vector('mnc2mc matrix column1',expected(:,1),cen,status,2.0e-9_dp)
                expected=mc2mnc(mnc2mc(matrix),status)
                if (status/=0) error stop 'mc2mnc matrix status'
                call check_vector('mc2mnc matrix1',expected(:,1),raw,status,2.0e-9_dp)
                call check_vector('mc2mnc matrix2',expected(:,2),previous,status,2.0e-9_dp)
                expected=mnc2cum(matrix,status)
                if (status/=0) error stop 'mnc2cum matrix status'
                call check_vector('mnc2cum matrix',expected(:,1),cum,status,2.0e-9_dp)
                expected=cum2mc(expected,status)
                if (status/=0) error stop 'cum2mc matrix status'
                call check_vector('cum2mc matrix',expected(:,1),cen,status,2.0e-9_dp)
                expected=mc2cum(mnc2mc(matrix),status)
                if (status/=0) error stop 'mc2cum matrix status'
                call check_vector('mc2cum matrix',expected(:,1),cum,status,2.0e-9_dp)
                deallocate(matrix,expected)
            end if
        end if
        previous=raw
        deallocate(raw,cen,cum)
    end do
    close(io)

    open(newunit=io,file='test/fixtures/moment_helpers_mvsk_reference.dat',status='old',action='read')
    read(io,*) ncases
    if (ncases<100) error stop 'Insufficient MVSK fixture coverage'
    do i=1,ncases
        allocate(raw(4),cen(4),cum(4))
        read(io,*) raw
        read(io,*) cen
        read(io,*) cum   ! Here cum is (mean,variance,skewness,excess kurtosis)
        got=mvsk2mc(cum,status)
        call check_vector('mvsk2mc',got,cen,status,3.0e-10_dp)
        got=mvsk2mnc(cum,status)
        call check_vector('mvsk2mnc',got,raw,status,3.0e-10_dp)
        got=mc2mvsk(cen,status)
        call check_vector('mc2mvsk',got,cum,status,3.0e-10_dp)
        got=mnc2mvsk(raw,status)
        call check_vector('mnc2mvsk',got,cum,status,3.0e-10_dp)
        allocate(matrix(4,2))
        matrix(:,1)=cum
        matrix(:,2)=cum * [1.5_dp,2.0_dp,0.7_dp,1.0_dp]
        expected=mvsk2mc(matrix,status)
        if (status/=0) error stop 'mvsk2mc matrix status'
        call check_vector('mvsk2mc matrix1',expected(:,1),cen,status,3.0e-10_dp)
        expected=mc2mvsk(expected,status)
        call check_vector('mc2mvsk matrix1',expected(:,1),cum,status,3.0e-10_dp)
        expected=mvsk2mnc(matrix,status)
        call check_vector('mvsk2mnc matrix1',expected(:,1),raw,status,3.0e-10_dp)
        expected=mnc2mvsk(expected,status)
        call check_vector('mnc2mvsk matrix1',expected(:,1),cum,status,3.0e-10_dp)
        deallocate(matrix,expected,raw,cen,cum)
    end do
    close(io)

    open(newunit=io,file='test/fixtures/moment_helpers_cov_reference.dat',status='old',action='read')
    read(io,*) ncases
    if (ncases<90) error stop 'Insufficient covariance fixture coverage'
    do k=1,ncases
        read(io,*) nc
        allocate(cov(nc,nc),cor(nc,nc),sd(nc))
        do i=1,nc
            read(io,*) cov(i,:)
        end do
        do i=1,nc
            read(io,*) cor(i,:)
        end do
        read(io,*) sd
        corr=cov2corr(cov,std,status)
        if (status/=0) error stop 'cov2corr status'
        call check_matrix('cov2corr',corr,cor,1.0e-13_dp)
        call check_vector('cov2corr std',std,sd,status,1.0e-13_dp)
        std=se_cov(cov,status)
        call check_vector('se_cov',std,sd,status,1.0e-13_dp)
        back=corr2cov(cor,sd,status)
        if (status/=0) error stop 'corr2cov status'
        call check_matrix('corr2cov',back,cov,1.0e-13_dp)
        deallocate(cov,cor,sd)
    end do
    close(io)

    got=mnc2mc([real(dp)::],status=status)
    if (status==0 .or. size(got)/=0) error stop 'Empty input accepted'
    nchecks=nchecks+1
    got=mvsk2mc([0.0_dp,-1.0_dp,0.0_dp,0.0_dp],status)
    if (status==0) error stop 'Negative variance accepted'
    nchecks=nchecks+1
    got=mc2mvsk([1.0_dp,0.0_dp,0.0_dp,0.0_dp],status)
    if (status==0) error stop 'Zero variance accepted for standardization'
    nchecks=nchecks+1
    got=mnc2cum([1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan)],status)
    if (status==0) error stop 'NaN input accepted'
    nchecks=nchecks+1
    corr=cov2corr(reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp],[2,2]),status=status)
    if (status==0) error stop 'Zero diagonal covariance accepted'
    nchecks=nchecks+1
    back=corr2cov(reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),[1.0_dp],status)
    if (status==0) error stop 'Mismatched correlation / standard error length accepted'
    nchecks=nchecks+1
    std=se_cov(reshape([-1.0_dp],[1,1]),status)
    if (status==0) error stop 'Negative covariance diagonal accepted'
    nchecks=nchecks+1
    print '(A,I0,A,ES13.5)', 'Moment helper assertions ',nchecks,' maximum scaled difference ',maxdiff
    if (maxdiff>2.0e-9_dp) error stop 'Moment reference precision threshold exceeded'
    print '(A)', 'MOMENT HELPERS PASSED'
contains
    subroutine check_vector(label,actual,reference,stat,tol)
        character(len=*), intent(in) :: label     !! Operation label
        real(dp), intent(in) :: actual(:)         !! Fortran result
        real(dp), intent(in) :: reference(:)      !! statsmodels reference
        integer, intent(in) :: stat              !! Return status
        real(dp), intent(in) :: tol               !! Scaled absolute tolerance
        real(dp) :: discrepancy, scale
        if (stat/=0) then
            print '(A,A,I0)', trim(label),' status ',stat
            error stop 'Moment helper function returned error'
        end if
        if (size(actual)/=size(reference)) error stop 'Moment helper vector wrong dimension'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite moment helper result'
        scale=max(1.0_dp,maxval(abs(reference)))
        discrepancy=maxval(abs(actual-reference))/scale
        maxdiff=max(maxdiff,discrepancy)
        nchecks=nchecks+size(reference)
        if (discrepancy>tol) then
            print '(A,A,ES14.5)', trim(label),' discrepancy ',discrepancy
            print '(A,20ES15.6)', 'actual  ',actual
            print '(A,20ES15.6)', 'expected',reference
            error stop 'Moment helper reference mismatch'
        end if
    end subroutine check_vector

    subroutine check_matrix(label,actual,reference,tol)
        character(len=*), intent(in) :: label     !! Operation label
        real(dp), intent(in) :: actual(:,:)       !! Fortran covariance/correlation
        real(dp), intent(in) :: reference(:,:)    !! Python reference
        real(dp), intent(in) :: tol               !! Scaled absolute tolerance
        real(dp) :: discrepancy
        if (any(shape(actual)/=shape(reference))) error stop 'Moment helper matrix wrong shape'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite covariance result'
        discrepancy=maxval(abs(actual-reference))/max(1.0_dp,maxval(abs(reference)))
        maxdiff=max(maxdiff,discrepancy)
        nchecks=nchecks+size(reference)
        if (discrepancy>tol) then
            print '(2A,ES13.5)',trim(label),' mismatch ',discrepancy
            error stop 'Matrix reference mismatch'
        end if
    end subroutine check_matrix
end program test_moment_helpers
