! SPDX-License-Identifier: MIT
program test_multinomial_proportions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : multinomial_proportions_confint, multinomial_interval_result
    implicit none
    integer, parameter :: dp=real64
    character(len=8192) :: line
    character(len=32) :: method
    integer, allocatable :: counts(:)
    real(dp), allocatable :: expected_lo(:), expected_hi(:)
    integer :: unit,ios,k,i,ncases,nchecks,nfail,n_goodman,n_sison
    real(dp) :: alpha,delta,tol,maxdiff
    type(multinomial_interval_result) :: r

    ncases=0; nchecks=0; nfail=0; maxdiff=0.0_dp
    n_goodman=0; n_sison=0
    open(newunit=unit,file='test/fixtures/multinomial_proportions_reference.dat', &
        action='read',status='old')
    do
        read(unit,'(A)',iostat=ios) line
        if (ios<0) exit
        if (ios/=0) error stop 'Failed to read multinomial reference line'
        read(line,*,iostat=ios) method,k,alpha
        if (ios/=0) error stop 'Malformed multinomial reference header'
        allocate(counts(k),expected_lo(k),expected_hi(k))
        read(line,*,iostat=ios) method,k,alpha,counts,expected_lo,expected_hi
        if (ios/=0) error stop 'Malformed multinomial reference values'
        r=multinomial_proportions_confint(counts,alpha,trim(method))
        ncases=ncases+1
        nchecks=nchecks+2*k+1
        if (trim(method)=='goodman') then
            n_goodman=n_goodman+1
            tol=2.0e-11_dp
        else
            n_sison=n_sison+1
            tol=2.0e-7_dp
        end if
        if (r%status/=0) then
            nfail=nfail+1
            if (nfail<16) print '(A,I0,2A)','Failed case ',ncases,': ',trim(r%message)
        else
            if (.not.allocated(r%confint)) error stop 'Successful result missing intervals'
            if (any(shape(r%confint)/=[k,2])) error stop 'Incorrect CI matrix dimensions'
            if (.not.all(ieee_is_finite(r%confint))) error stop 'Nonfinite CI matrix'
            delta=max(maxval(abs(r%confint(:,1)-expected_lo)), &
                      maxval(abs(r%confint(:,2)-expected_hi)))
            maxdiff=max(maxdiff,delta)
            if (delta>tol) then
                nfail=nfail+1
                if (nfail<16) then
                    print '(A,I0,2A,ES14.5)','Failed case ',ncases,' ',trim(method),delta
                    print '(A,100(ES13.5,1X))','Actual lower ',r%confint(:,1)
                    print '(A,100(ES13.5,1X))','Expected lower ',expected_lo
                    print '(A,100(ES13.5,1X))','Actual upper ',r%confint(:,2)
                    print '(A,100(ES13.5,1X))','Expected upper ',expected_hi
                end if
            end if
        end if
        deallocate(counts,expected_lo,expected_hi)
    end do
    close(unit)
    if (n_goodman<200 .or. n_sison<80) error stop 'Missing multinomial reference coverage'
    call invalid_cases(nchecks)
    print '(A,I0,A,I0,A,I0,A)', 'Multinomial datasets ',ncases, &
        ' (Goodman ',n_goodman,', Sison-Glaz ',n_sison,')'
    print '(A,I0,A,ES14.5,A,I0)','Assertions ',nchecks, &
        ' maximum absolute difference ',maxdiff,' failures ',nfail
    if (nfail/=0) error stop 'Multinomial confidence interval references failed'
    print '(A)', 'MULTINOMIAL PROPORTION CI PASSED'
contains
    subroutine invalid_cases(counter)
        integer, intent(inout) :: counter       !! Accumulated assertions count
        type(multinomial_interval_result) :: got
        got=multinomial_proportions_confint([-1,10])
        if (got%status==0) error stop 'Negative count accepted'
        counter=counter+1
        got=multinomial_proportions_confint([0,0])
        if (got%status==0) error stop 'Empty total count accepted'
        counter=counter+1
        got=multinomial_proportions_confint([1])
        if (got%status==0) error stop 'Singleton categories accepted'
        counter=counter+1
        got=multinomial_proportions_confint([1,2],alpha=0.0_dp)
        if (got%status==0) error stop 'alpha zero accepted'
        counter=counter+1
        got=multinomial_proportions_confint([1,2],alpha=1.0_dp)
        if (got%status==0) error stop 'alpha one accepted'
        counter=counter+1
        got=multinomial_proportions_confint([1,2],method='invalid')
        if (got%status==0) error stop 'Unknown method accepted'
        counter=counter+1
        got=multinomial_proportions_confint([4,7,5],method='sison-glaz')
        if (got%status==0) error stop 'Sison-Glaz with fewer than 7 categories accepted'
        counter=counter+1
        got=multinomial_proportions_confint([20,12,18,15,11,12,15,13])
        if (got%status/=0) error stop 'Default Goodman method failed'
        counter=counter+1
        got=multinomial_proportions_confint([20,12,18,15,11,12,15,13],method='sison-glaz')
        if (got%status/=0) error stop 'Sison-Glaz canonical example failed'
        if (got%c<1 .or. got%gamma<0.0_dp .or. got%gamma>1.0_dp) &
            error stop 'Sison-Glaz width/interpolation out of bounds'
        counter=counter+1
    end subroutine invalid_cases
end program test_multinomial_proportions
