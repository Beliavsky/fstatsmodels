! SPDX-License-Identifier: MIT
! Regress fractional and seasonal lag-polynomial routines against Python fixtures.
program test_lag_polynomials
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : lpol_fima, lpol_fiar, lpol_sdiff, &
        lpol_fima_result, lpol_fiar_result, lpol_sdiff_result, &
        index2lpol, index2lpol_result, lpol2index, lpol2index_values, &
        lag_polynomial_results, lag_polynomial_sparse
    implicit none
    integer, parameter :: dp=real64
    integer :: u, ios, nfrac, nseason, nsparse, i, n, s, nnonzero, st, k, checks
    integer, allocatable :: expected_index(:), found_index(:)
    real(dp), allocatable :: expected_ma(:), expected_ar(:), got(:), expected(:)
    real(dp), allocatable :: sparse_coef(:), found_coef(:), dense(:)
    real(dp) :: d, conv, bad
    character(len=4096) :: path
    type(lag_polynomial_results) :: res
    type(lag_polynomial_sparse) :: sp

    path='test/fixtures/lag_polynomials_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Could not open lag-polynomial fixtures'
    read(u,*,iostat=ios) nfrac,nseason,nsparse
    if (ios/=0) error stop 'Malformed fixture header'
    checks=0

    do i=1,nfrac
        read(u,*) d,n
        allocate(expected_ma(n),expected_ar(n))
        if (n>0) then
            read(u,*) expected_ma
            read(u,*) expected_ar
        end if
        got=lpol_fima(d,n,status=st)
        call insist(st==0 .and. size(got)==n, 'fractional MA shape/status')
        call compare(got,expected_ma,'fractional MA coefficients',checks)
        got=lpol_fiar(d,n,status=st)
        call insist(st==0 .and. size(got)==n, 'fractional AR shape/status')
        call compare(got,expected_ar,'fractional AR coefficients',checks)
        if (n>0) then
            call insist(got(1)==1.0_dp .and. expected_ma(1)==1.0_dp, 'fractional lag zero')
        end if
        ! The product (1-L)**d * (1-L)**(-d) has a unit leading term.
        do k=0,min(n-1,20)
            conv=sum(expected_ma(1:k+1)*got(k+1:1:-1))
            if (k==0) then
                call insist(abs(conv-1.0_dp)<1.0e-12_dp, 'fractional inverse at zero lag')
            else
                call insist(abs(conv)<2.0e-11_dp, 'fractional inverse convolution')
            end if
            checks=checks+1
        end do
        deallocate(expected_ma,expected_ar)
    end do
    do i=1,nseason
        read(u,*) s
        allocate(expected(s+1))
        read(u,*) expected
        got=lpol_sdiff(s,status=st)
        call insist(st==0, 'seasonal difference status')
        call compare(got,expected,'seasonal difference coefficients',checks)
        deallocate(expected)
    end do
    do i=1,nsparse
        read(u,*) n
        allocate(dense(n))
        if (n>0) read(u,*) dense
        read(u,*) nnonzero
        allocate(sparse_coef(nnonzero),expected_index(nnonzero))
        if (nnonzero>0) then
            read(u,*) sparse_coef
            read(u,*) expected_index
        end if
        sp=lpol2index(dense)
        call insist(sp%status==0,'sparse decomposition status')
        call insist(size(sp%coefficients)==nnonzero,'sparse count')
        call insist(all(sp%indices==expected_index),'sparse lag indices')
        call compare(sp%coefficients,sparse_coef,'sparse polynomial coefficients',checks)
        call lpol2index_values(dense,found_coef,found_index,st)
        call insist(st==0 .and. all(found_index==expected_index),'direct sparse index')
        call compare(found_coef,sparse_coef,'direct sparse coefficients',checks)
        got=index2lpol(sp%coefficients,sp%indices,status=st)
        call insist(st==0,'reconstruction status')
        if (nnonzero>0) then
            call insist(size(got)==maxval(expected_index)+1,'sparse reconstructed length')
            call insist(all(got==dense(1:size(got))),'sparse polynomial reconstruction')
        else
            call insist(size(got)==0,'empty sparse polynomial')
        end if
        checks=checks+size(dense)
        deallocate(dense,sparse_coef,expected_index)
    end do
    close(u)

    got=lpol_fima(0.3_dp,status=st)
    call insist(st==0 .and. size(got)==20,'default fractional MA length')
    got=lpol_fiar(0.3_dp,status=st)
    call insist(st==0 .and. size(got)==20,'default fractional AR length')
    res=lpol_fima_result(-0.25_dp,n=6)
    call insist(res%status==0 .and. size(res%values)==6,'fractional MA result type')
    res=lpol_fiar_result(-0.25_dp,n=6)
    call insist(res%status==0 .and. size(res%values)==6,'fractional AR result type')
    res=lpol_sdiff_result(12)
    call insist(res%status==0 .and. size(res%values)==13,'seasonal result type')
    res=index2lpol_result([1.0_dp,5.0_dp,7.0_dp],[0,3,3])
    call insist(res%status==0 .and. size(res%values)==4,'duplicate index status')
    call insist(res%values(4)==7.0_dp,'duplicate last-assignment wins')
    res=index2lpol_result([1.0_dp,2.0_dp],[0])
    call insist(res%status==1,'index/coefficients length mismatch')
    res=index2lpol_result([1.0_dp],[-1])
    call insist(res%status==1,'negative sparse lag index')
    res=index2lpol_result([1.0_dp],[1000000])
    call insist(res%status==1,'excessive sparse lag index')
    got=lpol_sdiff(0,status=st)
    call insist(st==1 .and. size(got)==0,'invalid seasonal period')
    got=lpol_fima(0.1_dp,n=-1,status=st)
    call insist(st==1 .and. size(got)==0,'negative fractional length')
    got=lpol_fiar(0.1_dp,n=1000001,status=st)
    call insist(st==1 .and. size(got)==0,'oversized fractional length')
    bad=ieee_value(0.0_dp,ieee_quiet_nan)
    got=lpol_fima(bad,status=st)
    call insist(st==1 .and. size(got)==0,'nonfinite fractional exponent')
    sp=lpol2index([bad])
    call insist(sp%status==1,'nonfinite polynomial coefficient')
    got=index2lpol([bad],[0],status=st)
    call insist(st==1 .and. size(got)==0,'nonfinite sparse coefficient')
    got=lpol_fima(1.0e308_dp,n=10,status=st)
    call insist(st==3 .and. size(got)==0,'overflowing fractional recurrence')
    got=lpol_fima(0.0_dp,n=5,status=st)
    call insist(st==0 .and. all(got==[1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]),'zero fractional MA')
    got=lpol_fiar(0.0_dp,n=5,status=st)
    call insist(st==0 .and. all(got==[1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]),'zero fractional AR')
    print '(a,i0,a,i0,a,i0,a,i0)', 'PASS lag polynomials: fractional=',nfrac, &
        ', seasonal=',nseason,', sparse=',nsparse,', numerical checks=',checks

contains
    subroutine insist(ok,what)
        logical, intent(in) :: ok        !! Whether the assertion passed
        character(len=*), intent(in) :: what !! Diagnostic description
        if (.not.ok) then
            print '(a,1x,a)', 'FAILED',what
            error stop 1
        end if
    end subroutine insist
    subroutine compare(observed,wanted,what,nchecks)
        real(dp), intent(in) :: observed(:) !! Fortran output coefficients
        real(dp), intent(in) :: wanted(:)  !! Python reference coefficients
        character(len=*), intent(in) :: what !! Diagnostic name
        integer, intent(inout) :: nchecks !! Accumulated number of numerical checks
        real(dp) :: difference
        call insist(size(observed)==size(wanted),what//' length')
        if (size(observed)>0) then
            difference=maxval(abs(observed-wanted)/max(1.0_dp,abs(wanted)))
            if (difference>1.0e-12_dp) then
                print '(a,1x,a,1x,es15.7)', 'LARGE DISCREPANCY',what,difference
                error stop 1
            end if
        end if
        nchecks=nchecks+size(wanted)
    end subroutine compare
end program test_lag_polynomials
