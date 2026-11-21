program test_bernstein
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : bernstein_uv_distribution, bernstein_bv_distribution, &
        bernstein_evaluation_result, bernstein_uv_from_data, bernstein_uv_from_cdf, &
        bernstein_bv_from_data, bernstein_bv_from_cdf, bernstein_bv_marginal
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, kind, ndata, n1, n2, nq, id, cases, checks, i,j
    real(dp), allocatable :: flat(:), x(:,:), query(:), expected_pdf(:), expected_cdf(:)
    real(dp), allocatable :: exp_mp1(:),exp_mc1(:),exp_mp2(:),exp_mc2(:), grid(:)
    real(dp) :: maxdiff,scale_diff
    type(bernstein_uv_distribution) :: uv, marginal
    type(bernstein_bv_distribution) :: bv
    type(bernstein_evaluation_result) :: result_pdf, result_cdf
    character(len=256) :: file_path

    file_path='test/data/bernstein_reference.txt'
    if (command_argument_count()>=1) call get_command_argument(1,file_path)
    open(newunit=unit,file=trim(file_path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open Bernstein reference file'
    read(unit,*,iostat=ios) cases
    if (ios/=0 .or. cases<1) error stop 'Invalid reference case count'
    maxdiff=0.0_dp
    checks=0
    do id=1,cases
        read(unit,*,iostat=ios) kind,ndata,n1,n2,nq
        if (ios/=0 .or. n1<1 .or. nq<1) error stop 'Invalid Bernstein reference case'
        if (kind==1) then
            allocate(flat(ndata),query(nq),expected_pdf(nq),expected_cdf(nq))
            read(unit,*) flat
            read(unit,*) query
            read(unit,*) expected_pdf
            read(unit,*) expected_cdf
            uv=bernstein_uv_from_data(flat,n1)
            if (uv%status/=0) then
                print *, id,trim(uv%message)
                error stop 'Univariate data construction failed'
            end if
            result_pdf=uv%pdf(query)
            result_cdf=uv%cdf(query)
        else if (kind==2) then
            allocate(flat(n1+1),query(nq),expected_pdf(nq),expected_cdf(nq))
            read(unit,*) flat
            read(unit,*) query
            read(unit,*) expected_pdf
            read(unit,*) expected_cdf
            uv=bernstein_uv_from_cdf(flat)
            if (uv%status/=0) error stop 'Univariate grid construction failed'
            result_pdf=uv%pdf(query,method='beta')
            result_cdf=uv%cdf(query,method='bpoly')
        else if (kind==3 .or. kind==4) then
            allocate(query(2*nq),expected_pdf(nq),expected_cdf(nq))
            if (kind==3) then
                allocate(flat(2*ndata))
                read(unit,*) flat
                bv=bernstein_bv_from_data(transpose(reshape(flat,[2,ndata])),[n1,n2])
            else
                allocate(flat((n1+1)*(n2+1)))
                read(unit,*) flat
                bv=bernstein_bv_from_cdf(reshape(flat,[n1+1,n2+1]))
            end if
            read(unit,*) query
            read(unit,*) expected_pdf
            read(unit,*) expected_cdf
            allocate(exp_mp1(nq),exp_mc1(nq),exp_mp2(nq),exp_mc2(nq))
            read(unit,*) exp_mp1
            read(unit,*) exp_mc1
            read(unit,*) exp_mp2
            read(unit,*) exp_mc2
            if (bv%status/=0) then
                print *, id, trim(bv%message)
                error stop 'Bivariate construction failed'
            end if
            x=transpose(reshape(query,[2,nq]))
            result_pdf=bv%pdf(x)
            result_cdf=bv%cdf(x)
            marginal=bv%marginal(1)
            if (marginal%status/=0) error stop 'First marginal construction failed'
            call check_values(marginal%pdf(x(:,1)),exp_mp1,id,checks,maxdiff)
            call check_values(marginal%cdf(x(:,1)),exp_mc1,id,checks,maxdiff)
            marginal=bernstein_bv_marginal(bv,2)
            if (marginal%status/=0) error stop 'Second marginal construction failed'
            call check_values(marginal%pdf(x(:,2)),exp_mp2,id,checks,maxdiff)
            call check_values(marginal%cdf(x(:,2)),exp_mc2,id,checks,maxdiff)
        else
            error stop 'Unknown Bernstein reference kind'
        end if
        call check_values(result_pdf,expected_pdf,id,checks,maxdiff)
        call check_values(result_cdf,expected_cdf,id,checks,maxdiff)
        if (allocated(flat)) deallocate(flat)
        if (allocated(query)) deallocate(query)
        if (allocated(x)) deallocate(x)
        deallocate(expected_pdf,expected_cdf)
        if (allocated(exp_mp1)) deallocate(exp_mp1,exp_mc1,exp_mp2,exp_mc2)
    end do
    close(unit)

    ! Regression cases for boundary behavior and deliberately malformed inputs.
    uv=bernstein_uv_from_cdf([0.0_dp,0.4_dp,1.0_dp])
    if (uv%status/=0) error stop 'Valid manual grid rejected'
    result_cdf=uv%cdf([0.0_dp,1.0_dp])
    if (result_cdf%status/=0) error stop 'CDF at endpoints failed'
    if (abs(result_cdf%values(1))>1.0e-14_dp .or. &
        abs(result_cdf%values(2)-1.0_dp)>1.0e-14_dp) error stop 'CDF endpoints incorrect'
    uv=bernstein_uv_from_cdf([0.1_dp,0.5_dp,1.0_dp])
    if (uv%status==0) error stop 'Nonzero left edge not rejected'
    uv=bernstein_uv_from_cdf([0.0_dp,0.8_dp,0.4_dp,1.0_dp])
    if (uv%status==0) error stop 'Negative cell mass not rejected'
    uv=bernstein_uv_from_data([1.5_dp],3)
    if (uv%status==0) error stop 'Out-of-range sample not rejected'
    uv=bernstein_uv_from_data([0.5_dp],0)
    if (uv%status==0) error stop 'Zero bin count not rejected'
    bv=bernstein_bv_from_cdf(reshape([0.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]))
    if (bv%status/=0) error stop 'Bivariate single cell rejected'
    marginal=bv%marginal(3)
    if (marginal%status==0) error stop 'Invalid marginal dimension not rejected'
    result_pdf=bv%pdf(reshape([1.25_dp,0.5_dp],[1,2]))
    if (result_pdf%status==0) error stop 'Out-of-range evaluation not rejected'
    uv=bernstein_uv_from_cdf([0.0_dp,0.5_dp,1.0_dp])
    result_pdf=uv%pdf([0.5_dp],method='unsupported')
    if (result_pdf%status==0) error stop 'Invalid method not rejected'
    checks=checks+8

    ! Modal recurrence must remain numerically stable for high grid resolution.
    allocate(grid(601))
    do i=1,601
        grid(i)=real(i-1,dp)/600.0_dp
    end do
    uv=bernstein_uv_from_cdf(grid)
    if (uv%status/=0) error stop 'Large-degree grid rejected'
    result_pdf=uv%pdf([0.001_dp,0.30_dp,0.98_dp])
    result_cdf=uv%cdf([0.001_dp,0.30_dp,0.98_dp])
    if (result_pdf%status/=0 .or. result_cdf%status/=0) error stop 'Large-degree evaluation failed'
    if (maxval(abs(result_pdf%values-1.0_dp))>1.0e-10_dp) &
        error stop 'High-degree uniform PDF differs from one'
    if (maxval(abs(result_cdf%values-[0.001_dp,0.30_dp,0.98_dp]))>1.0e-10_dp) &
        error stop 'High-degree uniform CDF differs from identity'
    checks=checks+6
    print '(a,i0,a,i0,a,es13.5)', 'BERNSTEIN PASSED: datasets=', cases, &
        ', checks=', checks, ', max scaled discrepancy=', maxdiff
contains
    subroutine check_values(r,expected,case_id,nchecks,maximum)
        type(bernstein_evaluation_result), intent(in) :: r !! Fortran evaluation result
        real(dp), intent(in) :: expected(:)                !! statsmodels reference values
        integer, intent(in) :: case_id                     !! identifier in reference fixture
        integer, intent(inout) :: nchecks                  !! count of numerical checks
        real(dp), intent(inout) :: maximum                 !! maximum scaled absolute difference
        integer :: k
        real(dp) :: delta
        if (r%status/=0) then
            print *, 'Case ',case_id, trim(r%message)
            error stop 'Bernstein evaluation returned an error'
        end if
        if (size(r%values)/=size(expected)) error stop 'Evaluation output size mismatch'
        do k=1,size(expected)
            delta=abs(r%values(k)-expected(k))/(1.0_dp+abs(expected(k)))
            if (delta>3.0e-11_dp) then
                print *, 'Case/point/Fortran/Python:',case_id,k,r%values(k),expected(k)
                error stop 'Bernstein numeric reference mismatch'
            end if
            maximum=max(maximum,delta)
            nchecks=nchecks+1
        end do
    end subroutine check_values
end program test_bernstein
