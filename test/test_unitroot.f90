program test_unitroot
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_unitroot, only : za_results, range_unitroot_results, &
        zivot_andrews, range_unit_root_test
    implicit none
    integer, parameter :: dp = real64
    integer :: ncases, n, i, j, lag, bp, nlag, case_no, failures, records
    real(dp) :: frac, v(6), maxdiff
    real(dp), allocatable :: x(:)
    character(len=6) :: mode, method
    type(za_results) :: za
    type(range_unitroot_results) :: rur

    failures=0
    maxdiff=0.0_dp
    open(unit=11,file='test/fixtures/unitroot_zivot_andrews.txt',status='old',action='read')
    read(11,*) ncases
    do case_no=1,ncases
        read(11,*) n, nlag, frac, mode, method
        allocate(x(n))
        do j=1,n
            read(11,*) x(j)
        end do
        read(11,*) v(1:5),lag,bp
        if (nlag==-1) then
            za=zivot_andrews(x,trim=frac,regression=trim(mode),autolag=trim(method))
        else
            za=zivot_andrews(x,trim=frac,maxlag=nlag,regression=trim(mode),autolag=trim(method))
        end if
        if (za%status/=0) then
            print *, 'ZA error in case ',case_no,trim(za%message)
            failures=failures+1
        else
            maxdiff=max(maxdiff,abs(za%statistic-v(1)))
            if (abs(za%statistic-v(1))>1.0e-6_dp .or. abs(za%pvalue-v(2))>2.0e-7_dp .or. &
                maxval(abs(za%critical_values-v(3:5)))>1.0e-10_dp .or. &
                za%usedlag/=lag .or. za%break_index/=bp) then
                print *, 'ZA discrepancy',case_no,trim(mode),trim(method),'stat',za%statistic,v(1), &
                    'pval',za%pvalue,v(2),'lags',za%usedlag,lag,'break',za%break_index,bp
                failures=failures+1
            end if
        end if
        deallocate(x)
    end do
    close(11)

    open(unit=11,file='test/fixtures/unitroot_range.txt',status='old',action='read')
    read(11,*) ncases
    do case_no=1,ncases
        read(11,*) n
        allocate(x(n))
        do j=1,n
            read(11,*) x(j)
        end do
        read(11,*) v(1:6)
        rur=range_unit_root_test(x)
        if (rur%status/=0) then
            print *, 'RUR error case',case_no,trim(rur%message)
            failures=failures+1
        else
            maxdiff=max(maxdiff,abs(rur%statistic-v(1)))
            if (abs(rur%statistic-v(1))>1.0e-10_dp .or. abs(rur%pvalue-v(2))>1.0e-12_dp .or. &
                maxval(abs(rur%critical_values-v(3:6)))>1.0e-12_dp) then
                print *, 'RUR discrepancy',case_no,'stat',rur%statistic,v(1), &
                    'pval',rur%pvalue,v(2),'cv',rur%critical_values,v(3:6)
                failures=failures+1
            end if
        end if
        deallocate(x)
    end do
    close(11)

    za=zivot_andrews([1.0_dp,2.0_dp,3.0_dp])
    if (za%status==0) failures=failures+1
    za=zivot_andrews([(1.0_dp,i=1,80)])
    if (za%status==0) failures=failures+1
    za=zivot_andrews([(real(i,dp),i=1,100)], trim=0.4_dp)
    if (za%status==0) failures=failures+1
    za=zivot_andrews([(real(i*i,dp),i=1,100)], regression='bad')
    if (za%status==0) failures=failures+1
    rur=range_unit_root_test([1.0_dp,2.0_dp])
    if (rur%status==0) failures=failures+1
    print *, 'Unit-root comparison: maximum ZA/RUR absolute statistic error:',maxdiff
    if (failures/=0) then
        print *, 'Unit-root test failed:',failures,'bad comparisons'
        error stop 1
    end if
    print *, 'Unit-root verification PASSED'
end program test_unitroot
