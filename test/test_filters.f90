program test_filters
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels_filters, only : filter_results, filter_results_2d, &
        hpfilter, bkfilter, cffilter
    implicit none
    integer, parameter :: dp = real64
    integer :: nc, i, n, m, k, ic, drift_flag, failures, passed
    real(dp) :: lam, low, high, err, max_hp, max_bk, max_cf, nan
    real(dp), allocatable :: x(:,:), cyc(:,:), tr(:,:)
    type(filter_results) :: r
    type(filter_results_2d) :: r2
    failures = 0
    passed = 0
    max_hp = 0.0_dp
    max_bk = 0.0_dp
    max_cf = 0.0_dp

    open(11, file='test/fixtures/filter_hp.txt', status='old', action='read')
    read(11,*) nc
    do ic = 1, nc
        read(11,*) n, lam
        allocate(x(n,1),cyc(n,1),tr(n,1))
        read(11,*) x(:,1)
        read(11,*) cyc(:,1)
        read(11,*) tr(:,1)
        r = hpfilter(x(:,1), lamb=lam)
        if (r%status/=0) then
            print *, 'HP failed with status',ic,trim(r%message)
            failures = failures+1
        else
            err = max(maxval(abs(r%cycle-cyc(:,1))/(1.0_dp+abs(cyc(:,1)))), &
                      maxval(abs(r%trend-tr(:,1))/(1.0_dp+abs(tr(:,1)))))
            max_hp = max(max_hp,err)
            if (err>3.0e-7_dp .or. r%first_index/=1 .or. r%last_index/=n) then
                print *, 'HP mismatch',ic,'err',err,'lambda',lam,'n',n
                failures = failures+1
            else if (maxval(abs(r%cycle+r%trend-x(:,1))) > 1.0e-9_dp) then
                failures = failures+1
            else
                passed = passed+1
            end if
        end if
        deallocate(x,cyc,tr)
    end do
    close(11)

    open(11, file='test/fixtures/filter_bk.txt',status='old',action='read')
    read(11,*) nc
    do ic=1,nc
        read(11,*) n,m,k,low,high
        allocate(x(n,m),cyc(n-2*k,m))
        do i=1,n
            read(11,*) x(i,:)
        end do
        do i=1,n-2*k
            read(11,*) cyc(i,:)
        end do
        if (m==1) then
            r = bkfilter(x(:,1),low=low,high=high,k=k)
            if (r%status/=0) then
                print *, 'BK status failure:',ic, trim(r%message)
                failures=failures+1
            else
                err = maxval(abs(r%cycle-cyc(:,1))/(1.0_dp+abs(cyc(:,1))))
                max_bk = max(max_bk,err)
                if (err>2.0e-10_dp .or. allocated(r%trend) .or. &
                    r%first_index/=k+1 .or. r%last_index/=n-k) then
                    print *, 'BK mismatch',ic,'err',err
                    failures=failures+1
                else
                    passed=passed+1
                end if
            end if
        else
            r2 = bkfilter(x,low=low,high=high,k=k)
            if (r2%status/=0) then
                print *, 'BK 2d status failure',ic,trim(r2%message)
                failures=failures+1
            else
                err=maxval(abs(r2%cycle-cyc)/(1.0_dp+abs(cyc)))
                max_bk=max(max_bk,err)
                if (err>2.0e-10_dp .or. allocated(r2%trend) .or. &
                    r2%first_index/=k+1 .or. r2%last_index/=n-k) then
                    print *, 'BK 2d mismatch',ic,'err',err
                    failures=failures+1
                else
                    passed=passed+1
                end if
            end if
        end if
        deallocate(x,cyc)
    end do
    close(11)

    open(11,file='test/fixtures/filter_cf.txt',status='old',action='read')
    read(11,*) nc
    do ic=1,nc
        read(11,*) n,m,drift_flag,low,high
        allocate(x(n,m),cyc(n,m),tr(n,m))
        do i=1,n
            read(11,*) x(i,:)
        end do
        do i=1,n
            read(11,*) cyc(i,:)
        end do
        do i=1,n
            read(11,*) tr(i,:)
        end do
        if (m==1) then
            r=cffilter(x(:,1),low=low,high=high,drift=drift_flag/=0)
            if (r%status/=0) then
                print *, 'CF status failure',ic,trim(r%message)
                failures=failures+1
            else
                err=max(maxval(abs(r%cycle-cyc(:,1))/(1.0_dp+abs(cyc(:,1)))), &
                        maxval(abs(r%trend-tr(:,1))/(1.0_dp+abs(tr(:,1)))))
                max_cf=max(max_cf,err)
                if (err>2.0e-10_dp .or. r%first_index/=1 .or. r%last_index/=n) then
                    print *, 'CF mismatch',ic,'err',err,'n',n,'drift',drift_flag
                    failures=failures+1
                else
                    passed=passed+1
                end if
            end if
        else
            r2=cffilter(x,low=low,high=high,drift=drift_flag/=0)
            if (r2%status/=0) then
                print *, 'CF 2d status failure',ic,trim(r2%message)
                failures=failures+1
            else
                err=max(maxval(abs(r2%cycle-cyc)/(1.0_dp+abs(cyc))), &
                        maxval(abs(r2%trend-tr)/(1.0_dp+abs(tr))))
                max_cf=max(max_cf,err)
                if (err>2.0e-10_dp .or. r2%first_index/=1 .or. r2%last_index/=n) then
                    print *, 'CF 2d mismatch',ic,'err',err,'n',n,'drift',drift_flag
                    failures=failures+1
                else
                    passed=passed+1
                end if
            end if
        end if
        deallocate(x,cyc,tr)
    end do
    close(11)

    ! Confirm domain / non-finite handling and zero-sum invariants.
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    r=hpfilter([1.0_dp])
    if (r%status==0) failures=failures+1
    r=hpfilter([1.0_dp,2.0_dp,3.0_dp],lamb=-1.0_dp)
    if (r%status==0) failures=failures+1
    r=hpfilter([1.0_dp,nan,3.0_dp])
    if (r%status==0) failures=failures+1
    r=bkfilter([1.0_dp,2.0_dp,3.0_dp],k=3)
    if (r%status==0) failures=failures+1
    r=bkfilter([1.0_dp,2.0_dp,3.0_dp],k=-1)
    if (r%status==0) failures=failures+1
    r=bkfilter([1.0_dp,2.0_dp,3.0_dp],low=12.0_dp,high=6.0_dp,k=0)
    if (r%status==0) failures=failures+1
    r=cffilter([1.0_dp])
    if (r%status==0) failures=failures+1
    r=cffilter([1.0_dp,2.0_dp,3.0_dp],low=1.5_dp)
    if (r%status==0) failures=failures+1
    r=cffilter([1.0_dp,nan,3.0_dp])
    if (r%status==0) failures=failures+1
    r2=bkfilter(reshape([real(dp)::],[0,0]))
    if (r2%status==0) failures=failures+1
    r2=cffilter(reshape([real(dp)::],[0,0]))
    if (r2%status==0) failures=failures+1
    r=bkfilter([(3.0_dp,i=1,35)])
    if (r%status/=0) then
        failures=failures+1
    else if (maxval(abs(r%cycle))>1.0e-12_dp) then
        failures=failures+1
    end if
    r=hpfilter([1.0_dp,4.0_dp,8.0_dp,10.0_dp],lamb=0.0_dp)
    if (r%status/=0) then
        failures=failures+1
    else if (maxval(abs(r%cycle))>1.0e-13_dp) then
        failures=failures+1
    end if

    print '(a,i6,a,es13.5)', 'HP comparison:   ',88,' cases; largest scaled error: ',max_hp
    print '(a,i6,a,es13.5)', 'BK comparison:   ',126,' cases; largest scaled error: ',max_bk
    print '(a,i6,a,es13.5)', 'CF comparison:   ',264,' cases; largest scaled error: ',max_cf
    print *, 'Reference cases passed:',passed
    if (failures/=0) then
        print *, 'Filter regression test FAILED; failures:', failures
        error stop 1
    end if
    if (passed/=478) error stop 'Incorrect fixture case count'
    print *, 'Time-series filter verification PASSED'
end program test_filters
