program test_manova
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_manova, only: manova_fit, manova_mv_test, manova_results
    implicit none
    integer, parameter :: dp=real64
    integer :: n,p,k,q,m,i,io
    real(dp), allocatable :: x(:,:),y(:,:),l(:,:),r(:,:),c(:,:),expect(:,:),beta(:,:),c2(:,:),expect2(:,:)
    type(manova_results) :: fit,alias,invalid
    open(newunit=io,file='test/data/manova_reference.dat',status='old',action='read')
    read(io,*) n,p,k,q,m
    allocate(x(n,p),y(n,k),l(q,p),r(k,m),c(q,m),expect(4,5),beta(p,k),c2(q,m),expect2(4,5))
    do i=1,n
        read(io,*) x(i,:),y(i,:)
    end do
    do i=1,q
        read(io,*) l(i,:)
    end do
    do i=1,k
        read(io,*) r(i,:)
    end do
    do i=1,q
        read(io,*) c(i,:)
    end do
    do i=1,4
        read(io,*) expect(i,:)
    end do
    do i=1,p
        read(io,*) beta(i,:)
    end do
    do i=1,q
        read(io,*) c2(i,:)
    end do
    do i=1,4
        read(io,*) expect2(i,:)
    end do
    close(io)
    fit=manova_fit(y,x,l,r,c)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'MANOVA fitting failed'
    end if
    if (maxval(abs(fit%params-beta))>1.0e-8_dp) error stop 'MANOVA coefficient mismatch'
    if (maxval(abs(fit%statistic-expect(:,1)))>1.0e-8_dp) error stop 'MANOVA statistic mismatch'
    if (maxval(abs(fit%df_num-expect(:,2)))>1.0e-8_dp) error stop 'MANOVA numerator DF mismatch'
    if (maxval(abs(fit%df_den-expect(:,3)))>1.0e-8_dp) error stop 'MANOVA denominator DF mismatch'
    if (maxval(abs(fit%fvalue-expect(:,4)))>1.0e-7_dp) error stop 'MANOVA F mismatch'
    if (maxval(abs(fit%pvalue-expect(:,5)))>1.0e-8_dp) error stop 'MANOVA pvalue mismatch'
    alias=manova_mv_test(y,x,l,r,c2)
    if (maxval(abs(alias%pvalue-expect2(:,5)))>1.0e-8_dp) error stop 'MANOVA moderate pvalue mismatch'
    if (maxval(abs(alias%fvalue-expect2(:,4)))>1.0e-8_dp) error stop 'MANOVA moderate F mismatch'
    alias=manova_mv_test(y,x,l,r,c)
    if (maxval(abs(alias%statistic-fit%statistic))>1.0e-12_dp) error stop 'Alias mismatch'
    invalid=manova_fit(y,x,l(:,1:p-1),r,c)
    if (invalid%status==0) error stop 'Invalid contrast accepted'
    print '(a,4f12.6)','MANOVA Wilks, Pillai, Hotelling, Roy: ', fit%statistic
    print '(a,4f12.6)','MANOVA moderate p-values: ',expect2(:,5)
    print *, 'MANOVA reference and validation tests PASSED'
end program test_manova
