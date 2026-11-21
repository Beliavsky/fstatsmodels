! SPDX-License-Identifier: MIT
program test_pca
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels_pca, only : pca_fit, pca_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: raw(180,6), missing_rows(180,6), missing_cols(180,6), missing_em(180,6)
    real(dp), parameter :: w(6)=[.35_dp,1.1_dp,2.0_dp,.85_dp,1.45_dp,.55_dp]
    type(pca_results) :: r
    real(dp), allocatable :: t(:,:)
    call load_matrix('pca_endog.txt',raw)
    call load_matrix('pca_missing_row.txt',missing_rows)
    call load_matrix('pca_missing_col.txt',missing_cols)
    call load_matrix('pca_missing_em.txt',missing_em)
    r=pca_fit(raw,ncomp=3)
    call check(r,'standard')
    t=r%transform(raw)
    call assert_close(maxval(abs(t-r%factors)),0.0_dp,1.0e-7_dp,'transform matches fitted factors')
    call assert_close(maxval(abs(r%project()-r%projection)),0.0_dp,1.0e-10_dp,'stored projection')
    call assert_close(maxval(abs(r%project(ncomp=0)-spread(r%means,1,180))), &
        0.0_dp,1.0e-9_dp,'zero-component projection gives means')
    call assert_close(sum(r%factors(:,1)**2),1.0_dp,1.0e-8_dp,'normalized factors')
    r=pca_fit(raw,ncomp=3,standardize=.false.,weights=w)
    call check(r,'weighted')
    r=pca_fit(raw,ncomp=2,standardize=.false.,demean=.false.,normalize=.false.)
    call check(r,'unscaled')
    r=pca_fit(raw,ncomp=2,gls=.true.)
    call check(r,'gls')
    r=pca_fit(missing_rows,ncomp=3,missing='drop-row')
    call check(r,'drop_row')
    r=pca_fit(missing_cols,ncomp=3,missing='drop-col')
    call check(r,'drop_col')
    t=r%transform(missing_cols)
    if (size(t,1)/=180 .or. size(t,2)/=3) error stop 'PCA transform dropped-column support'
    call assert_close(maxval(abs(t-r%factors)),0.0_dp,1.0e-8_dp,'score transform after column deletion')
    r=pca_fit(missing_rows,ncomp=3,missing='drop-min')
    call check(r,'drop_min_row')
    r=pca_fit(missing_cols,ncomp=3,missing='drop-min')
    call check(r,'drop_min_col')
    r=pca_fit(missing_em,ncomp=3,missing='fill-em',tol_em=1.0e-9_dp,max_em_iter=500)
    call check(r,'em')
    if (r%n_imputed/=15 .or. r%em_iterations<1) error stop 'EM imputation count/iterations'
    if (.not.r%converged) error stop 'EM failed to converge'
    r=pca_fit(raw(1:4,:))
    if (r%status/=0 .or. r%ncomp/=3) error stop 'Wide centered PCA must reduce rank'
    block
        real(dp) :: constant_column(180,6)
        constant_column=raw
        constant_column(:,6)=2.0_dp
        r=pca_fit(constant_column,ncomp=2,standardize=.false.,demean=.false.)
        if (r%status/=0) error stop 'Unscaled PCA should accept a constant column'
        r=pca_fit(constant_column,ncomp=2)
        if (r%status==0) error stop 'Standardized PCA should reject a constant column'
    end block
    r=pca_fit(missing_em,ncomp=3)
    if (r%status==0) error stop 'Missing NaN without a strategy was accepted'
    r=pca_fit(raw,ncomp=3,weights=[1.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp])
    if (r%status==0) error stop 'Zero series weight accepted'
    r=pca_fit(raw,ncomp=7)
    if (r%status==0) error stop 'Overspecified components accepted'
    r=pca_fit(raw,ncomp=3,method='svd')
    if (r%status==0) error stop 'Unsupported SVD method silently accepted'
    r=pca_fit(raw,ncomp=3,missing='drop-nope')
    if (r%status==0) error stop 'Unknown missing-data option accepted'
    print *, 'PCA eigenvalues/weights/GLS/missing-EM/reference tests PASSED'
contains
    subroutine load_matrix(name,a)
        character(len=*), intent(in) :: name    !! fixture basename
        real(dp), intent(out) :: a(:,:)        !! output matrix
        integer :: unit,ios,k
        open(newunit=unit,file='test/data/'//name,status='old',iostat=ios)
        if (ios/=0) error stop 'Missing PCA input fixture'
        do k=1,size(a,1)
            read(unit,*,iostat=ios) a(k,:)
            if (ios/=0) error stop 'Invalid PCA data input fixture'
        end do
        close(unit)
    end subroutine load_matrix

    subroutine check(r,case_name)
        type(pca_results), intent(in) :: r       !! fitted PCA
        character(len=*), intent(in) :: case_name !! saved Python comparison
        real(dp), allocatable :: eigen(:),weights(:),rsquare(:),ic(:,:),mu(:),sigma(:),proj(:,:),imputed(:)
        integer, allocatable :: row_idx(:),col_idx(:)
        integer :: unit,ios,n,p,k,i,nmiss
        if (r%status/=0) then
            print *, 'PCA failure for ',case_name,': ',trim(r%message)
            error stop 'PCA fit failed'
        end if
        open(newunit=unit,file='test/data/pca_ref_'//case_name//'.txt',status='old',iostat=ios)
        if (ios/=0) error stop 'Missing PCA reference fixture'
        read(unit,*) n,p,k
        if (r%nobs/=n .or. r%nvars/=p .or. r%ncomp/=k) error stop 'PCA output dimensions mismatch'
        allocate(eigen(k),weights(p),rsquare(0:k),ic(0:k,3),mu(p),sigma(p),proj(3,p))
        allocate(row_idx(n),col_idx(p))
        read(unit,*) eigen
        read(unit,*) weights
        read(unit,*) rsquare
        do i=0,k
            read(unit,*) ic(i,:)
        end do
        read(unit,*) mu
        read(unit,*) sigma
        do i=1,3
            read(unit,*) proj(i,:)
        end do
        read(unit,*) row_idx
        read(unit,*) col_idx
        if (case_name=='em') then
            nmiss=15
        else
            nmiss=1
        end if
        allocate(imputed(nmiss))
        read(unit,*) imputed
        close(unit)
        call assert_close(maxval(abs(r%eigenvalues-eigen)),0.0_dp,3.0e-5_dp,case_name//' eigenvalues')
        call assert_close(maxval(abs(r%weights-weights)),0.0_dp,5.0e-5_dp,case_name//' weights')
        call assert_close(maxval(abs(r%rsquare-rsquare)),0.0_dp,5.0e-5_dp,case_name//' R2')
        call assert_close(maxval(abs(r%ic-ic)),0.0_dp,5.0e-5_dp,case_name//' info criteria')
        call assert_close(maxval(abs(r%means-mu)),0.0_dp,5.0e-5_dp,case_name//' means')
        call assert_close(maxval(abs(r%scales-sigma)),0.0_dp,5.0e-5_dp,case_name//' sigmas')
        call assert_close(maxval(abs(r%projection(1:3,:)-proj)),0.0_dp,5.0e-5_dp,case_name//' projections')
        if (any(r%rows/=row_idx) .or. any(r%cols/=col_idx)) error stop 'PCA missing-data indices mismatch'
        if (case_name=='em') then
            ! Reference missingness mask can be recovered from frozen fixture.
            block
                real(dp) :: xm(180,6)
                integer :: ii,jj,m
                call load_matrix('pca_missing_em.txt',xm)
                m=0
                do jj=1,6
                    do ii=1,180
                        if (ieee_is_nan(xm(ii,jj))) then
                            m=m+1
                            call assert_close(r%adjusted_data(ii,jj),imputed(m),5.0e-5_dp,'EM filled value')
                        end if
                    end do
                end do
            end block
        end if
        print *, 'PCA reference passed: ', case_name
    end subroutine check

    subroutine assert_close(actual,expected,tolerance,description)
        real(dp), intent(in) :: actual         !! calculated quantity
        real(dp), intent(in) :: expected       !! expected value
        real(dp), intent(in) :: tolerance      !! maximum absolute difference
        character(len=*), intent(in) :: description !! check name
        if (.not.abs(actual-expected)<=tolerance) then
            print *, 'FAILED ',trim(description),' got ',actual,' expected ',expected
            error stop 'PCA numerical reference mismatch'
        end if
    end subroutine assert_close
end program test_pca
