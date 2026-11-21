! SPDX-License-Identifier: MIT
program test_cancorr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_cancorr, only : canonical_correlation_fit, cancorr_fit, &
        canonical_correlation_results, canonical_correlation_test_results
    implicit none
    integer, parameter :: dp=real64
    character(len=*), parameter :: fixtures='test/fixtures/cancorr_statsmodels_reference.dat'
    integer :: unit,ios,icase,ncases,n,px,py,k,j,match_count
    real(dp), allocatable :: x(:,:), y(:,:), xref(:,:), yref(:,:), cref(:)
    real(dp), allocatable :: sref(:,:),row(:,:), test_ref(:,:), mt(:,:)
    real(dp) :: diff,max_corr,max_coef,max_test,max_omni,sgn,z
    type(canonical_correlation_results) :: fitted, alias
    type(canonical_correlation_test_results) :: tests,alt

    open(newunit=unit,file=fixtures,status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Missing CCA Python statsmodels fixture'
    read(unit,*,iostat=ios) ncases
    if (ios /= 0 .or. ncases < 1) error stop 'Bad CCA case count'
    max_corr=0.0_dp
    max_coef=0.0_dp
    max_test=0.0_dp
    max_omni=0.0_dp
    match_count=0
    do icase=1,ncases
        read(unit,*,iostat=ios) n,px,py
        if (ios/=0) error stop 'Bad CCA header'
        k=min(px,py)
        allocate(y(n,py),x(n,px),xref(px,k),yref(py,k),cref(k))
        allocate(sref(5,k),test_ref(5,4),row(k,k),mt(k,k))
        read(unit,*,iostat=ios) y
        if (ios/=0) error stop 'Bad CCA endog'
        read(unit,*,iostat=ios) x
        if (ios/=0) error stop 'Bad CCA exog'
        read(unit,*,iostat=ios) cref
        if (ios/=0) error stop 'Bad CCA correlation reference'
        read(unit,*,iostat=ios) xref
        if (ios/=0) error stop 'Bad CCA X coefficient reference'
        read(unit,*,iostat=ios) yref
        if (ios/=0) error stop 'Bad CCA Y coefficient reference'
        read(unit,*,iostat=ios) sref
        if (ios/=0) error stop 'Bad CCA sequential test reference'
        read(unit,*,iostat=ios) test_ref
        if (ios/=0) error stop 'Bad CCA multivariate test reference'
        fitted=canonical_correlation_fit(y,x)
        if (fitted%status/=0) then
            print *, 'CCA fit failed at',icase,trim(fitted%message)
            error stop 'Unexpected CCA failure'
        end if
        diff=maxval(abs(fitted%cancorr-cref)/(1.0_dp+abs(cref)))
        max_corr=max(max_corr,diff)
        if (diff>2.0e-9_dp) then
            print *, 'CCA corr mismatch',icase,diff
            print *, fitted%cancorr
            print *, cref
            error stop 'Canonical correlations do not match statsmodels'
        end if
        do j=1,k
            sgn=1.0_dp
            if (dot_product(fitted%x_cancoef(:,j),xref(:,j)) < 0.0_dp) sgn=-1.0_dp
            diff=maxval(abs(fitted%x_cancoef(:,j)-sgn*xref(:,j))/(1.0_dp+abs(xref(:,j))))
            diff=max(diff,maxval(abs(fitted%y_cancoef(:,j)-sgn*yref(:,j))/(1.0_dp+abs(yref(:,j)))))
            max_coef=max(max_coef,diff)
            if (diff>2.0e-7_dp) then
                print *, 'CCA coefficient mismatch',icase,j,diff
                error stop 'Canonical coefficients do not match statsmodels'
            end if
            match_count=match_count+1
        end do
        row=matmul(transpose(fitted%x_scores),fitted%x_scores)
        mt=matmul(transpose(fitted%y_scores),fitted%y_scores)
        do j=1,k
            row(j,j)=row(j,j)-1.0_dp
            mt(j,j)=mt(j,j)-1.0_dp
        end do
        z=max(maxval(abs(row)),maxval(abs(mt)))
        if (z>1.0e-9_dp) error stop 'Canonical scores are not orthonormal'
        tests=fitted%corr_test()
        if (tests%status/=0) then
            print *, 'CCA tests failed at',icase,trim(tests%message)
            error stop 'Unexpected CCA tests failure'
        end if
        diff=maxval(abs(tests%wilks_lambda-sref(1,:))/(1.0_dp+abs(sref(1,:))))
        diff=max(diff,maxval(abs(tests%num_df-sref(2,:))/(1.0_dp+abs(sref(2,:)))))
        diff=max(diff,maxval(abs(tests%den_df-sref(3,:))/(1.0_dp+abs(sref(3,:)))))
        diff=max(diff,maxval(abs(tests%f_value-sref(4,:))/(1.0_dp+abs(sref(4,:)))))
        diff=max(diff,maxval(abs(tests%pvalue-sref(5,:))/(1.0_dp+abs(sref(5,:)))))
        max_test=max(max_test,diff)
        if (diff>2.0e-8_dp) then
            print *, 'CCA sequential test mismatch',icase,diff
            print *, 'F ref',sref(4,:)
            print *, 'F got',tests%f_value
            error stop 'CCA sequential tests do not match statsmodels'
        end if
        diff=maxval(abs(tests%mv_value-test_ref(1,:))/(1.0_dp+abs(test_ref(1,:))))
        diff=max(diff,maxval(abs(tests%mv_num_df-test_ref(2,:))/(1.0_dp+abs(test_ref(2,:)))))
        diff=max(diff,maxval(abs(tests%mv_den_df-test_ref(3,:))/(1.0_dp+abs(test_ref(3,:)))))
        diff=max(diff,maxval(abs(tests%mv_f_value-test_ref(4,:))/(1.0_dp+abs(test_ref(4,:)))))
        diff=max(diff,maxval(abs(tests%mv_pvalue-test_ref(5,:))/(1.0_dp+abs(test_ref(5,:)))))
        max_omni=max(max_omni,diff)
        if (diff>2.0e-8_dp) then
            print *, 'CCA omnibus test mismatch',icase,diff
            print *, 'Fortran',tests%mv_value,tests%mv_f_value,tests%mv_pvalue
            print *, 'Python ',test_ref(1,:),test_ref(4,:),test_ref(5,:)
            error stop 'CCA omnibus tests do not match statsmodels'
        end if
        if (mod(icase,17)==0) then
            alias=cancorr_fit(y,x)
            if (alias%status/=0) error stop 'CCA alias failed'
            if (maxval(abs(alias%cancorr-fitted%cancorr))>1.0e-13_dp) error stop 'CCA alias mismatch'
        end if
        deallocate(y,x,xref,yref,cref,sref,test_ref,row,mt)
    end do
    close(unit)
    print *, 'CCA statsmodels reference cases',ncases,'coefficient directions',match_count
    print *, 'Max scaled correlation error',max_corr
    print *, 'Max scaled coefficient error',max_coef
    print *, 'Max scaled sequential-test error',max_test
    print *, 'Max scaled omnibus-test error',max_omni
    block
        real(dp) :: badx(12,2), bady(12,2)
        badx=0.0_dp
        bady=0.0_dp
        do j=1,12
            badx(j,1)=real(j,dp)
            badx(j,2)=real(j*j,dp)
            bady(j,1)=sin(real(j,dp))
            bady(j,2)=cos(real(j,dp))
        end do
        fitted=cancorr_fit(bady,badx)
        if (fitted%status/=0) error stop 'CCA simple validation fit failed'
        fitted=cancorr_fit(bady(1:11,:),badx)
        if (fitted%status/=1) error stop 'CCA did not reject unequal observation counts'
        fitted=cancorr_fit(bady,badx,tolerance=-1.0_dp)
        if (fitted%status/=1) error stop 'CCA did not reject negative tolerance'
        badx(:,2)=badx(:,1)
        fitted=cancorr_fit(bady,badx)
        if (fitted%status/=2) error stop 'CCA did not reject exact collinearity'
        badx(1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
        fitted=cancorr_fit(bady,badx)
        if (fitted%status/=1) error stop 'CCA did not reject NaN'
        fitted=cancorr_fit(bady(1:2,:),bady(1:2,:))
        if (fitted%status/=1) error stop 'CCA did not reject insufficient sample size'
        alt=fitted%corr_test()
        if (alt%status/=1) error stop 'CCA tests did not reject unfitted model'
    end block
    block
        real(dp) :: xs(31,1), ys(31,1), arg
        do j=1,31
            arg=real(j,dp)
            xs(j,1)=sin(0.3_dp*arg)+0.1_dp*cos(0.5_dp*arg)
            ys(j,1)=-0.35_dp*xs(j,1)+cos(0.4_dp*arg)
        end do
        fitted=cancorr_fit(ys,xs)
        if (fitted%status/=0) error stop 'One-variable CCA failed'
        tests=fitted%corr_test()
        if (tests%status/=0) error stop 'One-variable Wilks test failed'
        if (abs(fitted%cancorr(1)-0.7459506116938457_dp)>1.0e-12_dp) &
            error stop 'One-variable CCA does not match absolute Pearson correlation'
        if (abs(tests%f_value(1)-36.38044765395135_dp)>1.0e-10_dp) &
            error stop 'One-variable Wilks F does not match Pearson test'
        if (abs(tests%pvalue(1)-1.460489238672536e-6_dp)>1.0e-13_dp) &
            error stop 'One-variable Wilks p-value does not match scipy.stats.pearsonr'
    end block
    print *, 'One-variable CCA and Pearson significance checks passed'
    print *, 'CCA invalid input and alias tests passed'
end program test_cancorr
