! SPDX-License-Identifier: MIT
! Reference tests against statsmodels 0.14.6 OLSInfluence and outlier_test.
program test_outliers_influence
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_outliers_influence
    use statsmodels_regression, only : regression_results, ols, wls
    implicit none
    integer, parameter :: dp=real64
    integer :: u,nc,i,n,k,j,c,passed
    real(dp) :: worst
    real(dp), allocatable :: x(:,:),y(:),mat(:,:),dfb(:,:),dfbs(:,:),betas(:,:), &
        probs(:,:),vifs(:),extras(:)
    type(regression_results) :: fit
    type(ols_influence_results) :: z
    type(outlier_test_results) :: o
    type(vif_results) :: v

    worst=0.0_dp
    passed=0
    open(newunit=u,file='test/fixtures/outliers_influence.txt',status='old',action='read')
    read(u,*) nc
    do i=1,nc
        read(u,*) n,k
        allocate(x(n,k),y(n),mat(n,14),dfb(n,k),dfbs(n,k),betas(n,k), &
            probs(n,5),vifs(k),extras(2))
        read(u,*) x
        read(u,*) y
        read(u,*) mat
        read(u,*) dfb
        read(u,*) dfbs
        read(u,*) betas
        read(u,*) probs
        read(u,*) vifs
        read(u,*) extras
        fit=ols(y,x)
        if (fit%status/=0) then
            print *, 'OLS fit failure', i, fit%message
            error stop 1
        end if
        z=ols_influence(fit)
        if (z%status/=0) then
            print *, 'Influence fit failure', i, z%message
            error stop 1
        end if
        call compare_vec(z%hat_matrix_diag,mat(:,1),'hat',i)
        call compare_vec(z%resid_press,mat(:,2),'press',i)
        call compare_vec(z%resid_studentized_internal,mat(:,3),'internal',i)
        call compare_vec(z%resid_studentized_external,mat(:,4),'external',i)
        call compare_vec(z%cooks_distance,mat(:,5),'cook_d',i)
        call compare_vec(z%cooks_pvalue,mat(:,6),'cook_p',i)
        call compare_vec(z%dffits_internal,mat(:,7),'dffits_int',i)
        call compare_vec(z%dffits,mat(:,8),'dffits',i)
        call compare_vec(z%sigma2_not_obsi,mat(:,9),'sigma2_loo',i)
        call compare_vec(z%cov_ratio,mat(:,10),'covratio',i)
        call compare_vec(z%resid_std,mat(:,11),'resid_std',i)
        call compare_vec(z%influence,mat(:,12),'influence',i)
        call compare_vec(z%hat_diag_factor,mat(:,13),'hat_factor',i)
        call compare_vec(z%resid_var,mat(:,14),'resid_var',i)
        call compare_mat(z%dfbeta,dfb,'dfbeta',i)
        call compare_mat(z%dfbetas,dfbs,'dfbetas',i)
        call compare_mat(z%params_not_obsi,betas,'params_loo',i)
        call check(z%ess_press,extras(1),'ess_press',i)
        call check(z%dffits_threshold,extras(2),'dffits_threshold',i)
        do c=1,4
            select case(c)
            case(1)
                o=outlier_test(fit,method='bonf')
            case(2)
                o=outlier_test(fit,method='holm')
            case(3)
                o=outlier_test(fit,method='fdr_bh')
            case(4)
                o=outlier_test(fit,method='fdr_by')
            end select
            if(o%status/=0 .or. size(o%indices)/=n) then
                print *, 'Outlier test failed',i,c,trim(o%message)
                error stop 1
            end if
            call compare_vec(o%student_resid,mat(:,4),'outlier_stat',i)
            call compare_vec(o%unadjusted_pvalue,probs(:,1),'outlier_raw',i)
            call compare_vec(o%adjusted_pvalue,probs(:,c+1),'outlier_adj',i)
            if (any(o%reject.neqv.(o%adjusted_pvalue<=o%alpha))) error stop 'reject flag mismatch'
        end do
        o=outlier_test(fit,method='bonf',order=.true.,cutoff=0.05_dp)
        if(o%status/=0) error stop 'sorted outlier test failed'
        do j=1,size(o%indices)
            if (o%adjusted_pvalue(j)>=0.05_dp) error stop 'cutoff not honored'
            call check(o%adjusted_pvalue(j),probs(o%indices(j),2),'sorted pval',i)
            if(j>1) then
                if (abs(o%student_resid(j))>abs(o%student_resid(j-1))+1.0e-12_dp) &
                    error stop 'outlier sort failed'
            end if
        end do
        do j=1,k
            v=variance_inflation_factor(x,j)
            if(v%status/=0) then
                print *, 'VIF status',i,j,trim(v%message)
                error stop 1
            end if
            call check(v%value,vifs(j),'vif',i)
        end do
        passed=passed+1
        deallocate(x,y,mat,dfb,dfbs,betas,probs,vifs,extras)
    end do
    close(u)
    call invalid_tests()
    print '(a,i0,a,es12.4)', 'OUTLIERS INFLUENCE PASS: ',passed, &
        ' independently generated statsmodels models, worst scaled difference ',worst
contains
    subroutine check(got,ref,what,index)
        real(dp), intent(in) :: got,ref
        character(len=*), intent(in) :: what
        integer, intent(in) :: index
        real(dp) :: err
        if(.not.ieee_is_finite(got) .or. .not.ieee_is_finite(ref)) then
            print *, 'Nonfinite',what,index,got,ref
            error stop 1
        end if
        err=abs(got-ref)/(1.0_dp+abs(ref))
        worst=max(worst,err)
        if(err>3.0e-7_dp) then
            print *, 'Mismatch ',what,index,got,ref,err
            error stop 1
        end if
    end subroutine check

    subroutine compare_vec(got,ref,what,index)
        real(dp), intent(in) :: got(:),ref(:)
        character(len=*), intent(in) :: what
        integer, intent(in) :: index
        integer :: j
        if(size(got)/=size(ref)) error stop 'vector shape mismatch'
        do j=1,size(got)
            call check(got(j),ref(j),what,index)
        end do
    end subroutine compare_vec

    subroutine compare_mat(got,ref,what,index)
        real(dp), intent(in) :: got(:,:),ref(:,:)
        character(len=*), intent(in) :: what
        integer, intent(in) :: index
        integer :: j,l
        if(any(shape(got)/=shape(ref))) error stop 'matrix shape mismatch'
        do l=1,size(got,2)
            do j=1,size(got,1)
                call check(got(j,l),ref(j,l),what,index)
            end do
        end do
    end subroutine compare_mat

    subroutine invalid_tests()
        real(dp) :: xx(7,2), yy(7),w(7)
        integer :: j
        type(regression_results) :: f
        type(ols_influence_results) :: inf
        type(outlier_test_results) :: ot
        type(vif_results) :: vr
        do j=1,7
            xx(j,:)=[1.0_dp,real(j,dp)]
            yy(j)=3.0_dp+0.7_dp*real(j,dp)+0.1_dp*real(mod(j,3),dp)
        end do
        f=ols(yy,xx)
        inf=ols_influence(f)
        if (inf%status/=0) error stop 'valid small OLS failed'
        ot=outlier_test(f,method='not-a-method')
        if (ot%status==0) error stop 'Invalid multitest method accepted'
        ot=outlier_test(f,cutoff=-0.2_dp)
        if (ot%status==0) error stop 'Invalid cutoff accepted'
        ot=outlier_test(f,alpha=1.5_dp)
        if (ot%status==0) error stop 'Invalid alpha accepted'
        vr=variance_inflation_factor(xx,0)
        if (vr%status==0) error stop 'Invalid VIF column accepted'
        xx(:,2)=2.0_dp
        f=ols(yy,xx)
        inf=ols_influence(f)
        if (inf%status==0) error stop 'Rank deficient OLS influence accepted'
        xx(:,2)=[(real(j,dp),j=1,7)]
        w=[1.0_dp,1.1_dp,1.2_dp,1.3_dp,1.4_dp,1.5_dp,1.6_dp]
        f=wls(yy,xx,w)
        inf=ols_influence(f)
        if (inf%status==0) error stop 'WLS influence accepted'
    end subroutine invalid_tests
end program test_outliers_influence
