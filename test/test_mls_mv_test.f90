! SPDX-License-Identifier: MIT
program test_mls_mv_test
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: multivariate_ls_fit, multivariate_ls_results, manova_results, manova_from_fit
    implicit none
    type(multivariate_ls_results) :: fit, bad
    type(manova_results) :: hyp, other
    type(manova_results), allocatable :: terms(:), skipped(:)
    real(dp), allocatable :: x(:,:), y(:,:), l(:,:), m(:,:), c(:,:), h(:,:), e(:,:), eigen(:), &
        scales(:), ref(:,:), ls(:,:), ms(:,:), cs(:,:), lx(:,:)
    real(dp) :: smallx(10,2), smally(10,2), ll(1,2), b(2,2), ix(2,2), ss(2,2), &
        nan, worst, worst_matrix, small, large
    integer :: io, nc, ic, n,p,k,q,r,i,j,ci, checks, nterms
    checks=0; worst=0.0_dp; worst_matrix=0.0_dp; nterms=0
    open(newunit=io,file='test/fixtures/mls_mv_test_reference.dat',status='old')
    read(io,*) nc
    do ic=1,nc
        read(io,*) n,p,k,q,r,ci
        allocate(x(n,p),y(n,k),l(q,p),m(k,r),c(q,r),h(r,r),e(r,r),eigen(r),scales(r),ref(4,5))
        call readmat(x); call readmat(y); call readmat(l); call readmat(m); call readmat(c)
        call readmat(h); call readmat(e); read(io,*) eigen; call readmat(ref)
        fit=multivariate_ls_fit(y,x,use_t=mod(ic,2)==0)
        if (fit%status/=0) then
            print *,ic,fit%message
            error stop 'MLS fit failed'
        end if
        hyp=fit%mv_test(l,m,c)
        call verify_hyp(hyp,ref)
        do i=1,r
            scales(i)=sqrt(e(i,i))
        end do
        do j=1,r
            do i=1,r
                call check_matrix((hyp%h(i,j)/scales(i))/scales(j),(h(i,j)/scales(i))/scales(j))
                call check_matrix((hyp%e(i,j)/scales(i))/scales(j),(e(i,j)/scales(i))/scales(j))
            end do
        end do
        do i=1,r
            call check(hyp%eigenvalues(i),eigen(i),'roots')
        end do
        if (hyp%df_resid/=n-p.or.hyp%n_restrictions/=q.or.hyp%n_responses/=r) error stop 'dimensions'
        if (any(hyp%contrast_l/=l).or.any(hyp%transform_m/=m).or.any(hyp%constant_c/=c)) error stop 'stored contrasts'
        checks=checks+3+size(l)+size(m)+size(c)
        other=manova_from_fit(fit%params,fit%inv_xtx,fit%residual_sscp,fit%df_resid,l,m,c)
        call verify_hyp(other,ref)
        terms=fit%mv_test()
        skipped=fit%mv_test(skip_intercept_test=.true.)
        if (size(terms)/=p.or.size(skipped)/=p-min(1,ci)) error stop 'number of term tests'
        j=0
        do i=1,p
            call readmat(ref)
            call verify_hyp(terms(i),ref)
            if (terms(i)%coefficient_index/=i) error stop 'index'
            checks=checks+1; nterms=nterms+1
            if (i==ci) cycle
            j=j+1
            call verify_hyp(skipped(j),ref)
            if (skipped(j)%coefficient_index/=i) error stop 'skip index'
            checks=checks+1
        end do
        ! Reuse the fit with identity transformation and an exactly zero hypothesis.
        lx=matmul(l,fit%params)
        hyp=fit%mv_test(l,c=lx)
        if (hyp%status/=0) error stop 'exact null test'
        if (any(hyp%statistic/=[1.0_dp,0.0_dp,0.0_dp,0.0_dp])) error stop 'exact null statistics'
        if (any(abs(hyp%fvalue)>0.0_dp.and.ieee_is_finite(hyp%fvalue))) error stop 'exact null F values'
        checks=checks+9
        deallocate(x,y,l,m,c,h,e,eigen,scales,ref,lx)
    end do
    close(io)
    do i=1,10
        smallx(i,:)=[1.0_dp,real(i,dp)]
        smally(i,:)=[sin(real(i,dp)),cos(real(i,dp))]
    end do
    fit=multivariate_ls_fit(smally,smallx)
    ll(1,:)=[0.0_dp,1.0_dp]
    hyp=fit%mv_test(ll)
    if (hyp%status/=0) error stop 'default arguments'
    other=fit%mv_test(ll,c=reshape([0.0_dp,0.0_dp],[1,2]))
    do i=1,4
        call check(hyp%statistic(i),other%statistic(i),'default target')
    end do
    ! Extreme contrast scale invariance.
    small=1.0e-90_dp; large=1.0e90_dp
    allocate(ls(1,2),ms(2,2),cs(1,2))
    ls=ll*large; ms=0.0_dp; ms(1,1)=small; ms(2,2)=large; cs=0.0_dp
    other=fit%mv_test(ls,ms,cs)
    if (other%status/=0) error stop 'scaled contrasts'
    do i=1,4
        call check(hyp%statistic(i),other%statistic(i),'scaled stats')
        call check(hyp%pvalue(i),other%pvalue(i),'scaled pvalues')
    end do
    ! Invalid shapes, rank, nonfinite contrasts, failed fits.
    hyp=fit%mv_test(ll(:,:1)); call reject(hyp)
    hyp=fit%mv_test(ll,ms(:1,:)); call reject(hyp)
    hyp=fit%mv_test(ll,c=cs(:,:1)); call reject(hyp)
    hyp=fit%mv_test(spread(ll(1,:),1,2)); call reject(hyp)
    hyp=fit%mv_test(ll,spread([1.0_dp,1.0_dp],2,2)); call reject(hyp)
    nan=ieee_value(0.0_dp,ieee_quiet_nan); ls(1,1)=nan
    hyp=fit%mv_test(ls); call reject(hyp)
    hyp=bad%mv_test(ll); call reject(hyp)
    terms=bad%mv_test(); if (size(terms)/=0) error stop 'failed fit returned terms'
    ! Singular full response covariance may still permit a valid response contrast.
    smally(:,2)=2.0_dp*smally(:,1)
    fit=multivariate_ls_fit(smally,smallx)
    hyp=fit%mv_test(ll); call reject(hyp)
    hyp=fit%mv_test(ll,m=reshape([1.0_dp,0.0_dp],[2,1]))
    if (hyp%status/=0) error stop 'valid subspace of singular responses'
    ! Strong and weak rank-one hypotheses from saved statistics.
    b=0.0_dp; ix=0.0_dp; ss=0.0_dp
    ix(1,1)=1.0_dp; ix(2,2)=1.0_dp; ss(1,1)=1.0_dp; ss(2,2)=1.0_dp
    b(2,1)=1.0e12_dp
    hyp=manova_from_fit(b,ix,ss,20,ll)
    if(hyp%status/=0) error stop 'strong effect'
    call check(hyp%statistic(4),1.0e24_dp,'strong Roy')
    call check(hyp%statistic(3),1.0e24_dp,'strong HL')
    if (hyp%fvalue(2)<1.0e23_dp) error stop 'lost strong-effect Pillai denominator'
    b(2,1)=1.0e-10_dp
    hyp=manova_from_fit(b,ix,ss,20,ll)
    if(hyp%status/=0.or.hyp%fvalue(1)<=0.0_dp) error stop 'lost weak-effect Wilks statistic'
    print *, 'Fitted multivariate hypotheses:',nc,' explicit,',nterms,' default; checks:',checks
    print *, 'Maximum scaled stat error:',worst,' matrix error:',worst_matrix
contains
    subroutine readmat(a)
        real(dp), intent(out) :: a(:,:)
        integer :: j
        do j=1,size(a,1)
            read(io,*) a(j,:)
        end do
    end subroutine readmat
    subroutine verify_hyp(a,ref)
        type(manova_results),intent(in) :: a
        real(dp),intent(in) :: ref(4,5)
        integer :: j
        if(a%status/=0) then
            print *,ic,a%message
            error stop 'hypothesis failed'
        end if
        do j=1,4
            call check(a%statistic(j),ref(j,1),'statistic')
            call check(a%df_num(j),ref(j,2),'numerator df')
            call check(a%df_den(j),ref(j,3),'denominator df')
            call check(a%fvalue(j),ref(j,4),'F statistic')
            call check(a%pvalue(j),ref(j,5),'p value')
        end do
    end subroutine verify_hyp
    subroutine check(a,b,label)
        real(dp),intent(in) :: a,b
        character(len=*),intent(in) :: label
        real(dp) :: d
        checks=checks+1
        if (ieee_is_nan(b)) then
            if (.not.ieee_is_nan(a)) error stop 'expected NaN'
            return
        end if
        d=abs(a-b)/max(1.0_dp,abs(b))
        if (.not.ieee_is_finite(a).or.d>3.0e-8_dp) then
            print *,ic,label,a,b,d
            error stop 'reference mismatch'
        end if
        worst=max(worst,d)
    end subroutine check
    subroutine check_matrix(a,b)
        real(dp),intent(in) :: a,b
        real(dp) :: d
        d=abs(a-b)/max(1.0_dp,abs(b))
        if (.not.ieee_is_finite(a).or.d>3.0e-8_dp) then
            print *,ic,a,b,d
            error stop 'SSCP mismatch'
        end if
        worst_matrix=max(worst_matrix,d); checks=checks+1
    end subroutine check_matrix
    subroutine reject(a)
        type(manova_results),intent(in) :: a
        if(a%status==0) error stop 'invalid hypothesis accepted'
        checks=checks+1
    end subroutine reject
end program test_mls_mv_test
