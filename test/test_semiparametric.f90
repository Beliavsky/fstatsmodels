! SPDX-License-Identifier: MIT
program test_semiparametric
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only : semilinear_fit, partially_linear_fit, single_index_fit, single_index_cv, &
        semilinear_results, single_index_results, semiparametric_prediction
    implicit none
    type(semilinear_results) :: semi, semi2
    type(single_index_results) :: idx, idx2
    type(semiparametric_prediction) :: pred
    character(len=512) :: path
    integer :: npart,nidx,nauto,n,p,k,nq,ill,iloo,iauto,nf,u,i,j,checks
    real(dp) :: maxerr,cv_error,h,score,optimal,auto_gap
    real(dp), allocatable :: y(:),x(:,:),z(:,:),xq(:,:),zq(:,:),h0(:),factors(:),scores(:),hh(:), &
        b(:),cov(:,:),m(:),g(:),d(:,:)
    path='test/fixtures/semiparametric_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) npart,nidx,nauto
    checks=0
    maxerr=0.0_dp
    do i=1,npart
        read(u,*) n,p,k,nq,ill,iloo,iauto,nf
        allocate(y(n),x(n,p),z(n,k),xq(nq,p),zq(nq,k),h0(k),factors(nf),scores(nf),hh(k), &
            b(p),cov(p,p),m(nq),g(nq),d(nq,k))
        read(u,*) y
        do j=1,n
            read(u,*) x(j,:)
        end do
        do j=1,n
            read(u,*) z(j,:)
        end do
        do j=1,nq
            read(u,*) xq(j,:)
        end do
        do j=1,nq
            read(u,*) zq(j,:)
        end do
        read(u,*) h0
        read(u,*) factors
        read(u,*) scores
        read(u,*) hh
        read(u,*) b
        do j=1,p
            read(u,*) cov(j,:)
        end do
        read(u,*) m
        read(u,*) g
        do j=1,nq
            read(u,*) d(j,:)
        end do
        if (iauto==1) then
            semi=semilinear_fit(y,x,z,local_linear=ill==1,leave_one_out=iloo==1,cv_factors=factors)
        else
            semi=semilinear_fit(y,x,z,h0,local_linear=ill==1,leave_one_out=iloo==1)
        end if
        if (semi%status/=0) then
            print *, 'Partially linear case',i,trim(semi%message)
            error stop 'Partially linear fit failed'
        end if
        call check(semi%params,b,'partial beta')
        call check(reshape(semi%linear_fit%cov_params,[p*p]),reshape(cov,[p*p]),'partial HC0 covariance')
        call check(semi%bandwidth,hh,'bandwidth')
        call check(semi%cv_scores,scores,'profile CV scores')
        call check([semi%cv_score],[minval(scores)],'profile CV optimum')
        pred=semi%predict(xq,zq)
        if (pred%status/=0) error stop 'Partially linear prediction failed'
        call check(pred%mean,m,'partial prediction')
        call check(pred%nonparametric,g,'partial g')
        call check(reshape(pred%marginal_effects,[nq*k]),reshape(d,[nq*k]),'partial derivative')
        call check(reshape(pred%linear_effects,[nq*p]),reshape(spread(b,1,nq),[nq*p]),'linear derivative')
        deallocate(y,x,z,xq,zq,h0,factors,scores,hh,b,cov,m,g,d)
    end do
    print '(a,i0,a,es13.5)', 'PASS ',npart,' partially linear fits; maximum scaled error ',maxerr
    do i=1,nidx
        read(u,*) n,k,nq,ill
        allocate(y(n),x(n,k),xq(nq,k),b(k),m(nq),d(nq,k))
        read(u,*) y
        do j=1,n
            read(u,*) x(j,:)
        end do
        do j=1,nq
            read(u,*) xq(j,:)
        end do
        read(u,*) b
        read(u,*) h,score
        read(u,*) m
        do j=1,nq
            read(u,*) d(j,:)
        end do
        idx=single_index_fit(y,x,direction=b,bandwidth=h,local_linear=ill==1)
        if (idx%status/=0) then
            print *, 'Single index case',i,trim(idx%message)
            error stop 'Single index fit failed'
        end if
        call check(idx%params,b,'index normalized direction')
        call check([idx%cv_score],[score],'index CV')
        call check([single_index_cv(y,x,b,h,ill==1)],[score],'standalone index CV')
        pred=idx%predict(xq)
        if (pred%status/=0) error stop 'Single index prediction failed'
        call check(pred%mean,m,'index prediction')
        call check(reshape(pred%marginal_effects,[nq*k]),reshape(d,[nq*k]),'index marginal effects')
        ! Sign/scale of supplied direction and translation of predictor coordinates are irrelevant.
        idx2=single_index_fit(y,x+1.5_dp,direction=-3.0_dp*b,bandwidth=h,local_linear=ill==1)
        if (idx2%status/=0) error stop 'Index scale/translation fit failed'
        call check(idx2%params,idx%params,'index sign/scale invariance')
        pred=idx2%predict(xq+1.5_dp)
        call check(pred%mean,m,'index translation invariance')
        deallocate(y,x,xq,b,m,d)
    end do
    print '(a,i0,a,es13.5)', 'PASS ',nidx,' fixed-index fits; maximum scaled error ',maxerr
    auto_gap=0.0_dp
    do i=1,nauto
        read(u,*) n,ill
        allocate(y(n),x(n,2))
        read(u,*) y
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) optimal
        idx=single_index_fit(y,x,local_linear=ill==1,max_iter=300,tol=2.0e-6_dp,n_starts=3)
        if (idx%status/=0) then
            print *,trim(idx%message)
            error stop 'Automatic single index fit failed'
        end if
        cv_error=single_index_cv(y,x,idx%params,idx%bandwidth,ill==1)
        call check([idx%cv_score],[cv_error],'automatic index CV self-consistency')
        call check([norm2(idx%params)],[1.0_dp],'unit direction')
        auto_gap=max(auto_gap,idx%cv_score-optimal)
        print '(a,i0,a,2es15.6,a,l1)', 'Auto index case ',i,': achieved/reference CV ',idx%cv_score,optimal, &
            '; converged ',idx%converged
        if (idx%cv_score>optimal+2.0e-5_dp) error stop 'Automatic index score exceeds reference tolerance'
        ! Tune one coordinate block at a time, holding the joint optimum's other block fixed.
        idx2=single_index_fit(y,x,direction=idx%params,local_linear=ill==1,max_iter=250,tol=2.0e-6_dp)
        if (idx2%status/=0.or.idx2%direction_estimated) error stop 'Fixed direction bandwidth selection failed'
        call check(idx2%params,idx%params,'fixed direction during bandwidth selection')
        if (idx2%cv_score>idx%cv_score+1.0e-7_dp) error stop 'Bandwidth selection CV excess'
        idx2=single_index_fit(y,x,direction=idx%params,bandwidth=idx%bandwidth,estimate_direction=.true., &
            local_linear=ill==1,max_iter=250,tol=2.0e-6_dp,n_starts=1)
        if (idx2%status/=0.or..not.idx2%direction_estimated) error stop 'Fixed bandwidth direction selection failed'
        call check([idx2%bandwidth],[idx%bandwidth],'fixed bandwidth during direction selection')
        if (idx2%cv_score>idx%cv_score+1.0e-7_dp) error stop 'Direction selection CV excess'
        deallocate(y,x)
    end do
    close(u)
    ! Exact partially linear fit when g is affine; absorbed columns rejected.
    allocate(y(24),x(24,2),z(24,1))
    do j=1,24
        z(j,1)=real(j-12,dp)/8.0_dp
        x(j,1)=sin(real(j,dp))
        x(j,2)=cos(real(j,dp))
    end do
    y=1.4_dp*x(:,1)-0.8_dp*x(:,2)+3.0_dp*z(:,1)+2.0_dp
    semi=partially_linear_fit(y,x,z,[0.5_dp])
    if (semi%status/=0) error stop 'Exact affine partially linear fit failed'
    call check(semi%params,[1.4_dp,-0.8_dp],'affine exact beta')
    call check(semi%fittedvalues,y,'affine exact predictions')
    call check(semi%marginal_effects(:,1),spread(3.0_dp,1,24),'affine exact derivatives')
    semi2=semilinear_fit(y,x,z,[0.5_dp],leave_one_out=.false.)
    call check(semi2%params,semi%params,'ordinary Robinson exact beta')
    x(:,2)=z(:,1)
    semi=semilinear_fit(y,x,z,[0.5_dp])
    if (semi%status==0) error stop 'Absorbed regressor accepted'
    x(:,2)=x(:,1)+z(:,1)
    semi=semilinear_fit(y,x,z,[0.5_dp])
    if (semi%status==0) error stop 'Absorbed linear combination accepted'
    x(:,2)=1.0_dp
    semi=semilinear_fit(y,x,z,[0.5_dp])
    if (semi%status==0) error stop 'Intercept accepted'
    idx=single_index_fit(y,x)
    if (idx%status==0) error stop 'Constant index regressor accepted'
    x(:,2)=cos(z(:,1))
    idx=single_index_fit(y,x,direction=[0.0_dp,0.0_dp],bandwidth=0.4_dp)
    if (idx%status==0) error stop 'Zero direction accepted'
    idx=single_index_fit(y,x,bandwidth=-1.0_dp)
    if (idx%status==0) error stop 'Negative bandwidth accepted'
    y(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    idx=single_index_fit(y,x)
    if (idx%status==0) error stop 'Nonfinite response accepted'
    print '(a,i0,a,es13.5)', 'PASS ',checks,' numerical comparisons; maximum scaled error ',maxerr
    print '(a,i0,a,es13.5)', 'PASS ',nauto,' automatic direction/bandwidth fits; maximum CV excess ',auto_gap
    print *, 'PASS absorbed regressors, affine reproduction, sign/scale invariance and invalid inputs'
contains
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'Comparison shape mismatch'
        if (.not.all(ieee_is_finite(a))) error stop 'Nonfinite comparison'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (e>2.0e-9_dp) then
            print *,trim(label),e,a,b
            error stop 'Reference mismatch'
        end if
        maxerr=max(maxerr,e)
        checks=checks+size(a)
    end subroutine
end program
