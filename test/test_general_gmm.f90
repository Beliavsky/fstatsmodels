! SPDX-License-Identifier: MIT
program test_general_gmm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only : gmm_results, gmm_fit, gmm_cue_fit, gmm_cue_criterion
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: methods(4)=[character(len=16)::'HC0','HC1','HAC','cluster']
    character(len=512) :: path
    character(len=16) :: wm
    integer :: u,n,l,method,ic,ir,steps,cu,icase,ncase,mode,stat,i
    integer, allocatable :: groups(:)
    real(dp), allocatable :: data(:,:),w0(:,:),b(:),g(:),d(:,:),w(:,:),s(:,:),cv(:,:),grad(:),g0(:),got(:)
    real(dp) :: start(2),q,p,q0,gotq,maxerr
    logical :: centered,correction
    type(gmm_results) :: fit,ref,other
    path='test/fixtures/general_gmm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    maxerr=0.0_dp
    do icase=1,ncase
        read(u,*) n,l,method,ic,ir,steps,cu
        wm=methods(method)
        centered=ic==1
        correction=ir==1
        allocate(data(n,1),groups(n),w0(l,l),b(2),g(l),d(l,2),w(l,l),s(l,l),cv(2,2),grad(2),g0(2),got(2))
        read(u,*) data
        read(u,*) groups
        read(u,*) start
        read(u,*) w0
        read(u,*) b
        read(u,*) g
        read(u,*) d
        read(u,*) w
        read(u,*) s
        read(u,*) cv
        read(u,*) q
        read(u,*) p
        read(u,*) grad
        read(u,*) q0
        read(u,*) g0
        do mode=1,2
            if (wm=='cluster') then
                call run_case(groups,correction)
            else
                call run_case()
            end if
            if (fit%status/=0.or..not.fit%converged) then
                print *, 'Case, mode, weight, centered, correction, steps, CUE:',icase,mode,trim(wm),ic,ir,steps,cu
                print *, fit%status,trim(fit%message),fit%grad_norm
                if (allocated(fit%params)) print *, 'fit/reference',fit%params,b
                error stop 'generic GMM did not converge'
            end if
            if (fit%nobs/=n.or.fit%k_params/=2.or.fit%k_moments/=l.or.fit%df_j/=l-2) error stop 'dimensions'
            if (fit%centered.neqv.centered) error stop 'centering metadata'
            if (fit%cluster_corrected.neqv.correction) error stop 'CR1 metadata'
            if (fit%continuously_updated.neqv.(cu==1)) error stop 'CUE metadata'
            if (fit%nstep/=steps) then
                ! Four-stage iteration may stop earlier on reaching the coefficient tolerance.
                if (steps/=4.or.fit%nstep/=3.or..not.fit%weights_converged) error stop 'stage count'
            end if
            if (fit%j_test_valid.neqv.(l>2.and.(steps>=2.or.cu==1))) error stop 'J flag'
            if (wm=='cluster') then
                if (fit%n_clusters/=count_unique(groups)) error stop 'cluster count'
            else
                if (fit%n_clusters/=0) error stop 'noncluster count'
            end if
            call check(fit%params,b,'params')
            call check(fit%moments,g,'moments')
            call check(reshape(fit%moment_jacobian,[l*2]),reshape(d,[l*2]),'mean Jacobian')
            call check(reshape(fit%weight_matrix,[l*l]),reshape(w,[l*l]),'W')
            call check(reshape(fit%moment_cov,[l*l]),reshape(s,[l*l]),'S')
            call check(reshape(fit%cov_params,[4]),reshape(cv,[4]),'covariance')
            call check(fit%bse,[sqrt(cv(1,1)),sqrt(cv(2,2))],'standard errors')
            call check(fit%tvalues,b/[sqrt(cv(1,1)),sqrt(cv(2,2))],'t values')
            call check(fit%pvalues,erfc(abs(b/[sqrt(cv(1,1)),sqrt(cv(2,2))])/sqrt(2.0_dp)),'p values')
            call check([fit%objective,fit%j_stat,fit%j_pvalue],[q,q,p],'objective and J')
            call check(fit%gradient,grad,'gradient at optimum')
            if (stat/=0) error stop 'criterion status'
            call check([gotq],[q0],'CUE criterion at start')
            call check(got,g0,'CUE gradient at start')
        end do
        deallocate(data,groups,w0,b,g,d,w,s,cv,grad,g0,got)
    end do
    close(u)
    ! Additional invariants and invalid/degenerate input checks.
    allocate(data(20,1),groups(20),w0(4,4))
    do i=1,20
        data(i,1)=sin(real(i,dp))*0.8_dp+0.15_dp*cos(real(3*i,dp))
        groups(i)=mod(i,5)*99-200
    end do
    start=[0.1_dp,-1.1_dp]
    ref=gmm_fit(data,start,2,normal_moments,nstep=2,jacobian=normal_jac)
    if (ref%status/=0) error stop 'just identified fit'
    call check(ref%params,[sum(data(:,1))/20.0_dp,log(sum((data(:,1)-sum(data(:,1))/20.0_dp)**2)/20.0_dp)], &
               'closed-form mean and log variance')
    other=gmm_fit(data,start,2,normal_moments,nstep=1,weight_method='HC1')
    if (other%status/=0) error stop 'HC1 just identified fit'
    call check(reshape(other%cov_params,[4]),reshape(ref%cov_params,[4])*20.0_dp/18.0_dp,'HC1 scaling')
    ref=gmm_cue_fit(data,start,4,normal_moments,weight_method='cluster',groups=groups,centered=.true., &
                    jacobian=normal_jac)
    other=gmm_cue_fit(data(20:1:-1,:),start,4,normal_moments,weight_method='cluster', &
                      groups=-groups(20:1:-1)*7+5,centered=.true.,jacobian=normal_jac)
    if (ref%status/=0.or.other%status/=0) error stop 'cluster permutation fits'
    call check(other%params,ref%params,'cluster permutation and relabeling')
    call check(reshape(other%cov_params,[4]),reshape(ref%cov_params,[4]),'cluster permutation covariance')
    fit=gmm_fit(data,start,1,normal_moments)
    if (fit%status/=1) error stop 'underidentified dimension'
    fit=gmm_fit(data,start,4,normal_moments,weight_method='iid')
    if (fit%status/=1) error stop 'iid not general'
    fit=gmm_fit(data,start,4,normal_moments,weight_method='HAC',hac_lags=20)
    if (fit%status/=1) error stop 'invalid HAC lag'
    fit=gmm_fit(data,start,4,normal_moments,groups=groups)
    if (fit%status/=1) error stop 'unexpected groups'
    fit=gmm_fit(data,start,4,normal_moments,weight_method='cluster')
    if (fit%status/=1) error stop 'missing groups'
    fit=gmm_cue_fit(data,start,4,normal_moments,weight_method='cluster',groups=mod(groups,2))
    if (fit%status/=2) error stop 'too few clusters'
    fit=gmm_fit(data,start,4,normal_moments,nstep=0)
    if (fit%status/=1) error stop 'bad stage count'
    fit=gmm_fit(data,start,4,normal_moments,weight_matrix=w0(:2,:2))
    if (fit%status/=1) error stop 'wrong weight shape'
    w0=0.0_dp
    fit=gmm_fit(data,start,4,normal_moments,weight_matrix=w0)
    if (fit%status/=2) error stop 'non-SPD weight'
    fit=gmm_fit(data,start,4,normal_moments,max_iter=1,tol=1.0e-12_dp)
    if (fit%status/=3.or.fit%j_test_valid.or.fit%converged) error stop 'nonconvergence flags'
    fit=gmm_fit(data,start,4,bad_moments)
    if (fit%status/=2) error stop 'nonfinite callback'
    fit=gmm_fit(data,start,4,normal_moments,jacobian=bad_jac)
    if (fit%status/=2) error stop 'rank deficient Jacobian'
    fit=gmm_fit(data,start,4,duplicate_moments,nstep=1)
    if (fit%status/=0) error stop 'one-step allows singular meat'
    fit=gmm_fit(data,start,4,duplicate_moments,nstep=2)
    if (fit%status/=2) error stop 'singular reweighting'
    fit=gmm_cue_fit(data,start,4,duplicate_moments)
    if (fit%status/=2) error stop 'singular CUE'
    print *, 'PASS: ',2*ncase,' general GMM fits (analytic and numeric derivatives) and edge cases'
    print *, 'Maximum scaled discrepancy:',maxerr
contains
    subroutine run_case(group,correct)
        integer, intent(in), optional :: group(:)
        logical, intent(in), optional :: correct
        if (cu==1) then
            if (mode==1) then
                fit=gmm_cue_fit(data,start,l,normal_moments,weight_method=wm,hac_lags=3,centered=centered, &
                                tol=2.0e-9_dp,groups=group,cluster_correction=correct,jacobian=normal_jac)
            else
                fit=gmm_cue_fit(data,start,l,normal_moments,weight_method=wm,hac_lags=3,centered=centered, &
                                tol=2.0e-9_dp,groups=group,cluster_correction=correct)
            end if
        else
            if (mode==1) then
                fit=gmm_fit(data,start,l,normal_moments,nstep=steps,weight_method=wm,hac_lags=3,centered=centered, &
                            weight_matrix=w0,tol=2.0e-9_dp,groups=group,cluster_correction=correct,jacobian=normal_jac)
            else
                fit=gmm_fit(data,start,l,normal_moments,nstep=steps,weight_method=wm,hac_lags=3,centered=centered, &
                            weight_matrix=w0,tol=2.0e-9_dp,groups=group,cluster_correction=correct)
            end if
        end if
        if (mode==1) then
            call gmm_cue_criterion(data,start,l,normal_moments,gotq,got,stat,weight_method=wm,hac_lags=3, &
                                   centered=centered,groups=group,cluster_correction=correct,jacobian=normal_jac)
        else
            call gmm_cue_criterion(data,start,l,normal_moments,gotq,got,stat,weight_method=wm,hac_lags=3, &
                                   centered=centered,groups=group,cluster_correction=correct)
        end if
    end subroutine run_case

    subroutine normal_moments(beta,x,m)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: m(:,:)
        real(dp) :: z(size(x,1)),v
        z=x(:,1)-beta(1)
        v=exp(beta(2))
        m(:,1)=z
        m(:,2)=z*z-v
        if (size(m,2)>=3) m(:,3)=z**3
        if (size(m,2)>=4) m(:,4)=(z**4-3.0_dp*v*v)/4.0_dp
    end subroutine normal_moments

    subroutine normal_jac(beta,x,jac)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: jac(:,:,:)
        real(dp) :: z(size(x,1)),v
        z=x(:,1)-beta(1)
        v=exp(beta(2))
        jac=0.0_dp
        jac(:,1,1)=-1.0_dp
        jac(:,2,1)=-2.0_dp*z
        jac(:,2,2)=-v
        if (size(jac,2)>=3) jac(:,3,1)=-3.0_dp*z*z
        if (size(jac,2)>=4) then
            jac(:,4,1)=-z**3
            jac(:,4,2)=-1.5_dp*v*v
        end if
    end subroutine normal_jac

    subroutine bad_moments(beta,x,m)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: m(:,:)
        m=ieee_value(0.0_dp,ieee_quiet_nan)
    end subroutine bad_moments

    subroutine bad_jac(beta,x,j)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: j(:,:,:)
        j=0.0_dp
    end subroutine bad_jac

    subroutine duplicate_moments(beta,x,m)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: m(:,:)
        call normal_moments(beta,x,m)
        m(:,3)=m(:,1)
        m(:,4)=m(:,2)
    end subroutine duplicate_moments

    integer function count_unique(x) result(k)
        integer, intent(in) :: x(:)
        integer :: j
        k=0
        do j=1,size(x)
            if (.not.any(x(:j-1)==x(j))) k=k+1
        end do
    end function count_unique

    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err)
        if (.not.all(ieee_is_finite(actual)).or.err>4.0e-7_dp) then
            print *, 'case, mode, item, scaled error:',icase,mode,label,err
            print *, 'actual  ',actual
            print *, 'expected',expected
            error stop 'generic GMM reference mismatch'
        end if
    end subroutine check
end program test_general_gmm
