program test_ivgmm_cluster
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: iv_gmm_results, iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, &
        linear_ivgmm_cue_fit, ivgmm_cue_fit, ivgmm_cue_criterion
    implicit none
    integer, parameter :: dp=real64
    type(iv_gmm_results) :: fit,base,other
    integer :: unit,ncase,id,model,n,k,l,ng,ic,ir,i,j,stage,status,checks,ns
    integer, parameter :: stages(4)=[1,2,4,0]
    integer, allocatable :: groups(:),labels(:)
    real(dp), allocatable :: y(:),x(:,:),z(:,:),start(:),trial(:),g0(:),grad(:),b(:),cov(:,:),g(:),w(:,:),s(:,:),fitted(:)
    real(dp) :: f0,obj,js,p,fac,maxerr
    logical :: centered,corrected
    character(len=512) :: path
    path='test/fixtures/ivgmm_cluster_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncase
    checks=0
    maxerr=0.0_dp
    do id=1,ncase
        read(unit,*) model,n,k,l,ng,ic,ir
        centered=ic==1
        corrected=ir==1
        allocate(groups(n),y(n),x(n,k),z(n,l),start(k),trial(k),g0(k),grad(k),b(k),cov(k,k),g(l),w(l,l),s(l,l),fitted(n))
        do i=1,n
            read(unit,*) groups(i),y(i),x(i,:),z(i,:)
        end do
        read(unit,*) start
        read(unit,*) trial
        read(unit,*) f0
        read(unit,*) g0
        if (model==1) then
            call ivgmm_cue_criterion(y,x,z,trial,obj,grad,status,weight_method='cluster',centered=centered, &
                groups=groups,cluster_correction=corrected)
        else
            call ivgmm_cue_criterion(y,x,z,trial,obj,grad,status,weight_method='cluster',centered=centered, &
                predictor=exp_prediction,groups=groups,cluster_correction=corrected)
        end if
        if (status/=0) error stop 'Cluster criterion failed'
        call check([obj],[f0],2.0e-12_dp,'criterion')
        call check(grad,g0,2.0e-8_dp,'criterion derivative')
        do stage=1,4+merge(1,0,model==1)
            ns=-1
            if (stage<=4) ns=stages(stage)
            if (stage==5) then
                fit=iv2sls_fit(y,x,z,cov_type='cluster',groups=groups,cluster_correction=corrected)
            else if (ns==0) then
                if (model==1) then
                    fit=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',centered=centered, &
                        groups=groups,cluster_correction=corrected,tol=1.0e-9_dp)
                else
                    fit=ivgmm_cue_fit(y,x,z,start,exp_prediction,weight_method='cluster',centered=centered, &
                        groups=groups,cluster_correction=corrected,tol=1.0e-9_dp)
                end if
            else if (model==1) then
                fit=linear_ivgmm_fit(y,x,z,nstep=ns,weight_method='cluster',centered=centered, &
                    groups=groups,cluster_correction=corrected,tol=1.0e-10_dp)
            else
                fit=ivgmm_fit(y,x,z,start,exp_prediction,nstep=ns,weight_method='cluster',centered=centered, &
                    groups=groups,cluster_correction=corrected,tol=1.0e-10_dp)
            end if
            if (fit%status/=0.or..not.fit%converged) then
                print *, 'Case',id,'stage',stage,trim(fit%message),fit%cue_grad_norm
                error stop 'Cluster GMM fit failed'
            end if
            read(unit,*) b
            do i=1,k
                read(unit,*) cov(i,:)
            end do
            read(unit,*) g
            do i=1,l
                read(unit,*) w(i,:)
            end do
            do i=1,l
                read(unit,*) s(i,:)
            end do
            read(unit,*) js,p
            read(unit,*) fitted
            if (fit%n_clusters/=ng.or.(fit%cluster_corrected.neqv.corrected)) error stop 'Cluster metadata'
            if (fit%weight_method/='cluster') error stop 'Cluster method metadata'
            if (fit%j_test_valid.neqv.(l>k.and.ns/=1.and.ns>=0)) error stop 'Cluster J test validity'
            if (fit%continuously_updated.neqv.(ns==0)) error stop 'Cluster CUE metadata'
            call check(fit%params,b,3.0e-7_dp,'coefficients')
            call check(fit%moments,g,3.0e-7_dp,'moments')
            call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),3.0e-7_dp,'covariance')
            call check(reshape(fit%weight_matrix,[l*l]),reshape(w,[l*l]),3.0e-6_dp,'weight')
            call check(reshape(fit%moment_cov,[l*l]),reshape(s,[l*l]),3.0e-7_dp,'moment covariance')
            call check([fit%objective,fit%j_stat,fit%j_pvalue],[js,js,p],3.0e-7_dp,'J statistic')
            call check(fit%fittedvalues,fitted,3.0e-7_dp,'fitted values')
            call check(fit%bse,[(sqrt(cov(j,j)),j=1,k)],3.0e-7_dp,'standard errors')
            if (ns==0) then
                call check(fit%cue_gradient,0.0_dp*b,3.0e-8_dp,'final CUE score')
                if (fit%cue_grad_norm>1.0e-9_dp) error stop 'CUE tolerance'
            end if
            checks=checks+1
        end do
        if (id==1) then
            base=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups,tol=1.0e-9_dp)
            labels=-groups*13+127
            other=linear_ivgmm_cue_fit(y(n:1:-1),x(n:1:-1,:),z(n:1:-1,:),weight_method='cluster', &
                groups=labels(n:1:-1),tol=1.0e-9_dp)
            if (base%status/=0.or.other%status/=0) error stop 'Relabel and permutation fits'
            call check(other%params,base%params,2.0e-8_dp,'permutation and relabeling')
            call check([other%objective],[base%objective],2.0e-8_dp,'permutation objective')
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups,cluster_correction=.true.,tol=1.0e-9_dp)
            if (other%status/=0) error stop 'Corrected CUE fit'
            fac=real(ng,dp)/real(ng-1,dp)*real(n-1,dp)/real(n-k,dp)
            call check(other%params,base%params,2.0e-8_dp,'CR1 coefficient invariance')
            call check(reshape(other%cov_params,[k*k]),reshape(base%cov_params,[k*k])*fac,2.0e-8_dp,'CR1 covariance')
            call check([other%objective*fac],[base%objective],2.0e-8_dp,'CR1 objective')
            ! Arbitrary full-rank instrument basis.
            z(:,2)=z(:,2)+0.33_dp*z(:,1)
            z(:,3)=2.5_dp*z(:,3)
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups,tol=1.0e-9_dp)
            if (other%status/=0) error stop 'Instrument transformation fit'
            call check(other%params,base%params,2.0e-8_dp,'instrument transformation')
            call check([other%objective],[base%objective],2.0e-8_dp,'instrument-invariant objective')
            other=linear_ivgmm_fit(y,x,z,weight_method='cluster')
            if (other%status/=1) error stop 'Missing groups accepted'
            other=iv2sls_fit(y,x,z,cov_type='cluster',groups=groups(1:n-1))
            if (other%status/=1) error stop 'Wrong number of groups accepted'
            other=linear_ivgmm_fit(y,x,z,groups=groups)
            if (other%status/=1) error stop 'Groups silently ignored'
            other=linear_ivgmm_fit(y,x,z,cluster_correction=.true.)
            if (other%status/=1) error stop 'Correction silently ignored'
            labels=huge(1)
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=labels)
            if (other%status/=1) error stop 'Single cluster accepted'
            labels(1:n/2)=-huge(1)
            other=linear_ivgmm_fit(y,x,z,weight_method='cluster',groups=labels,nstep=1)
            if (other%status/=0.or.other%n_clusters/=2) error stop 'One-step with singular cluster meat'
            other=linear_ivgmm_fit(y,x,z,weight_method='cluster',groups=labels)
            if (other%status/=2) error stop 'Rank-deficient weighting accepted'
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=labels)
            if (other%status/=2) error stop 'Rank-deficient CUE accepted'
            call ivgmm_cue_criterion(y,x,z,trial,obj,grad,status,weight_method='cluster',groups=labels)
            if (status/=2) error stop 'Rank-deficient criterion accepted'
            labels=[(i,i=1,n)]
            base=linear_ivgmm_fit(y,x,z,weight_method='HC0')
            other=linear_ivgmm_fit(y,x,z,weight_method='cluster',groups=labels)
            call equivalent(base,other,k,'singleton HC0')
            base=linear_ivgmm_fit(y,x,z,weight_method='HC1')
            other=linear_ivgmm_fit(y,x,z,weight_method='cluster',groups=labels,cluster_correction=.true.)
            call equivalent(base,other,k,'singleton HC1')
            labels=mod([(i,i=1,n)],l)
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=labels,centered=.true.)
            if (other%status/=2) error stop 'Centered rank bound ignored'
            other=linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups,start_params=trial, &
                max_iter=1,tol=1.0e-14_dp)
            if (other%status/=3.or.other%j_test_valid) error stop 'CUE limit did not suppress J inference'
            deallocate(labels)
        end if
        deallocate(groups,y,x,z,start,trial,g0,grad,b,cov,g,w,s,fitted)
    end do
    close(unit)
    print '(a,i0,a,es12.4)', 'PASS: clustered IV/GMM reference fits = ',checks,', maximum scaled error = ',maxerr
contains
    subroutine exp_prediction(beta,xx,predicted)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xx(:,:)
        real(dp), intent(out) :: predicted(:)
        predicted=exp(matmul(xx,beta))
    end subroutine exp_prediction

    subroutine check(actual,expected,tolerance,message)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tolerance
        character(len=*), intent(in) :: message
        real(dp) :: err
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        maxerr=max(maxerr,err)
        if (.not.(err<=tolerance)) then
            print *, 'Case',id,'stage',stage,trim(message),err,tolerance
            print *, actual
            print *, expected
            error stop 'Reference mismatch'
        end if
    end subroutine check

    subroutine equivalent(a,b,k,message)
        type(iv_gmm_results), intent(in) :: a
        type(iv_gmm_results), intent(in) :: b
        integer, intent(in) :: k
        character(len=*), intent(in) :: message
        if (a%status/=0.or.b%status/=0) error stop 'Singleton equivalence fit failed'
        call check(a%params,b%params,1.0e-10_dp,message)
        call check(reshape(a%cov_params,[k*k]),reshape(b%cov_params,[k*k]),1.0e-10_dp,message)
        call check([a%objective],[b%objective],1.0e-10_dp,message)
    end subroutine equivalent
end program test_ivgmm_cluster
