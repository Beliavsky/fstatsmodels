program test_phreg_diagnostics
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : phreg_diagnostics, phreg_diagnostic_results, phreg_fit, phreg_results
    implicit none
    integer :: u, ncases, ic, checks=0
    real(dp) :: maxerr=0.0_dp
    character(len=1024) :: path
    path='test/fixtures/phreg_diagnostics_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    do ic=1,ncases
        call check_case(u,ic)
    end do
    close(u)
    call error_checks()
    print '(a,i0,a,i0,a,es12.4)', 'test_phreg_diagnostics: PASS ',ncases,' cases, ',checks, &
        ' scalar comparisons; maximum scaled error ',maxerr
contains
    subroutine check_case(u,ic)
        integer, intent(in) :: u
        integer, intent(in) :: ic
        integer :: n,k,m,ng,ief,i,j,mode
        integer, allocatable :: event(:),strata(:),groups(:),mask(:),labels(:),evstr(:),reverse(:)
        real(dp), allocatable :: time(:),entry(:),offset(:),x(:,:),beta(:),times(:),means(:,:),grad(:),info(:,:)
        real(dp), allocatable :: mart(:),sch(:,:),score(:,:),cs(:,:),robust(:,:),naive(:,:),fitted(:),fitrob(:,:),fitnaive(:,:)
        type(phreg_diagnostic_results) :: d,again
        type(phreg_results) :: fit,ordinary
        character(len=8) :: ties
        read(u,*) n,k,m,ng,ief
        ties='breslow'
        if (ief==1) ties='efron'
        allocate(time(n),event(n),entry(n),strata(n),offset(n),groups(n),x(n,k),beta(k),mask(n),labels(ng))
        allocate(times(m),evstr(m),means(m,k),grad(k),info(k,k),mart(n),sch(n,k),score(n,k),cs(ng,k), &
            robust(k,k),naive(k,k),fitted(k),fitrob(k,k),fitnaive(k,k))
        do i=1,n
            read(u,*) time(i),event(i),entry(i),strata(i),offset(i),groups(i),x(i,:)
        end do
        read(u,*) beta
        read(u,*) mask
        do i=1,m
            read(u,*) evstr(i),times(i)
        end do
        call read_matrix(u,means)
        read(u,*) grad
        call read_matrix(u,info)
        read(u,*) labels
        call read_matrix(u,naive)
        do mode=0,1
            read(u,*) mart
            call read_matrix(u,sch)
            call read_matrix(u,score)
            call read_matrix(u,cs)
            call read_matrix(u,robust)
            d=phreg_diagnostics(time,event,x,beta,ties=ties,entry=entry,strata=strata,offset=offset, &
                groups=groups,statsmodels_compat=mode==1)
            if (d%status/=0) then
                print *, 'case, mode, diagnostic failure',ic,mode,d%message
                error stop 'diagnostics failed'
            end if
            if (d%nobs/=n .or. d%n_clusters/=ng) error stop 'bad diagnostic dimensions'
            if (d%statsmodels_compat .neqv. (mode==1)) error stop 'incorrect compatibility flag'
            if (any(d%informative .neqv. (mask==1))) error stop 'bad informative mask'
            if (any(d%event_strata/=evstr) .or. any(d%cluster_labels/=labels)) error stop 'bad labels'
            call vector('event times',d%event_times,times)
            call matrix('risk averages',d%weighted_covariate_averages,means)
            call vector('model score',d%model_score,grad)
            call matrix('information',d%information,info)
            call matrix('naive covariance',d%naive_covariance,naive)
            call vector('martingale',d%martingale_residuals,mart)
            call matrix('schoenfeld',d%schoenfeld_residuals,sch)
            call matrix('score residuals',d%score_residuals,score)
            call matrix('cluster scores',d%cluster_scores,cs)
            call matrix('cluster covariance',d%robust_covariance,robust)
            if (mode==0) then
                call vector('score identity',sum(d%score_residuals,dim=1),d%model_score)
                call vector('Schoenfeld identity',sum(d%schoenfeld_residuals,dim=1, &
                    mask=.not.ieee_is_nan(d%schoenfeld_residuals)),d%model_score)
                call scalar('martingale sum',sum(d%martingale_residuals),0.0_dp)
                call vector('cluster sum',sum(d%cluster_scores,dim=1),d%model_score)
                if (ic==48 .or. ic==1) then
                    reverse=[(n+1-i,i=1,n)]
                    again=phreg_diagnostics(time(reverse),event(reverse),x(reverse,:),beta,ties=ties, &
                        entry=entry(reverse),strata=4-strata(reverse),offset=offset(reverse)+50.0_dp, &
                        groups=13-groups(reverse))
                    if (again%status/=0) error stop 'permutation diagnostic failed'
                    call matrix('permuted scores',again%score_residuals(reverse,:),d%score_residuals)
                    call vector('permuted martingale',again%martingale_residuals(reverse),d%martingale_residuals)
                    call matrix('permuted Schoenfeld',again%schoenfeld_residuals(reverse,:),d%schoenfeld_residuals)
                    call matrix('permuted covariance',again%robust_covariance,d%robust_covariance)
                end if
            end if
        end do
        read(u,*) fitted
        call read_matrix(u,fitrob)
        call read_matrix(u,fitnaive)
        fit=phreg_fit(time,event,x,ties=ties,entry=entry,strata=strata,offset=offset,groups=groups)
        ordinary=phreg_fit(time,event,x,ties=ties,entry=entry,strata=strata,offset=offset)
        if (fit%status/=0 .or. ordinary%status/=0) then
            print *, ic,fit%message,ordinary%message
            error stop 'cluster Cox fit failed'
        end if
        if (fit%cov_type/='cluster' .or. fit%n_clusters/=ng) error stop 'wrong clustered fit metadata'
        if (ordinary%cov_type/='nonrobust' .or. allocated(ordinary%naive_cov_params)) error stop 'ordinary fit changed'
        call vector('fit params',fit%params,fitted)
        call vector('fit params invariant',fit%params,ordinary%params)
        call matrix('fit robust covariance',fit%cov_params,fitrob)
        call matrix('fit naive covariance',fit%naive_cov_params,fitnaive)
        call matrix('ordinary covariance',ordinary%cov_params,fitnaive)
        call vector('fit bse',fit%bse,sqrt([(fitrob(j,j),j=1,k)]))
        call vector('fit z',fit%zvalues,fitted/sqrt([(fitrob(j,j),j=1,k)]))
        call vector('fit p',fit%pvalues,erfc(abs(fitted/sqrt([(fitrob(j,j),j=1,k)]))/sqrt(2.0_dp)))
        call vector('fit hazard',fit%baseline_cumulative_hazard,ordinary%baseline_cumulative_hazard)
        call scalar('fit likelihood',fit%llf,ordinary%llf)
    end subroutine check_case

    subroutine error_checks()
        real(dp) :: t(8),x(8,2),b(2),nan
        integer :: ev(8),g(8),i
        type(phreg_diagnostic_results) :: d
        type(phreg_results) :: fit
        t=[(real(i,dp),i=1,8)]
        x(:,1)=[0.1_dp,1.2_dp,-0.3_dp,0.4_dp,0.5_dp,-1.6_dp,0.7_dp,0.8_dp]
        x(:,2)=[1.0_dp,0.5_dp,-0.5_dp,-0.2_dp,0.1_dp,0.2_dp,1.2_dp,-0.8_dp]
        b=[0.3_dp,0.7_dp]
        ev=[1,0,1,1,0,1,0,1]
        g=[1,1,1,2,2,2,2,2]
        d=phreg_diagnostics(t,ev,x,b)
        if (d%status/=0 .or. allocated(d%robust_covariance)) error stop 'ungrouped diagnostic failed'
        call vector('no groups score identity',sum(d%score_residuals,dim=1),d%model_score)
        d=phreg_diagnostics(t,ev,x,b,groups=g)
        if (d%status/=0) error stop 'two clusters failed'
        ! Rank deficient meat is valid; it is not inverted.
        d=phreg_diagnostics(t,ev,x,b,groups=1+0*g)
        if (d%status/=2) error stop 'one cluster accepted'
        d=phreg_diagnostics(t,ev,x,b,groups=g(:7))
        if (d%status/=1) error stop 'bad groups accepted'
        d=phreg_diagnostics(t,ev,x,b,entry=t)
        if (d%status/=1) error stop 'bad entry accepted'
        d=phreg_diagnostics(t,0*ev,x,b)
        if (d%status/=1) error stop 'no events accepted'
        d=phreg_diagnostics(t,ev,x,b,ties='invalid')
        if (d%status/=1) error stop 'bad tie method accepted'
        d=phreg_diagnostics(t,ev,x,b(:1))
        if (d%status/=1) error stop 'bad params accepted'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        d=phreg_diagnostics(t,ev,x,[nan,b(2)])
        if (d%status/=1) error stop 'nonfinite params accepted'
        d=phreg_diagnostics(t,ev,x,b,offset=[nan,t(:7)])
        if (d%status/=1) error stop 'nonfinite offset accepted'
        d=phreg_diagnostics(t,ev,x,b,strata=g(:7))
        if (d%status/=1) error stop 'bad strata accepted'
        fit=phreg_fit(t,ev,x,groups=g(:7))
        if (fit%status==0) error stop 'fit accepted bad groups'
        x(:,2)=x(:,1)
        d=phreg_diagnostics(t,ev,x,b,groups=g)
        if (d%status/=2) error stop 'singular information accepted'
        d=phreg_diagnostics(t,ev,x,b)
        if (d%status/=0) error stop 'residuals need not require full rank'
    end subroutine error_checks

    subroutine read_matrix(u,a)
        integer, intent(in) :: u
        real(dp), intent(out) :: a(:,:)
        integer :: i
        do i=1,size(a,1)
            read(u,*) a(i,:)
        end do
    end subroutine read_matrix

    subroutine scalar(label,a,b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp) :: err
        checks=checks+1
        if (ieee_is_nan(b)) then
            if (.not.ieee_is_nan(a)) then
                print *, 'case ',ic, label,a,b
                error stop 'NaN mask mismatch'
            end if
            return
        end if
        if (.not.ieee_is_finite(a)) error stop 'nonfinite result'
        err=abs(a-b)/(1.0_dp+abs(b))
        maxerr=max(err,maxerr)
        if (err>5.0e-8_dp) then
            print *, 'case ',ic,label,a,b,err
            error stop 'reference mismatch'
        end if
    end subroutine scalar

    subroutine vector(label,a,b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        integer :: i
        if (size(a)/=size(b)) error stop 'vector shape mismatch'
        do i=1,size(a)
            call scalar(label,a(i),b(i))
        end do
    end subroutine vector

    subroutine matrix(label,a,b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: b(:,:)
        integer :: i
        if (any(shape(a)/=shape(b))) error stop 'matrix shape mismatch'
        do i=1,size(a,1)
            call vector(label,a(i,:),b(i,:))
        end do
    end subroutine matrix
end program test_phreg_diagnostics
