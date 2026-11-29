program test_count_specification
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: test_chisquare_prob, test_poisson_dispersion_generic, &
        count_probability_test_result, poisson_variance_test_result
    implicit none
    type(count_probability_test_result) :: fit,gof1,gof2
    type(poisson_variance_test_result) :: var,base,other
    real(dp), allocatable :: y(:),mu(:),score(:,:),probs(:,:),z(:,:),c(:,:),ref(:),tmp(:,:)
    real(dp) :: vref(7),maxerr
    integer :: unit,n,k,m,ncases,ic,i,mode,poisson,nb,checks,nvar,ngof
    logical, parameter :: ctl(10)=[.false.,.false.,.false.,.false.,.true.,.true.,.true.,.true.,.false.,.true.]
    logical, parameter :: sc(10)=[.false.,.false.,.true.,.true.,.false.,.false.,.true.,.true.,.false.,.true.]
    logical, parameter :: ey(10)=[.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.true.]
    logical, parameter :: ft(10)=[.false.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.,.false.]
    character(len=12), parameter :: cov(10)=[character(len=12):: &
        'HC3','HC0','HC3','nonrobust','HC0','HC1','HC2','HC3','HC3','nonrobust']
    character(len=512) :: path
    path='test/fixtures/count_specification_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ncases
    maxerr=0.0_dp; checks=0; nvar=0; ngof=0
    do ic=1,ncases
        read(unit,*) n,k,m,poisson
        allocate(y(n),mu(n),score(n,k),probs(n,m),z(n,2),c(n,2))
        do i=1,n
            read(unit,*) y(i),mu(i),score(i,:),probs(i,:),z(i,:),c(i,:)
        end do
        do mode=1,4
            select case(mode)
            case(1)
                fit=test_chisquare_prob(y,probs,score)
                nb=m
            case(2)
                fit=test_chisquare_prob(y,probs,score,bin_edges=[0,1,3,m])
                nb=3
            case(3)
                fit=test_chisquare_prob(y,probs,score,bin_edges=[0,1,3,m],include_tail=.true.)
                nb=4
            case(4)
                fit=test_chisquare_prob(y,probs,score,include_tail=.true.)
                nb=m+1
            end select
            allocate(ref(6+2*nb))
            read(unit,*) ref
            call check_gof(fit,ref,nb)
            ngof=ngof+1
            deallocate(ref)
        end do
        if (poisson==1) then
            do mode=1,10
                read(unit,*) vref
                if (ctl(mode).and.sc(mode)) then
                    var=test_poisson_dispersion_generic(y,mu,z,exog_new_control=c,score_obs=score, &
                        use_endog=ey(mode),cov_type=trim(cov(mode)),use_t=ft(mode))
                else if (ctl(mode)) then
                    var=test_poisson_dispersion_generic(y,mu,z,exog_new_control=c, &
                        use_endog=ey(mode),cov_type=trim(cov(mode)),use_t=ft(mode))
                else if (sc(mode)) then
                    var=test_poisson_dispersion_generic(y,mu,z,score_obs=score, &
                        use_endog=ey(mode),cov_type=trim(cov(mode)),use_t=ft(mode))
                else
                    var=test_poisson_dispersion_generic(y,mu,z, &
                        use_endog=ey(mode),cov_type=trim(cov(mode)),use_t=ft(mode),wald=mode==9)
                end if
                call check_var(var,vref)
                if (var%use_wald.neqv.(ctl(mode).or.sc(mode).or.mode==9)) error stop 'Wald selection'
                if (var%use_f.neqv.(ft(mode).and.var%use_wald)) error stop 'F selection'
                nvar=nvar+1
            end do
        end if
        if (ic==1) then
            ! Invariance to extreme column scaling, redundancy, and row order.
            gof1=test_chisquare_prob(y,probs,score,include_tail=.true.)
            allocate(tmp(n,k+1))
            tmp(:,:k)=score
            tmp(:,1)=tmp(:,1)*1.0e150_dp
            tmp(:,2)=tmp(:,2)*1.0e-150_dp
            tmp(:,k+1)=score(:,1)
            gof2=test_chisquare_prob(y(n:1:-1),probs(n:1:-1,:),tmp(n:1:-1,:),include_tail=.true.)
            if (gof2%status/=0.or.gof2%df/=gof1%df.or.gof2%rank_score/=gof1%rank_score) &
                error stop 'Redundant score rank'
            call compare(gof2%statistic,gof1%statistic,'score invariance')
            call compare(gof2%pvalue,gof1%pvalue,'score invariance pvalue')
            deallocate(tmp)
            base=test_poisson_dispersion_generic(y,mu,z,c,score,cov_type='HC3')
            allocate(tmp(n,3))
            tmp(:,1)=z(:,1)*1.0e150_dp
            tmp(:,2)=z(:,2)*1.0e-150_dp
            tmp(:,3)=z(:,2)
            other=test_poisson_dispersion_generic(y(n:1:-1),mu(n:1:-1),tmp(n:1:-1,:), &
                c(n:1:-1,:),score(n:1:-1,:),cov_type='HC3')
            if (base%status/=0.or.other%status/=0.or.base%df/=other%df) error stop 'Redundant test rank'
            call compare(other%statistic,base%statistic,'variance invariance')
            call compare(other%pvalue,base%pvalue,'variance invariance pvalue')
            tmp(:,1)=z(:,1); tmp(:,2)=z(:,2); tmp(:,3)=c(:,1)
            other=test_poisson_dispersion_generic(y,mu,tmp,c,score,cov_type='HC3')
            if (other%status/=0.or.other%df/=base%df) error stop 'Control confounding rank'
            call compare(other%statistic,base%statistic,'control confounding invariance')
            deallocate(tmp)
            other=test_poisson_dispersion_generic(y,mu,c,c)
            if (other%status==0) error stop 'Fully confounded design not rejected'
            fit=test_chisquare_prob(y,probs,score,bin_edges=[0,3,2,m])
            if (fit%status==0) error stop 'Unsorted edges not rejected'
            fit=test_chisquare_prob(y,probs*2.0_dp,score)
            if (fit%status==0) error stop 'Invalid probability not rejected'
            other=test_poisson_dispersion_generic(y,mu,z,c,cov_type='unknown')
            if (other%status==0) error stop 'Unknown covariance not rejected'
        end if
        deallocate(y,mu,score,probs,z,c)
    end do
    close(unit)
    ! Known Bernoulli probabilities, no fitted parameters. Complement covers y=1.
    allocate(y(6),probs(6,1))
    y=[0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]; probs=0.5_dp
    fit=test_chisquare_prob(y,probs,include_tail=.true.)
    if (fit%status/=0.or.fit%df/=1.or.fit%rank_score/=0) error stop 'Known probabilities'
    call compare(fit%statistic,2.0_dp/3.0_dp,'known probability analytic statistic')
    call compare(fit%observed(2),2.0_dp,'known complement count')
    fit=test_chisquare_prob(y,probs,score_obs=reshape(0.5_dp-y,[6,1]),include_tail=.true.)
    if (fit%status==0.or.fit%df/=0) error stop 'Unidentifiable probability contrast'
    deallocate(y,probs)
    ! Large n stress: no dense n-by-n matrix or tall SVD required.
    n=30000
    allocate(y(n),mu(n),z(n,2),c(n,1),probs(n,2),score(n,2))
    do i=1,n
        mu(i)=1.0_dp+0.1_dp*real(mod(i,13),dp)
        y(i)=real(mod(i,5),dp)
        z(i,:)=[1.0_dp,mu(i)]
        c(i,1)=sin(real(i,dp))
    end do
    probs(:,1)=exp(-mu); probs(:,2)=mu*probs(:,1)
    score(:,1)=y-mu; score(:,2)=score(:,1)*mu
    fit=test_chisquare_prob(y,probs,score,include_tail=.true.)
    var=test_poisson_dispersion_generic(y,mu,z,c,score,cov_type='HC3')
    if (fit%status/=0.or.var%status/=0) error stop 'Large-n stress failure'
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',ngof,' probability tests, ',nvar, &
        ' variance tests, ',checks,' comparisons; maximum scaled error ',maxerr
contains
    subroutine compare(a,b,what)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        character(len=*), intent(in) :: what
        real(dp) :: err
        err=abs(a-b)/max(1.0_dp,abs(b))
        if (.not.(err<=2.0e-8_dp)) then
            print *, 'Case/mode ',ic,mode,' ',what,a,b,err
            error stop 'Reference mismatch'
        end if
        maxerr=max(maxerr,err)
        checks=checks+1
    end subroutine
    subroutine check_gof(r,expected,bins)
        type(count_probability_test_result), intent(in) :: r
        real(dp), intent(in) :: expected(:)
        integer, intent(in) :: bins
        integer :: j
        if (r%status/=0) then
            print *,ic,mode,r%message
            error stop 'Probability test failed'
        end if
        call compare(r%statistic,expected(1),'probability statistic')
        call compare(r%pvalue,expected(2),'probability pvalue')
        call compare(real(r%df,dp),expected(3),'probability df')
        call compare(real(r%rank_score,dp),expected(4),'score rank')
        call compare(real(r%rank_aux,dp),expected(5),'auxiliary rank')
        call compare(r%score_statistic,expected(6),'score statistic')
        do j=1,bins
            call compare(r%observed(j),expected(6+j),'observed bin count')
            call compare(r%expected(j),expected(6+bins+j),'expected bin count')
            call compare(sum(r%diff1(:,j)),r%observed(j)-r%expected(j),'bin residual sum')
        end do
    end subroutine
    subroutine check_var(r,expected)
        type(poisson_variance_test_result), intent(in) :: r
        real(dp), intent(in) :: expected(:)
        if (r%status/=0) then
            print *,ic,mode,r%message
            error stop 'Variance test failed'
        end if
        call compare(r%statistic,expected(1),'variance statistic')
        call compare(r%pvalue,expected(2),'variance pvalue')
        call compare(real(r%df,dp),expected(3),'variance df')
        call compare(real(r%rank_aux,dp),expected(4),'variance rank')
        call compare(real(r%rank_control,dp),expected(5),'control rank')
        call compare(real(r%df_denom,dp),expected(6),'residual df')
        call compare(r%ssr,expected(7),'SSR')
    end subroutine
end program
