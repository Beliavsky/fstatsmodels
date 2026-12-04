program test_mddm_rank
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_martingale_difference, only : mddm_select_rank, mddm_rank_selection, &
        lagged_mddm_rank_fit, mddm_rank_results, lagged_mddm_fit, lagged_mddm_results, &
        mdd_success, mdd_invalid, mdd_budget
    implicit none
    integer, parameter :: dp=real64
    type(mddm_rank_selection) :: s
    type(mddm_rank_results) :: f, g
    type(lagged_mddm_results) :: baseline
    real(dp), allocatable :: a(:), rel(:), q(:), y(:,:), centered(:,:), loadings(:,:), scores(:,:)
    integer, allocatable :: eligible(:), draws(:), counts(:)
    real(dp) :: tol, ridge, err, nan
    integer :: cases, series, io, c, p, lim, rank, num, n, k, joint_flag, default_flag, nb, block, seed, &
        choose_flag, ex, mode, selected, checks, j, nboot_total, changed
    character(len=11) :: method
    character(len=1024) :: filename
    filename='test/fixtures/mddm_rank_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=io,file=trim(filename),status='old',action='read')
    read(io,*) cases,series
    checks=0
    err=0.0_dp
    do c=1,cases
        read(io,*) p,lim,ridge,tol,rank,num
        allocate(a(p),rel(p),q(p-1),eligible(p-1))
        read(io,*) a
        read(io,*) rel
        if(p>1) then
            read(io,*) q
            read(io,*) eligible
        end if
        method='ratio'
        if(ridge>0.0_dp) method='regularized'
        s=mddm_select_rank(a,max_rank=lim,method=method,ridge=ridge,rtol=tol)
        call require(s%status==mdd_success,'spectrum status')
        call require(s%rank==rank.and.s%numerical_rank==num,'rank and numerical rank')
        call require(s%max_rank==lim.and.s%dimension==p.and.s%method==method,'selection metadata')
        call near(s%ridge,ridge,1.0_dp,'ridge')
        call near(s%rtol,tol,1.0_dp,'rtol')
        call check_spectrum(s,rel,q,eligible)
        deallocate(a,rel,q,eligible)
    end do
    nboot_total=0
    changed=0
    do c=cases+1,cases+series
        read(io,*) n,p,k,joint_flag,lim,ridge,default_flag,nb,block,seed,choose_flag,ex,rank,mode
        allocate(y(n,p),rel(p),q(p-1),eligible(p-1),draws(nb),counts(0:p))
        read(io,*) y
        read(io,*) rel
        if (p>1) then
            read(io,*) q
            read(io,*) eligible
        end if
        if (nb>0) read(io,*) draws
        read(io,*) counts
        method='ratio'
        if(ridge>0.0_dp) method='regularized'
        if(nb>0) then
            if(default_flag==1) then
                f=lagged_mddm_rank_fit(scale(y,ex),k,max_rank=lim,method=method,joint=joint_flag==1, &
                    nboot=nb,block_length=block,seed=seed,bootstrap_select=choose_flag==1)
            else
                f=lagged_mddm_rank_fit(scale(y,ex),k,max_rank=lim,method=method,ridge=ridge,joint=joint_flag==1, &
                    nboot=nb,block_length=block,seed=seed,bootstrap_select=choose_flag==1)
            end if
        else if(default_flag==1) then
            f=lagged_mddm_rank_fit(scale(y,ex),k,max_rank=lim,method=method,joint=joint_flag==1)
        else
            f=lagged_mddm_rank_fit(scale(y,ex),k,max_rank=lim,method=method,ridge=ridge,joint=joint_flag==1)
        end if
        call require(f%status==mdd_success.and.f%fit%status==mdd_success,'fit status')
        call require(f%point_rank==rank.and.f%selection%rank==rank,'point rank')
        call near(f%selection%ridge,ridge,1.0_dp,'fit ridge')
        call check_spectrum(f%selection,rel,q,eligible)
        selected=rank
        if(choose_flag==1) selected=mode
        if(selected/=rank) changed=changed+1
        call require(f%selected_rank==selected.and.f%fit%n_components==selected,'selected rank')
        call require(f%fit%joint.eqv.(joint_flag==1),'joint flag')
        call require(f%bootstrap_mode==mode.and.f%completed_bootstrap==nb,'bootstrap summary')
        if(nb>0) then
            call require(f%block_length==block.and.f%seed==seed,'bootstrap controls')
            call require(lbound(f%bootstrap_counts,1)==0.and.lbound(f%bootstrap_frequency,1)==0,'rank zero bounds')
            do j=1,nb
                call require(f%bootstrap_ranks(j)==draws(j),'bootstrap draw')
            end do
            call require(all(f%bootstrap_counts==counts),'bootstrap counts')
            call near(maxval(abs(f%bootstrap_frequency-real(counts,dp)/real(nb,dp))),0.0_dp,1.0_dp,'frequencies')
            call near(sum(f%bootstrap_frequency),1.0_dp,1.0_dp,'frequencies sum')
            nboot_total=nboot_total+nb
        else
            call require(.not.allocated(f%bootstrap_ranks),'no draws by default')
        end if
        call require(all(shape(f%fit%scores)==[n,selected]).and. &
            all(shape(f%fit%remainder_scores)==[n,p-selected]),'score shapes')
        baseline=lagged_mddm_fit(scale(y,ex),k,n_components=p,joint=joint_flag==1)
        call near(maxval(abs(f%fit%scaled_matrix-baseline%scaled_matrix)),0.0_dp, &
            max(1.0_dp,maxval(abs(baseline%scaled_matrix))),'same point matrix')
        allocate(loadings(p,p),scores(n,p))
        loadings(:,:selected)=f%fit%loadings
        loadings(:,selected+1:)=f%fit%remainder_loadings
        scores(:,:selected)=scale(f%fit%scores,-ex)
        scores(:,selected+1:)=scale(f%fit%remainder_scores,-ex)
        centered=y-spread(sum(y,dim=1)/real(n,dp),1,n)
        call near(maxval(abs(matmul(scores,transpose(loadings))-centered)),0.0_dp, &
            max(1.0_dp,maxval(abs(centered))),'full reconstruction')
        if(p==1.and.nb==0) then
            g=lagged_mddm_rank_fit(scale(y(:,1),ex),k,method=method,ridge=ridge,joint=joint_flag==1)
            call require(g%status==mdd_success.and.g%selected_rank==selected,'vector overload')
        end if
        deallocate(y,rel,q,eligible,draws,counts,loadings,scores)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    s=mddm_select_rank([1.0_dp,2.0_dp]); call require(s%status==mdd_invalid,'unsorted spectrum')
    s=mddm_select_rank([1.0_dp,-0.1_dp]); call require(s%status==mdd_invalid,'negative spectrum')
    s=mddm_select_rank([nan]); call require(s%status==mdd_invalid,'NaN spectrum')
    s=mddm_select_rank([real(dp)::]); call require(s%status==mdd_invalid,'empty spectrum')
    s=mddm_select_rank([1.0_dp,0.1_dp],method='unknown'); call require(s%status==mdd_invalid,'method')
    s=mddm_select_rank([1.0_dp,0.1_dp],method='regularized',ridge=0.0_dp)
    call require(s%status==mdd_invalid,'zero ridge')
    s=mddm_select_rank([1.0_dp,0.1_dp],ridge=0.1_dp); call require(s%status==mdd_invalid,'ridge with ratio')
    s=mddm_select_rank([1.0_dp,0.1_dp],max_rank=2); call require(s%status==mdd_invalid,'invalid cap')
    s=mddm_select_rank([1.0_dp,0.1_dp],rtol=1.0_dp); call require(s%status==mdd_invalid,'invalid tolerance')
    allocate(y(20,3))
    do j=1,20
        y(j,:)=[sin(real(j,dp)),cos(real(j,dp)),real(mod(j,4),dp)]
    end do
    f=lagged_mddm_rank_fit(y,2,nboot=19,seed=2468)
    g=lagged_mddm_rank_fit(y,2,nboot=19,seed=2468)
    call require(f%status==mdd_success.and.g%status==mdd_success,'default block')
    call require(f%block_length==5.and.all(f%bootstrap_ranks==g%bootstrap_ranks),'reproducibility')
    f=lagged_mddm_rank_fit(y,2,nboot=10,block_length=2)
    call require(f%status==mdd_invalid,'block too short')
    f=lagged_mddm_rank_fit(y,2,nboot=10,block_length=20)
    call require(f%status==mdd_invalid,'block too long')
    f=lagged_mddm_rank_fit(y,2,bootstrap_select=.true.)
    call require(f%status==mdd_invalid,'mode requires draws')
    f=lagged_mddm_rank_fit(y,2,nboot=100001); call require(f%status==mdd_budget,'bootstrap count limit')
    f=lagged_mddm_rank_fit(y,2,nboot=100000); call require(f%status==mdd_budget,'bootstrap work limit')
    f=lagged_mddm_rank_fit(y,2,nboot=10,seed=0); call require(f%status==mdd_invalid,'seed')
    f=lagged_mddm_rank_fit(y,19); call require(f%status==mdd_invalid,'lag limit')
    y(2,3)=nan
    f=lagged_mddm_rank_fit(y,2); call require(f%status==mdd_invalid,'nonfinite series')
    print *, 'PASS:',cases,' spectra,',series,' series,',nboot_total,' bootstrap draws,',checks,' checks'
    print *, 'Mode changed selected rank in',changed,' cases; max scaled discrepancy=',err
contains
    subroutine require(condition,label)
        logical,intent(in)::condition
        character(len=*),intent(in)::label
        if(.not.condition) then
            print *, 'FAIL: case',c,': ',label
            error stop 1
        end if
        checks=checks+1
    end subroutine require
    subroutine near(actual,expected,magnitude,label)
        real(dp),intent(in)::actual
        real(dp),intent(in)::expected
        real(dp),intent(in)::magnitude
        character(len=*),intent(in)::label
        real(dp)::e
        e=abs(actual-expected)/magnitude
        if(.not.(e<=3.0e-8_dp)) then
            print *, actual,expected,e
            call require(.false.,label)
        end if
        err=max(err,e)
        checks=checks+1
    end subroutine near
    subroutine check_spectrum(s,relative,ratios,valid)
        type(mddm_rank_selection),intent(in)::s
        real(dp),intent(in)::relative(:)
        real(dp),intent(in)::ratios(:)
        integer,intent(in)::valid(:)
        integer::i
        call near(maxval(abs(s%relative_eigenvalues-relative)),0.0_dp,1.0_dp,'relative eigenvalues')
        call require(all(s%eligible.eqv.(valid==1)),'eligible mask')
        do i=1,size(ratios)
            if(valid(i)==1) then
                call near(s%ratios(i),ratios(i),1.0_dp,'adjacent ratio')
            else
                call require(ieee_is_nan(s%ratios(i)),'ineligible ratio is NaN')
            end if
        end do
        if(any(valid==1)) then
            call near(s%minimum_ratio,minval(ratios,mask=valid==1),1.0_dp,'minimum ratio')
        else
            call require(ieee_is_nan(s%minimum_ratio),'no eligible ratio')
        end if
    end subroutine check_spectrum
end program test_mddm_rank
