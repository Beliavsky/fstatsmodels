! SPDX-License-Identifier: MIT
program test_gof_discrete
    use, intrinsic :: iso_fortran_env, only : real64, iostat_end
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : powerdiscrepancy, power_discrepancy_result, &
        power_discrepancy_array_result, gof_binning_discrete, gof_chisquare_discrete, &
        discrete_gof_binning_result, discrete_gof_test_result
    implicit none
    integer, parameter :: dp=real64
    character(len=16384) :: line
    character(len=16) :: dist
    real(dp), allocatable :: obs(:),expct(:),obsm(:,:),expm(:,:),expsh(:)
    real(dp), allocatable :: statm(:),pvalm(:),bounds(:),expected_counts(:)
    integer, allocatable :: sample(:),expected_obs(:)
    integer :: unit,ios,k,i,j,nr,nc,along,shared,ddof,n,nsupp,nb
    integer :: nscalar,nmatrix,ndiscrete,assertions
    real(dp) :: lambd,stat,pval,p1,p2,max_difference
    type(power_discrepancy_result) :: r
    type(power_discrepancy_array_result) :: mr
    type(discrete_gof_binning_result) :: br
    type(discrete_gof_test_result) :: tr

    nscalar=0
    nmatrix=0
    ndiscrete=0
    assertions=0
    max_difference=0.0_dp
    open(newunit=unit,file='test/fixtures/gof_power_reference.dat',status='old',action='read')
    do
        read(unit,'(A)',iostat=ios) line
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Reading power-divergence reference failed'
        read(line,*) k,lambd,ddof
        allocate(obs(k),expct(k))
        read(line,*) k,lambd,ddof,obs,expct,stat,pval
        r=powerdiscrepancy(obs,expct,lambd=lambd,ddof=ddof)
        if (r%status/=0) then
            print *, 'POWER ERROR ',nscalar+1,trim(r%message)
            error stop 'Power divergence rejected valid data'
        end if
        call assert_close(r%statistic,stat,'scalar statistic')
        call assert_close(r%pvalue,pval,'scalar p-value')
        if (r%df/=k-1-ddof) error stop 'Scalar df mismatch'
        assertions=assertions+1
        nscalar=nscalar+1
        deallocate(obs,expct)
    end do
    close(unit)

    open(newunit=unit,file='test/fixtures/gof_power_matrix_reference.dat',status='old',action='read')
    do
        read(unit,'(A)',iostat=ios) line
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Reading matrix power reference failed'
        read(line,*) nr,nc,along,shared,lambd,ddof
        allocate(obsm(nr,nc),statm(size_dim(nr,nc,3-along)),pvalm(size_dim(nr,nc,3-along)))
        if (shared==1) then
            allocate(expsh(size_dim(nr,nc,along)))
            read(line,*) nr,nc,along,shared,lambd,ddof,obsm,expsh,statm,pvalm
            mr=powerdiscrepancy(obsm,expsh,axis=along,lambd=lambd,ddof=ddof)
            deallocate(expsh)
        else
            allocate(expm(nr,nc))
            read(line,*) nr,nc,along,shared,lambd,ddof,obsm,expm,statm,pvalm
            mr=powerdiscrepancy(obsm,expm,axis=along,lambd=lambd,ddof=ddof)
            deallocate(expm)
        end if
        if (mr%status/=0) then
            print *, 'MATRIX ERROR ',nmatrix+1,trim(mr%message)
            error stop 'Matrix power divergence rejected valid data'
        end if
        if (size(mr%statistic)/=size(statm) .or. any(mr%series_status/=0)) &
            error stop 'Matrix result shape/status mismatch'
        do j=1,size(statm)
            call assert_close(mr%statistic(j),statm(j),'matrix statistic')
            call assert_close(mr%pvalue(j),pvalm(j),'matrix p-value')
        end do
        nmatrix=nmatrix+1
        deallocate(obsm,statm,pvalm)
    end do
    close(unit)

    open(newunit=unit,file='test/fixtures/gof_discrete_binning_reference.dat',status='old',action='read')
    do
        read(unit,'(A)',iostat=ios) line
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Reading discrete GOF reference failed'
        read(line,*) dist,n,nsupp,nb,p1,p2
        allocate(sample(n),expected_obs(nb),expected_counts(nb),bounds(nb+1))
        read(line,*) dist,n,nsupp,nb,p1,p2,sample,expected_obs,expected_counts,bounds,stat,pval
        select case (trim(dist))
        case('poisson')
            br=gof_binning_discrete(sample,poisson_cdf,[p1],0,huge(0),nsupp)
            tr=gof_chisquare_discrete(sample,poisson_cdf,[p1],0,huge(0),nsupp=nsupp)
        case('binom')
            br=gof_binning_discrete(sample,binomial_cdf,[p1,p2],0,huge(0),nsupp)
            tr=gof_chisquare_discrete(sample,binomial_cdf,[p1,p2],0,huge(0),nsupp=nsupp)
        case('geom')
            br=gof_binning_discrete(sample,geometric_cdf,[p1],1,huge(0),nsupp)
            tr=gof_chisquare_discrete(sample,geometric_cdf,[p1],1,huge(0),nsupp=nsupp)
        case default
            error stop 'Unknown discrete reference distribution'
        end select
        if (br%status/=0 .or. tr%status/=0) then
            print *, 'DISCRETE ERROR ',ndiscrete+1,trim(br%message),' / ',trim(tr%message)
            error stop 'Binning or chi-square test rejected valid data'
        end if
        if (size(br%observed)/=nb .or. size(br%boundaries)/=nb+1) then
            print *, 'BIN COUNT ',trim(dist),ndiscrete+1,nb,size(br%observed)
            error stop 'Incorrect number of GOF bins'
        end if
        if (any(br%observed/=expected_obs)) then
            print *, 'BIN COUNTS ',ndiscrete+1,trim(dist)
            print *, 'Fortran ',br%observed
            print *, 'Python  ',expected_obs
            error stop 'GOF empirical bin counts differ'
        end if
        do i=1,nb
            call assert_close(br%expected(i),expected_counts(i),'expected bin count')
            call assert_close(br%boundaries(i),bounds(i),'histogram boundary')
        end do
        if (bounds(nb+1)==-999.0_dp) then
            if (ieee_is_finite(br%boundaries(nb+1))) error stop 'Infinite terminal edge missing'
        else
            call assert_close(br%boundaries(nb+1),bounds(nb+1),'last histogram boundary')
        end if
        call assert_close(tr%statistic,stat,'chi-square statistic')
        call assert_close(tr%pvalue,pval,'chi-square p-value')
        if (tr%df/=nb-1) error stop 'Discrete GOF df mismatch'
        if (tr%passed .neqv. (pval>tr%alpha)) error stop 'Discrete GOF decision mismatch'
        assertions=assertions+3
        ndiscrete=ndiscrete+1
        deallocate(sample,expected_obs,expected_counts,bounds)
    end do
    close(unit)
    call check_error_conditions()
    if (nscalar/=504 .or. nmatrix/=150 .or. ndiscrete/=156) then
        print *, nscalar,nmatrix,ndiscrete
        error stop 'Incomplete goodness-of-fit reference coverage'
    end if
    print '(A,I0,A,I0,A,I0)', 'Reference cases: scalar ',nscalar,', matrix ',nmatrix,', discrete ',ndiscrete
    print '(A,I0,A,ES13.5)','Assertions ',assertions,', maximum scaled difference ',max_difference
    print '(A)','GOODNESS-OF-FIT DISCRETE TESTS PASSED'
contains
    integer function size_dim(nrows,ncols,which) result(sz)
        integer, intent(in) :: nrows,ncols,which
        if (which==1) then
            sz=nrows
        else
            sz=ncols
        end if
    end function size_dim

    subroutine assert_close(actual,reference,label)
        real(dp), intent(in) :: actual,reference
        character(len=*), intent(in) :: label
        real(dp) :: delta
        if (.not.ieee_is_finite(actual) .or. .not.ieee_is_finite(reference)) then
            print *, 'Nonfinite ',label,actual,reference
            error stop 'Nonfinite reference result'
        end if
        delta=abs(actual-reference)/(1.0_dp+abs(reference))
        max_difference=max(max_difference,delta)
        assertions=assertions+1
        if (delta>5.0e-10_dp) then
            print *, label,' actual ',actual,' reference ',reference, ' scaled discrepancy ',delta
            error stop 'Python statsmodels reference discrepancy'
        end if
    end subroutine assert_close

    subroutine check_error_conditions()
        type(power_discrepancy_result) :: x
        type(discrete_gof_binning_result) :: b
        type(discrete_gof_test_result) :: t
        x=powerdiscrepancy([1.0_dp,2.0_dp],[0.0_dp,3.0_dp])
        if (x%status==0) error stop 'Zero expected frequency accepted'
        x=powerdiscrepancy([-1.0_dp,4.0_dp],[1.0_dp,2.0_dp])
        if (x%status==0) error stop 'Negative observation accepted'
        x=powerdiscrepancy([1.0_dp,2.0_dp],[1.0_dp,1.0_dp])
        if (x%status==0) error stop 'Mismatched totals accepted'
        x=powerdiscrepancy([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],ddof=1)
        if (x%status==0) error stop 'Nonpositive degrees of freedom accepted'
        x=powerdiscrepancy([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],method='unknown')
        if (x%status==0) error stop 'Invalid named exponent accepted'
        x=powerdiscrepancy([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],lambd=1.0_dp,method='pearson')
        if (x%status==0) error stop 'Ambiguous exponent accepted'
        x=powerdiscrepancy([0.0_dp,4.0_dp],[1.0_dp,3.0_dp],method='loglikeratio')
        if (x%status/=0 .or. .not.ieee_is_finite(x%statistic)) error stop 'Zero observation limit failed'
        x=powerdiscrepancy([0.0_dp,4.0_dp],[1.0_dp,3.0_dp],method='modified_loglikeratio')
        if (x%status/=0 .or. x%pvalue/=0.0_dp) error stop 'Infinite discrepancy limit failed'
        x=powerdiscrepancy([2.0_dp,4.0_dp],[3.0_dp,3.0_dp],method='pearson')
        if (x%status/=0 .or. abs(x%statistic-2.0_dp/3.0_dp)>1.0e-12_dp) &
            error stop 'Named Pearson statistic incorrect'
        x=powerdiscrepancy([2.0_dp,4.0_dp],[3.0_dp,3.0_dp],method='neyman')
        if (x%status/=0 .or. abs(x%statistic-0.75_dp)>1.0e-12_dp) &
            error stop 'Neyman statistic incorrect'
        b=gof_binning_discrete([1,2],geometric_cdf,[0.2_dp],1,huge(0),nsupp=0)
        if (b%status==0) error stop 'Zero target bins accepted'
        t=gof_chisquare_discrete([1,2],geometric_cdf,[0.2_dp],1,huge(0),alpha=1.0_dp)
        if (t%status==0) error stop 'Invalid alpha accepted'
        assertions=assertions+12
    end subroutine check_error_conditions

    function poisson_cdf(x,parameters) result(p)
        integer, intent(in) :: x              !! Integer Poisson cutoff
        real(dp), intent(in) :: parameters(:)  !! Mean in parameters(1)
        real(dp) :: p,term,mu
        integer :: z
        mu=parameters(1)
        if (x<0) then
            p=0.0_dp
            return
        end if
        term=exp(-mu)
        p=term
        do z=1,x
            term=term*mu/real(z,dp)
            p=p+term
        end do
        p=min(1.0_dp,p)
    end function poisson_cdf

    function binomial_cdf(x,parameters) result(p)
        integer, intent(in) :: x              !! Integer binomial cutoff
        real(dp), intent(in) :: parameters(:)  !! Number of trials and success probability
        real(dp) :: p,term,prob
        integer :: z,trials
        trials=nint(parameters(1))
        prob=parameters(2)
        if (x<0) then
            p=0.0_dp
            return
        end if
        if (x>=trials) then
            p=1.0_dp
            return
        end if
        term=(1.0_dp-prob)**trials
        p=term
        do z=1,x
            term=term*real(trials-z+1,dp)/real(z,dp)*prob/(1.0_dp-prob)
            p=p+term
        end do
        p=min(1.0_dp,p)
    end function binomial_cdf

    function geometric_cdf(x,parameters) result(p)
        integer, intent(in) :: x              !! Integer geometric cutoff
        real(dp), intent(in) :: parameters(:)  !! Probability of success
        real(dp) :: p
        if (x<1) then
            p=0.0_dp
        else
            p=1.0_dp-(1.0_dp-parameters(1))**x
        end if
    end function geometric_cdf
end program test_gof_discrete
