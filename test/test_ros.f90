program test_ros
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_ros, only : impute_ros, impute_ros_values, cohn_numbers, &
        ros_imputation_results, ros_cohn_results
    implicit none
    integer, parameter :: dp = real64
    type(ros_imputation_results) :: result
    type(ros_cohn_results) :: cohn
    real(dp), allocatable :: observations(:), expected(:), plotting(:), score(:), values(:)
    logical, allocatable :: mask(:)
    integer, allocatable :: iflags(:)
    integer :: u, i, j, t, n, nout, min_n, identity, kind, ndl, checks, st, a, b, c
    real(dp) :: frac, subfrac, dval, pval, diff, worst, scale
    character(len=16) :: tr
    character(len=512) :: fixture

    fixture='test/fixtures/ros_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) t
    checks=0
    worst=0.0_dp
    do i=1,t
        read(u,*) n,nout,min_n,identity,kind,frac,subfrac,ndl
        allocate(observations(n),mask(n),iflags(n),expected(nout))
        read(u,*) observations
        read(u,*) iflags
        mask=iflags/=0
        read(u,*) expected
        tr='log'
        if (identity==1) tr='identity'
        result=impute_ros(observations,mask,min_n,frac,subfrac,tr)
        if (result%status/=0) then
            print *, 'case',i,'failed:',trim(result%message)
            error stop 'impute_ros status'
        end if
        if (result%n_used/=nout) error stop 'n_used'
        select case(kind)
        case (0)
            if (result%method/='none') error stop 'none branch'
        case (1)
            if (result%method/='substitution') error stop 'substitution branch'
        case (2)
            if (result%method/='ros') error stop 'ros branch'
            allocate(plotting(nout),score(nout))
            read(u,*) plotting
            read(u,*) score
            do j=1,nout
                diff=abs(result%plot_pos(j)-plotting(j))
                worst=max(worst,diff)
                if (diff>1.0e-10_dp) then
                    print *, 'case',i,'j',j,'positions',result%plot_pos(j),plotting(j)
                    error stop 'ROS probability mismatch'
                end if
                diff=abs(result%zprelim(j)-score(j))
                worst=max(worst,diff)
                if (diff>1.0e-10_dp) then
                    print *, 'case',i,'j',j,'scores',result%zprelim(j),score(j)
                    error stop 'ROS normal score mismatch'
                end if
                checks=checks+2
            end do
            deallocate(plotting,score)
        end select
        do j=1,nout
            scale=max(1.0_dp,abs(expected(j)))
            diff=abs(result%final(j)-expected(j))/scale
            worst=max(worst,diff)
            if (diff>1.0e-10_dp) then
                print *, 'case',i,'j',j,'kind',kind,'value',result%final(j),'expected',expected(j)
                error stop 'ROS imputation mismatch'
            end if
            checks=checks+1
        end do
        values=impute_ros_values(observations,mask,min_n,frac,subfrac,tr,status=st)
        if (st/=0.or.size(values)/=nout) error stop 'array interface'
        if (maxval(abs(values-expected))>1.0e-10_dp) error stop 'array interface output'
        checks=checks+nout
        cohn=cohn_numbers(observations,mask)
        if (cohn%status/=0.or.cohn%n_limits/=ndl) error stop 'cohn status/count'
        do j=1,ndl
            read(u,*) dval,a,b,c,pval
            if (abs(cohn%lower_dl(j)-dval)>1.0e-11_dp) error stop 'cohn threshold'
            if (cohn%nuncen_above(j)/=a .or. cohn%nobs_below(j)/=b .or. &
                cohn%ncen_equal(j)/=c) error stop 'cohn counts'
            diff=abs(cohn%prob_exceedance(j)-pval)
            worst=max(worst,diff)
            if (diff>1.0e-10_dp) then
                print *, 'case',i,'cohn',j,cohn%prob_exceedance(j),pval
                error stop 'cohn probability'
            end if
            checks=checks+5
        end do
        if (ndl>0) then
            read(u,*) pval
            if (cohn%prob_exceedance(ndl+1)/=pval) error stop 'terminal probability'
            checks=checks+1
        end if
        checks=checks+6
        deallocate(observations,mask,iflags,expected,values)
    end do
    close(u)

    result=impute_ros([1.0_dp,2.0_dp],[.true.])
    if (result%status==0) error stop 'length mismatch accepted'
    result=impute_ros([1.0_dp,2.0_dp],[.true.,.false.],max_fraction_censored=-0.1_dp)
    if (result%status==0) error stop 'negative threshold accepted'
    result=impute_ros([1.0_dp,2.0_dp],[.true.,.false.],transform='bad')
    if (result%status==0) error stop 'bad transform accepted'
    result=impute_ros([1.0_dp,0.0_dp,2.0_dp],[.true.,.false.,.false.])
    if (result%status==0) error stop 'nonpositive log input accepted'
    checks=checks+4
    print '(a,i0,a,i0,a,es13.5)','PASS: ',t,' reference datasets, ',checks,' comparisons; maximum scaled deviation ',worst
end program test_ros
