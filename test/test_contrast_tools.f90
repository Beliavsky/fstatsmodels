! SPDX-License-Identifier: MIT
program test_contrast_tools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : contrast_allpairs, contrast_all_one, contrast_diff_mean, contrast_labels, &
        dummy_1d, dummy_product, dummy_nested, dummy_limits, groupmean_d, contrast_product, factorial_contrasts, &
        dummy_transform, dummy_transform_fit, two_way_fit, two_way_results, hypothesis_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,nnested,icase,n,n1,n2,k,icov,i,status,checks
    integer, allocatable :: f1(:),f2(:),levels1(:),levels2(:),reflevels(:),counts(:),first(:),last(:)
    real(dp), allocatable :: y(:),d1(:,:),d2(:,:),full(:,:),df(:,:),dl(:,:),a(:,:),b(:,:),c(:,:), &
        p1(:,:),p2(:,:),x(:,:),w(:,:),m(:,:),z(:,:,:),gm(:,:,:),v(:)
    type(two_way_results) :: fit,fit2
    type(dummy_transform) :: tr
    type(hypothesis_results) :: t
    real(dp) :: maxerr
    character(len=12), parameter :: covs(0:4)=[character(len=12)::'nonrobust','HC0','HC1','HC2','HC3']
    character(len=:), allocatable :: labels(:)
    character(len=512) :: path
    checks=0; maxerr=0.0_dp
    path='test/fixtures/contrast_tools_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases,nnested
    do icase=1,ncases
        read(u,*) n,n1,n2,icov
        k=n1*n2
        allocate(f1(n),f2(n),reflevels(n1),counts(k),y(n))
        read(u,*) f1
        read(u,*) f2
        d1=dummy_1d(f1,levels1)
        d2=dummy_1d(f2,levels2)
        read(u,*) reflevels
        call check_int(levels1,reflevels,'levels1')
        deallocate(reflevels)
        allocate(reflevels(n2))
        read(u,*) reflevels
        call check_int(levels2,reflevels,'levels2')
        read(u,*) counts
        read(u,*) y
        call read_matrix(d1,'dummy1')
        call read_matrix(d2,'dummy2')
        full=dummy_product(d1,d2)
        df=dummy_product(d1,d2,'drop-first')
        dl=dummy_product(d1,d2,'drop-last')
        call read_matrix(full,'full')
        call read_matrix(df,'drop-first')
        call read_matrix(dl,'drop-last')
        call read_matrix(contrast_allpairs(n1),'pair contrasts')
        call read_matrix(contrast_all_one(n1),'reference contrasts')
        call read_matrix(contrast_diff_mean(n1),'mean contrasts')
        call contrast_product(n1,n2,a,b)
        call read_matrix(a,'conditional 1')
        call read_matrix(b,'conditional 2')
        call contrast_product(n1,n2,p1,p2,pairs=.true.)
        call read_matrix(p1,'all pairs 1')
        call read_matrix(p2,'all pairs 2')
        call factorial_contrasts(n1,n2,a,b,c)
        call read_matrix(a,'marginal 1')
        call read_matrix(b,'marginal 2')
        call read_matrix(c,'interaction')
        tr=dummy_transform_fit(full,df)
        if (tr%status/=0) then
            print *, icase, trim(tr%message)
            error stop 'transform failed'
        end if
        call read_matrix(tr%transf_matrix,'transform C')
        call read_matrix(tr%invtransf_matrix,'transform inverse C')
        call check_matrix(tr%dot_right(full),df,'forward design')
        call check_matrix(tr%inv_dot_right(df),full,'inverse design')
        v=[(real(i,dp)/k,i=1,k)]
        call check_vector(tr%inv_dot_left(tr%dot_left(v)),v,'coefficient roundtrip')
        tr=dummy_transform_fit(full,dl)
        if (tr%status/=0) error stop 'drop-last transform'
        call check_matrix(tr%dot_right(full),dl,'drop-last design')
        fit=two_way_fit(y,f1,f2,cov_type=trim(covs(icov)))
        if (fit%status/=0) then
            print *, icase,trim(fit%message)
            error stop 'two-way fit'
        end if
        call check_int(fit%counts,counts,'cell counts')
        call read_vector(fit%params,'cell parameters')
        call read_matrix(fit%cov_params,'cell covariance')
        call read_vector(fit%fit%params,'drop-first parameters')
        call read_matrix(fit%fit%cov_params,'drop-first covariance')
        call read_vector([fit%fit%ssr,fit%fit%scale,real(fit%fit%df_resid,dp),fit%fit%rsquared],'fit diagnostics')
        call read_tests(fit%ttest_conditional_effect(1),'conditional t1')
        call read_tests(fit%ttest_conditional_effect(2),'conditional t2')
        call read_tests(fit%ttest_conditional_effect(1,.true.),'pairs t1')
        call read_tests(fit%ttest_conditional_effect(2,.true.),'pairs t2')
        call read_tests(fit%ttest_interaction(),'interaction t')
        call check_matrix(fit%r_nointer(),c,'interaction restriction')
        call read_joint(fit%ftest_interaction(),'interaction F')
        call read_joint(fit%ftest_marginal(1),'marginal F1')
        call read_joint(fit%ftest_marginal(2),'marginal F2')
        call check_vector(groupmean_d(y,full),fit%params,'group means')
        call check_matrix(fit%fit%exog,df,'regression design')
        ! Ordering invariance for unsorted factor labels and reversed input.
        fit2=two_way_fit(y(n:1:-1),f1(n:1:-1),f2(n:1:-1),cov_type=trim(covs(icov)))
        if (fit2%status/=0) error stop 'reversed fit'
        call check_vector(fit2%params,fit%params,'reverse cell means')
        call check_matrix(fit2%cov_params,fit%cov_params,'reverse covariance')
        deallocate(f1,f2,reflevels,counts,y)
    end do
    do icase=1,nnested
        read(u,*) n,n1,n2
        if (allocated(d1)) deallocate(d1,d2)
        allocate(d1(n,n1),d2(n,n2))
        read(u,*) d1
        read(u,*) d2
        call check_matrix(dummy_nested(d1,d2),d2,'nested full')
        df=dummy_nested(d1,d2,'drop-first')
        dl=dummy_nested(d1,d2,'drop-last')
        call read_matrix(df,'nested drop-first')
        call read_matrix(dl,'nested drop-last')
        tr=dummy_transform_fit(d2,df)
        if (tr%status/=0) error stop 'nested transform'
        call check_matrix(tr%dot_right(d2),df,'nested equivalence')
        tr=dummy_transform_fit(d2,dl)
        if (tr%status/=0) error stop 'nested last transform'
        call check_matrix(tr%dot_right(d2),dl,'nested last equivalence')
        allocate(x(n,3),w(n,n1),m(3,n1),z(n,3,2))
        read(u,*) x
        read(u,*) w
        read(u,*) m
        call check_matrix(groupmean_d(x,w),m,'weighted group means')
        call check_matrix(groupmean_d(x,w*1.0e300_dp),m,'scaled group weights')
        z(:,:,1)=x; z(:,:,2)=x*2.0_dp
        gm=groupmean_d(z,w)
        call check_matrix(gm(:,1,:),m,'rank3 slice1')
        call check_matrix(gm(:,2,:),2.0_dp*m,'rank3 slice2')
        deallocate(x,w,m,z)
    end do
    close(u)
    ! Basic edge cases independent of Python's broken singleton/label helpers.
    d1=dummy_1d([-10,-10,99,99,99],levels1)
    call dummy_limits(d1,first,last,status)
    if (status/=0) error stop 'dummy limits'
    call check_int(first,[1,3],'group starts')
    call check_int(last,[2,5],'group ends')
    call dummy_limits(d1([1,3,2,4,5],:),first,last,status)
    if (status==0) error stop 'unsorted dummy limits'
    call check_matrix(contrast_all_one(3,3),reshape([-1.0_dp,0.0_dp,0.0_dp,-1.0_dp,1.0_dp,1.0_dp],[2,3]), &
        'arbitrary reference')
    labels=contrast_labels(contrast_allpairs(3),['A','B','C'])
    if (size(labels)/=3) error stop 'label count'
    if (labels(1)/='A-B'.or.labels(2)/='A-C'.or.labels(3)/='B-C') error stop 'labels'
    labels=contrast_labels(contrast_allpairs(2),['A','B'],reverse=.true.)
    if (labels(1)/='-B+A') error stop 'reverse label'
    a=contrast_allpairs(1)
    if (size(a,1)/=0.or.size(a,2)/=1) error stop 'singleton contrasts'
    a=contrast_allpairs(1000000)
    if (size(a)/=0) error stop 'contrast size cap'
    d2=dummy_1d([0,0,0,0,0])
    call check_matrix(dummy_product(d1,d2,'drop-first'), &
        reshape([1.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp],[5,2]),'one factor')
    a=dummy_nested(d1,d2)
    if (size(a)/=0) error stop 'child crosses parent'
    a=dummy_product(d1,d2,'invalid')
    if (size(a)/=0) error stop 'invalid coding'
    tr=dummy_transform_fit(d1,spread(d1(:,1),2,2))
    if (tr%status==0) error stop 'rank deficient transform'
    d2=dummy_1d([0,1,1,1,0])
    tr=dummy_transform_fit(d1,d2)
    if (tr%status==0) error stop 'different design span'
    v=groupmean_d([1.0_dp,2.0_dp],reshape([1.0_dp,1.0_dp,0.0_dp,0.0_dp],[2,2]))
    call check_vector(v(:1),[1.5_dp],'nonempty group')
    if (.not.ieee_is_nan(v(2))) error stop 'empty group NaN'
    fit=two_way_fit([1.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp,7.0_dp],[1,1,1,2,2,2],[1,1,2,1,1,1])
    if (fit%status==0) error stop 'empty factorial cell'
    fit=two_way_fit([1.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp,7.0_dp],[1,1,1,2,2,2],[1,1,1,1,1,1])
    if (fit%status/=0) error stop 'single factor fit'
    call check_vector(fit%params,[7.0_dp/3,5.0_dp],'single factor means')
    t=fit%ftest_interaction()
    if (t%status==0) error stop 'undefined singleton interaction'
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',ncases,' factorial fits, ',nnested,' nested designs, ', &
        checks,' checks; max scaled error ',maxerr
contains
    subroutine check_int(actual,expected,what)
        integer, intent(in) :: actual(:)
        integer, intent(in) :: expected(:)
        character(len=*), intent(in) :: what
        if (size(actual)/=size(expected)) error stop 'integer shape mismatch'
        if (any(actual/=expected)) then
            print *, icase,what
            error stop 'integer mismatch'
        end if
        checks=checks+size(actual)
    end subroutine check_int

    subroutine check_vector(actual,expected,what)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: what
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'vector shape mismatch'
        if (.not.all(ieee_is_finite(actual))) then
            print *, icase,what
            error stop 'nonfinite result'
        end if
        if (size(actual)==0) return
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        maxerr=max(maxerr,err)
        checks=checks+size(actual)
        if (err>5.0e-10_dp) then
            print *, icase,what,err
            print *, actual,expected
            error stop 'numerical mismatch'
        end if
    end subroutine check_vector

    subroutine check_matrix(actual,expected,what)
        real(dp), intent(in) :: actual(:,:)
        real(dp), intent(in) :: expected(:,:)
        character(len=*), intent(in) :: what
        if (any(shape(actual)/=shape(expected))) error stop 'matrix shape mismatch'
        call check_vector(reshape(actual,[size(actual)]),reshape(expected,[size(expected)]),what)
    end subroutine check_matrix

    subroutine read_vector(actual,what)
        real(dp), intent(in) :: actual(:)
        character(len=*), intent(in) :: what
        real(dp) :: expected(size(actual))
        read(u,*) expected
        call check_vector(actual,expected,what)
    end subroutine read_vector

    subroutine read_matrix(actual,what)
        real(dp), intent(in) :: actual(:,:)
        character(len=*), intent(in) :: what
        real(dp) :: expected(size(actual,1),size(actual,2))
        read(u,*) expected
        call check_matrix(actual,expected,what)
    end subroutine read_matrix

    subroutine read_tests(actual,what)
        type(hypothesis_results), intent(in) :: actual(:)
        character(len=*), intent(in) :: what
        real(dp) :: data(size(actual),4)
        integer :: j
        do j=1,size(actual)
            if (actual(j)%status/=0) then
                print *, icase,what,trim(actual(j)%message)
                error stop 'row test status'
            end if
            data(j,:)=[actual(j)%effect,actual(j)%sd,actual(j)%statistic,actual(j)%pvalue]
        end do
        call read_matrix(data,what)
    end subroutine read_tests

    subroutine read_joint(actual,what)
        type(hypothesis_results), intent(in) :: actual
        character(len=*), intent(in) :: what
        if (actual%status/=0) then
            print *, icase,what,trim(actual%message)
            error stop 'joint test status'
        end if
        call read_vector([actual%statistic,actual%pvalue,real(actual%df_num,dp),real(actual%df_denom,dp)],what)
    end subroutine read_joint
end program test_contrast_tools
