! SPDX-License-Identifier: MIT
program test_factor_rotation
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : rotate_factors, factor_rotation_results, &
        target_rotation, procrustes, factor_results
    implicit none
    integer :: unit,stat,ncase,p,k,ic,i,st,nok,nbad
    character(len=40) :: method,mode
    character(len=400) :: filename
    real(dp), allocatable :: a(:,:),h(:,:),w(:,:),lref(:,:),tref(:,:),c(:,:),tm(:,:),ortho(:,:),a_factor(:,:)
    real(dp) :: gamma,kappa,errl,errt,cur,worst, tolerance
    type(factor_rotation_results) :: r
    type(factor_results) :: f
    logical :: success
    nok=0; nbad=0; worst=0.0_dp
    call get_command_argument(1,filename,status=stat)
    if (len_trim(filename)==0) filename='test/data/factor_rotation_reference_0191.txt'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=stat)
    if (stat/=0) error stop 'Missing factor rotation fixture'
    read(unit,*) ncase
    do ic=1,ncase
        read(unit,*) p,k,method,mode,gamma,kappa
        allocate(a(p,k),h(p,k),w(p,k),lref(p,k),tref(k,k))
        do i=1,p
            read(unit,*) a(i,:)
        end do
        if (ic==1) a_factor=a
        do i=1,p
            read(unit,*) h(i,:)
        end do
        do i=1,p
            read(unit,*) w(i,:)
        end do
        do i=1,p
            read(unit,*) lref(i,:)
        end do
        do i=1,k
            read(unit,*) tref(i,:)
        end do
        if (method=='partial_target') then
            r=rotate_factors(a,trim(method),gamma=gamma,kappa=kappa, &
                rotation_method=trim(mode),target=h,weights=w,max_iter=501,tol=1.0e-5_dp)
        else
            r=rotate_factors(a,trim(method),gamma=gamma,kappa=kappa, &
                rotation_method=trim(mode),target=h,max_iter=501,tol=1.0e-5_dp)
        end if
        if (r%status==1) then
            print *, 'INVALID',ic,trim(method),trim(mode),trim(r%message)
            nbad=nbad+1
        else
            errl=maxval(abs(r%loadings-lref))
            errt=maxval(abs(r%transformation-tref))
            cur=max(errl,errt)
            worst=max(worst,cur)
            tolerance=2.0e-3_dp
            if (method=='target' .and. mode=='orthogonal') tolerance=1.0e-8_dp
            if (cur>tolerance) then
                print '(a,i3,1x,a,1x,a,3(1x,es11.3),1x,i0)', 'MISMATCH',ic,trim(method),trim(mode), &
                    errl,errt,r%objective,r%status
                nbad=nbad+1
            end if
            if (maxval(abs(matmul(a,r%right_matrix)-r%loadings))>1.0e-10_dp) then
                print *, 'Invalid right transformation',ic
                nbad=nbad+1
            end if
            c=matmul(r%loadings,matmul(r%factor_corr,transpose(r%loadings)))
            if (maxval(abs(c-matmul(a,transpose(a))))>1.0e-8_dp) then
                print *, 'Factor correlations do not preserve reproduced covariance',ic
                nbad=nbad+1
            end if
            nok=nok+1
        end if
        deallocate(a,h,w,lref,tref)
    end do
    close(unit)
    a=reshape([1.0_dp,0.0_dp,1.0_dp,1.0_dp,2.0_dp,0.0_dp,2.0_dp,1.0_dp], [4,2])
    tm=reshape([0.8_dp,0.1_dp,-0.1_dp,1.5_dp],[2,2])
    h=matmul(a,tm)
    ortho=procrustes(a,h,status=st)
    if (st/=0 .or. maxval(abs(ortho-tm))>1.0e-11_dp) error stop 'Procrustes OLS'
    ortho=target_rotation(a,h,status=st)
    if (st/=0 .or. maxval(abs(matmul(transpose(ortho),ortho)-eye(2)))>1.0e-11_dp) &
        error stop 'Procrustes orthogonality'
    h(:,1)=a(:,1)
    h(:,2)=a(:,1)
    ortho=target_rotation(a,h,status=st)
    if (st/=0) error stop 'Rank-deficient target rotation failed'
    if (abs(sum((matmul(a,ortho)-h)**2)-1.5075774975293617_dp)>2.0e-8_dp) &
        error stop 'Rank-deficient target objective mismatch'
    if (maxval(abs(matmul(transpose(ortho),ortho)-eye(2)))>1.0e-9_dp) &
        error stop 'Rank-deficient target lost orthogonality'
    tm=procrustes(a*1.0e-7_dp,matmul(a*1.0e-7_dp, &
        reshape([0.8_dp,0.1_dp,-0.1_dp,1.5_dp],[2,2])),status=st)
    if (st/=0) error stop 'Small-scale Procrustes regression failed'
    if (maxval(abs(tm-reshape([0.8_dp,0.1_dp,-0.1_dp,1.5_dp],[2,2])))>1.0e-10_dp) &
        error stop 'Small-scale Procrustes coefficients mismatch'
    a(1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
    r=rotate_factors(a,'quartimin')
    if (r%status/=1) error stop 'Nonfinite values not rejected'
    a(1,1)=1.0_dp
    r=rotate_factors(a,'oblimin',gamma=-1.0_dp)
    if (r%status/=1) error stop 'Invalid gamma not rejected'
    r=rotate_factors(a,'target')
    if (r%status/=1) error stop 'Missing target not rejected'
    r=rotate_factors(a,'partial_target',target=h,weights=reshape([0.1_dp,0.0_dp,1.0_dp,1.0_dp, &
        1.0_dp,0.0_dp,1.0_dp,1.0_dp],[4,2]))
    if (r%status/=1) error stop 'Invalid partial target weights not rejected'
    f%loadings_no_rot=a_factor; f%loadings=a_factor; f%nfactors=size(a_factor,2); f%nvars=size(a_factor,1)
    call f%rotate('quartimin',success,max_iter=501,tol=1.0e-5_dp)
    if (.not.success) error stop 'factor_results rotate failed'
    if (maxval(abs(matmul(f%loadings,matmul(f%factor_corr,transpose(f%loadings))) &
        -matmul(a_factor,transpose(a_factor))))>1.0e-8_dp) error stop 'factor_results factor_corr convention'
    call f%rotate('target',success,target=a_factor)
    if (.not.success) error stop 'factor_results analytic target rotation failed'
    if (maxval(abs(f%loadings-a_factor))>1.0e-8_dp) &
        error stop 'factor_results target rotation mismatch'
    print '(a,i0,a,es11.3)', 'Reference cases checked: ',nok,', largest absolute discrepancy: ',worst
    if (nbad/=0) then
        print *, 'Failed cases',nbad
        error stop 'Rotation fixture mismatch'
    end if
    print *, 'Factor rotation tests PASS'
contains
    pure function eye(n) result(ident)
        integer, intent(in) :: n
        real(dp) :: ident(n,n)
        integer :: j
        ident=0.0_dp
        do j=1,n
            ident(j,j)=1.0_dp
        end do
    end function
end program test_factor_rotation
