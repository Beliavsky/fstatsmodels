! SPDX-License-Identifier: MIT
program test_dimred_regularized
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_dimred_regularized, only : regularized_sir_model, &
        regularized_sir_results, regularized_sir_prepare, sir_fit_regularized
    implicit none
    integer, parameter :: dp = real64
    type(regularized_sir_model) :: model
    type(regularized_sir_results) :: result
    real(dp), allocatable :: y(:),x(:,:),pen(:,:),a(:,:),gref(:,:),g(:,:),&
        c(:,:),means(:,:),props(:),eye(:,:),ap(:,:),gm(:,:)
    real(dp) :: valref,val,delta,num,err_obj,err_grad,maxerr_obj,maxerr_grad, &
        ortherr, startval, derr
    integer :: u,ios,ncase,k,n,p,d,slice_n,m,j,i,st,nfits, converged
    character(len=400) :: filepath
    real(dp) :: ybad(9), xbad(9,2), penalty(2,2), nan
    real(dp), allocatable :: pzero(:,:)

    filepath = 'test/fixtures/regularized_sir_statsmodels_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filepath)
    open(newunit=u,file=trim(filepath),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open regularized SIR reference file'
    read(u,*,iostat=ios) ncase
    if (ios/=0) error stop 'Cannot read regularized SIR case count'
    maxerr_obj=0.0_dp
    maxerr_grad=0.0_dp
    nfits=0
    converged=0
    do k=1,ncase
        read(u,*,iostat=ios) n,p,d,slice_n,m
        if (ios/=0) error stop 'Missing regularized SIR fixture header'
        allocate(y(n),x(n,p),pen(m,p),a(p,d),gref(p,d),c(p,p),means(n/slice_n,p),props(n/slice_n))
        read(u,*,iostat=ios) y
        read(u,*,iostat=ios) x
        read(u,*,iostat=ios) pen
        read(u,*,iostat=ios) a
        read(u,*,iostat=ios) valref
        read(u,*,iostat=ios) gref
        read(u,*,iostat=ios) c
        read(u,*,iostat=ios) means
        read(u,*,iostat=ios) props
        if (ios/=0) error stop 'Malformed regularized SIR fixture data'
        model=regularized_sir_prepare(y,x,pen,d,slice_n)
        if (model%status/=0) then
            print *, 'PREP FAIL:',k,model%status,trim(model%message)
            error stop 'Model prep failed'
        end if
        if (model%n_slices/=n/slice_n .or. sum(model%slice_sizes)/=n) error stop 'Bad slice partition'
        if (maxval(abs(model%covariance-c))>1e-11_dp) error stop 'Sample covariance differs'
        if (maxval(abs(model%slice_means-means))>1e-11_dp) error stop 'Slice means differ'
        if (maxval(abs(model%slice_props-props))>1e-14_dp) error stop 'Slice proportions differ'
        val=model%objective(a,st)
        if (st/=0) error stop 'Bad evaluation status'
        g=model%gradient(a,st)
        if (st/=0) error stop 'Bad gradient status'
        err_obj=abs(val-valref)/(1.0_dp+abs(valref))
        err_grad=maxval(abs(g-gref)/(1.0_dp+abs(gref)))
        maxerr_obj=max(maxerr_obj,err_obj)
        maxerr_grad=max(maxerr_grad,err_grad)
        if (err_obj>3e-9_dp .or. err_grad>3e-8_dp) then
            print *, 'ERROR IN CASE',k, ' obj grad=',err_obj,err_grad
            error stop 'Objective or gradient does not match Python statsmodels'
        end if
        if (k<=16) then
            do j=1,d
                do i=1,p
                    ap=a
                    delta=1e-6_dp
                    ap(i,j)=a(i,j)+delta
                    num=model%objective(ap)
                    ap(i,j)=a(i,j)-delta
                    num=(num-model%objective(ap))/(2.0_dp*delta)
                    if (abs(num-g(i,j))>2e-6_dp*(1.0_dp+abs(g(i,j)))) &
                        error stop 'Analytical gradient fails central differences'
                end do
            end do
        end if
        if (k <= 70) then
            result=sir_fit_regularized(y,x,pen,d,slice_n,maxiter=450,gtol=8e-4_dp)
            if (result%status /=0 .and. result%status/=4) then
                print *, 'FIT FAIL case/status:',k,result%status,trim(result%message)
                error stop 'Optimizer failed'
            end if
            if (.not. allocated(result%params)) error stop 'Fit missing output'
            if (.not. all(ieee_is_finite(result%params))) error stop 'Nonfinite output directions'
            eye=matmul(transpose(result%params),result%params)
            do j=1,d
                eye(j,j)=eye(j,j)-1.0_dp
            end do
            ortherr=maxval(abs(eye))
            if (ortherr>1e-9_dp) error stop 'Returned directions not orthonormal'
            ap=0.0_dp*a
            do j=1,d
                ap(j,j)=1.0_dp
            end do
            startval=model%objective(ap)
            if (result%objective>startval+1e-8_dp) then
                print *, 'MONOTONICITY FAIL:',k,result%objective,startval
                error stop 'Optimizer worsened objective'
            end if
            derr=abs(result%objective-model%objective(result%params))
            if (derr>1e-9_dp*(1.0_dp+abs(result%objective))) error stop 'Reported objective mismatch'
            gm=model%gradient(result%params)
            gm=gm-matmul(result%params,matmul(transpose(result%params),gm))
            if (abs(result%grad_norm-sqrt(sum(gm*gm)))>1e-8_dp) error stop 'Reported gradient norm mismatch'
            if (result%converged) converged=converged+1
            nfits=nfits+1
        end if
        deallocate(y,x,pen,a,gref,c,means,props)
    end do
    close(u)
    print *, 'regularized SIR statsmodels reference cases:',ncase
    print *, 'Max scaled objective error:',maxerr_obj
    print *, 'Max scaled gradient error:',maxerr_grad
    print *, 'Grassmann fits:',nfits, ' converged:',converged
    if (nfits<60 .or. converged<30) error stop 'Too few completed or converged fits'

    ! Input validation and singularity: no NaN or silent convergence.
    ybad=[(real(i,dp),i=1,9)]
    xbad(:,1)=ybad
    xbad(:,2)=2.0_dp*ybad
    penalty=0.0_dp
    model=regularized_sir_prepare(ybad,xbad,penalty,ndim=1,slice_n=3)
    if (model%status/=2) error stop 'Singular sample covariance was accepted'
    xbad(:,2)=sin(ybad)
    model=regularized_sir_prepare(ybad,xbad,penalty,ndim=0,slice_n=3)
    if (model%status/=1) error stop 'Invalid ndim was accepted'
    model=regularized_sir_prepare(ybad,xbad,penalty,ndim=1,slice_n=3)
    if (model%status/=0) error stop 'Valid basic model was rejected'
    result=model%fit(maxiter=-1)
    if (result%status/=1) error stop 'Bad maxiter was accepted'
    result=model%fit(start_params=reshape([1.0_dp,0.0_dp,2.0_dp,0.0_dp],[2,2]))
    if (result%status/=3) error stop 'Bad starting shape was accepted'
    result=model%fit(start_params=reshape([1.0_dp,0.0_dp,2.0_dp,0.0_dp],[2,2]),maxiter=10)
    if (result%status/=3) error stop 'Rank-deficient start was accepted'
    allocate(pzero(0,1))
    model=regularized_sir_prepare(ybad,reshape(ybad,[9,1]),pzero,ndim=1,slice_n=3)
    if (model%status/=0) error stop 'One-predictor zero-penalty model failed'
    result=model%fit(maxiter=15)
    if (.not. result%converged) error stop 'One-dimensional zero-penalty model did not converge'
    if (abs(result%objective)>1.0e-10_dp) error stop 'One-dimensional zero-penalty objective not zero'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    xbad(1,1)=nan
    model=regularized_sir_prepare(ybad,xbad,penalty,ndim=1,slice_n=3)
    if (model%status/=1) error stop 'NaN predictor was accepted'
    print *, 'All regularized SIR tests PASSED'
end program test_dimred_regularized
