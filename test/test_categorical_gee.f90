! SPDX-License-Identifier: MIT
program test_categorical_gee
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_categorical_gee, only : ordinal_gee_fit, nominal_gee_fit, categorical_gee_results
    implicit none
    integer, parameter :: dp=real64
    type(categorical_gee_results) :: fit
    real(dp), allocatable :: x(:,:), par(:), bse(:), cov(:,:), naive(:,:), prob(:,:)
    integer, allocatable :: y(:), groups(:)
    real(dp) :: refll, maxerr, scaled_error, threshold
    integer :: case_id, ncases, unit, n,p,k,npar,mode,i,j,nchecks
    character(len=512) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/categorical_gee_statsmodels_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) ncases
    maxerr=0.0_dp
    nchecks=0
    threshold=2.0e-6_dp
    do case_id=1,ncases
        read(unit,*) mode,n,p,k
        if (mode==1) then
            npar=k-1+p
        else
            npar=(k-1)*p
        end if
        allocate(x(n,p),y(n),groups(n),par(npar),bse(npar),cov(npar,npar),naive(npar,npar),prob(n,k))
        do i=1,n
            read(unit,*) y(i),groups(i),x(i,:)
        end do
        read(unit,*) par
        read(unit,*) bse
        do i=1,npar
            read(unit,*) cov(i,:)
        end do
        do i=1,npar
            read(unit,*) naive(i,:)
        end do
        do i=1,n
            read(unit,*) prob(i,:)
        end do
        read(unit,*) refll
        if (mode==1) then
            fit=ordinal_gee_fit(y,x,groups,max_iter=200,tol=1.0e-10_dp)
        else
            fit=nominal_gee_fit(y,x,groups,max_iter=200,tol=1.0e-10_dp)
        end if
        if (fit%status/=0) then
            print *, 'Fitted status ',case_id,mode,fit%status,trim(fit%message),fit%score_inf_norm
            error stop 'CategoricalGEE fit failed on statsmodels reference'
        end if
        if (.not. all(fit%categories==[(5+7*(i-1),i=1,k)])) error stop 'Wrong categorical label order'
        call compare(fit%params,par,threshold,'parameters')
        call compare(fit%bse,bse,threshold,'robust standard errors')
        do i=1,npar
            call compare(fit%cov_robust(i,:),cov(i,:),threshold,'robust covariance')
            call compare(fit%cov_naive(i,:),naive(i,:),threshold,'naive covariance')
        end do
        do i=1,n
            call compare(fit%fitted_prob(i,:),prob(i,:),threshold,'fitted probabilities')
        end do
        call compare([fit%loglike],[refll],threshold,'log likelihood')
        do i=1,n
            if (abs(sum(fit%fitted_prob(i,:))-1.0_dp)>1.0e-11_dp) error stop 'Nonunit probabilities'
        end do
        block
            real(dp), allocatable :: newprob(:,:)
            newprob=fit%predict_prob(x(1:min(n,10),:))
            do i=1,size(newprob,1)
                call compare(newprob(i,:),prob(i,:),threshold,'prediction')
            end do
        end block
        if (fit%n_groups/=size(unique_groups(groups))) error stop 'Wrong number of groups'
        deallocate(x,y,groups,par,bse,cov,naive,prob)
    end do
    close(unit)
    ! Explicit invalid input and collinearity checks, distinct from reference data.
    block
        integer :: bady(30), g(30), h
        real(dp) :: a(30,2)
        do h=1,30
            bady(h)=mod(h,3)+1
            g(h)=1+(h-1)/3
            a(h,1)=sin(real(h,dp)*0.31_dp)
            a(h,2)=a(h,1)
        end do
        fit=nominal_gee_fit(bady,a,g)
        if (fit%status==0) error stop 'Singular nominal design was accepted'
        fit=ordinal_gee_fit(bady,a,g)
        if (fit%status==0) error stop 'Singular ordinal design was accepted'
        a(:,2)=cos([(real(h,dp)*0.41_dp,h=1,30)])
        fit=ordinal_gee_fit(bady,a,g,max_iter=0)
        if (fit%status==0) error stop 'Zero iterations accepted'
        fit=ordinal_gee_fit(bady,a,g,start_params=[1.0_dp])
        if (fit%status==0) error stop 'Wrong start_params length accepted'
        a(1,2)=ieee_value(1.0_dp,ieee_quiet_nan)
        fit=nominal_gee_fit(bady,a,g)
        if (fit%status==0) error stop 'NaN predictor accepted'
        bady=1
        a(1,2)=0.0_dp
        fit=ordinal_gee_fit(bady,a,g)
        if (fit%status==0) error stop 'Single categorical outcome accepted'
    end block
    print '(a,i0,a,i0,a,es13.5)', 'CategoricalGEE: passed ',ncases, &
        ' statsmodels datasets, ',nchecks,' scalar comparisons, max scaled error ',maxerr
contains
    function unique_groups(g) result(u)
        integer, intent(in) :: g(:)              !! arbitrary group identifiers
        integer, allocatable :: u(:)            !! ordered distinct identifiers
        integer :: i
        allocate(u(0))
        do i=1,size(g)
            if (.not.any(u==g(i))) u=[u,g(i)]
        end do
    end function unique_groups
    subroutine compare(a,b,tol,label)
        real(dp), intent(in) :: a(:)             !! computed Fortran values
        real(dp), intent(in) :: b(:)             !! Python reference values
        real(dp), intent(in) :: tol              !! maximum scaled mismatch
        character(len=*), intent(in) :: label   !! descriptive assertion label
        integer :: h
        if (size(a)/=size(b)) error stop 'CategoricalGEE reference shape mismatch'
        do h=1,size(a)
            if (.not.ieee_is_finite(a(h))) then
                print *, case_id,trim(label),h,'nonfinite'
                error stop 32
            end if
            scaled_error=abs(a(h)-b(h))/(1.0_dp+abs(b(h)))
            maxerr=max(maxerr,scaled_error)
            if (scaled_error>tol) then
                print *, 'Mismatch ',case_id,trim(label),h,a(h),b(h),scaled_error
                error stop 33
            end if
            nchecks=nchecks+1
        end do
    end subroutine compare
end program test_categorical_gee
