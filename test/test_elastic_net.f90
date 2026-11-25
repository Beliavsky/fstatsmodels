! SPDX-License-Identifier: MIT
program test_elastic_net
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_elastic_net, only : elastic_net_fit, elastic_net_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u, ios, ncases, i, j, n, p, ifam, comparisons
    real(dp) :: l1, objref, llref, err, maxerr, grad
    real(dp), allocatable :: y(:), x(:,:), offset(:), exposure(:), a(:), bref(:), predref(:)
    type(elastic_net_results) :: result
    character(len=300) :: filename
    character(len=12) :: fam

    filename='test/fixtures/elastic_net_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Could not open elastic net reference fixture'
    read(u,*) ncases
    maxerr=0.0_dp
    comparisons=0
    do i=1,ncases
        read(u,*) n,p,ifam
        read(u,*) l1
        allocate(y(n),x(n,p),offset(n),exposure(n),a(p),bref(p),predref(n))
        read(u,*) a
        read(u,*) y
        read(u,*) offset
        read(u,*) exposure
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) bref
        read(u,*) predref
        read(u,*) objref,llref
        select case(ifam)
        case(1)
            fam='gaussian'
            result=elastic_net_fit(y,x,fam,l1_wt=l1,alpha_vector=a,offset=offset, &
                                   tol=1.0e-10_dp,max_iter=300,max_cd_iter=3000)
        case(2)
            fam='binomial'
            result=elastic_net_fit(y,x,fam,l1_wt=l1,alpha_vector=a,offset=offset, &
                                   tol=1.0e-10_dp,max_iter=300,max_cd_iter=3000)
        case(3)
            fam='poisson'
            result=elastic_net_fit(y,x,fam,l1_wt=l1,alpha_vector=a,offset=offset,exposure=exposure, &
                                   tol=1.0e-10_dp,max_iter=300,max_cd_iter=3000)
        case default
            error stop 'Invalid family code in reference fixture'
        end select
        if (result%status/=0) then
            print '(a,i0,2a,i0,a)', 'Failed case ',i,': ',trim(result%message),result%iterations,' iterations'
            error stop 'Elastic net regression failed'
        end if
        err=maxval(abs(result%params-bref)/(1.0_dp+abs(bref)))
        err=max(err,maxval(abs(result%fittedvalues-predref)/(1.0_dp+abs(predref))))
        err=max(err,abs(result%objective-objref)/(1.0_dp+abs(objref)))
        err=max(err,abs(result%llf-llref)/(1.0_dp+abs(llref)))
        if (err>1.0e-6_dp) then
            print '(a,i0,1x,a,1x,es14.5)', 'Mismatch case',i,trim(fam),err
            print '(a,*(es13.4,1x))', 'Fortran beta: ',result%params
            print '(a,*(es13.4,1x))', 'Python beta:  ',bref
            error stop 'Elastic net reference mismatch'
        end if
        ! Independent KKT optimality check for each elastic-net coefficient.
        do j=1,p
            grad=dot_product(x(:,j),result%fittedvalues-y)/real(n,dp) &
                 +a(j)*(1.0_dp-l1)*result%params(j)
            if (abs(result%params(j))>1.0e-8_dp) then
                if (abs(grad+a(j)*l1*sign(1.0_dp,result%params(j)))>3.0e-6_dp) &
                    error stop 'Elastic net active KKT condition failed'
            else
                if (abs(grad)>a(j)*l1+3.0e-6_dp) &
                    error stop 'Elastic net inactive KKT condition failed'
            end if
        end do
        maxerr=max(maxerr,err)
        comparisons=comparisons+2*p+2*n+2
        if (ifam==3) then
            if (maxval(abs(result%predict(x,offset,exposure)-predref))>1.0e-4_dp) &
                error stop 'Poisson prediction mismatch'
        else
            if (maxval(abs(result%predict(x,offset)-predref))>1.0e-4_dp) &
                error stop 'Prediction mismatch'
        end if
        deallocate(y,x,offset,exposure,a,bref,predref)
    end do
    close(u)
    ! Reject invalid family, penalties, response and exposure instead of returning a silent fit.
    allocate(y(4),x(4,2))
    y=[0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    x(:,1)=1.0_dp
    x(:,2)=[-1.0_dp,-0.5_dp,0.5_dp,1.0_dp]
    result=elastic_net_fit(y,x,'binomial',alpha=-0.1_dp)
    if (result%status/=1) error stop 'Expected invalid negative penalty'
    result=elastic_net_fit(y,x,'binomial',alpha=0.1_dp,l1_wt=1.1_dp)
    if (result%status/=1) error stop 'Expected invalid l1_wt'
    result=elastic_net_fit(y,x,'poisson',exposure=[1.0_dp,-1.0_dp,1.0_dp,1.0_dp])
    if (result%status/=1) error stop 'Expected invalid exposure'
    result=elastic_net_fit(y,x,'unknown')
    if (result%status/=1) error stop 'Expected invalid family'
    result=elastic_net_fit(y,x,'binomial',alpha_vector=[0.1_dp])
    if (result%status/=1) error stop 'Expected invalid alpha vector length'
    print '(a,i0,a,i0,a,es13.5)', 'PASS elastic-net: ',ncases,' cases, ',comparisons, &
                                     ' comparisons, max scaled discrepancy ',maxerr
end program test_elastic_net
