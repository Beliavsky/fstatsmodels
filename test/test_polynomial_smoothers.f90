program test_polynomial_smoothers
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : poly_smoother_fit, kernel_smoother_fit, local_polynomial_predict, &
        local_polynomial_cv, poly_smoother_results, kernel_smoother_results, smoother_prediction, &
        smoother_success, smoother_invalid, smoother_rank_deficient, smoother_no_support
    implicit none
    type(poly_smoother_results) :: g
    type(kernel_smoother_results) :: k
    type(smoother_prediction) :: p
    character(len=20), parameter :: names(8)=[character(len=20) :: 'gaussian','uniform','triangular', &
        'epanechnikov','biweight','triweight','tricube','custom']
    character(len=512) :: path
    real(dp), allocatable :: x(:),y(:),w(:),q(:),v(:),c(:),cov(:,:),fv(:),mu(:),der(:),var(:),noise(:),lo(:),hi(:),bw(:)
    real(dp) :: h,info(3),maxerr,score,xsmall(21),ysmall(21),tinyx(21),bigx(21), xhigh(101),yhigh(101)
    integer :: unit,ng,nl,nc,i,j,n,d,m,df,ki,rb,checks
    path='test/fixtures/polynomial_smoothers_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) ng,nl,nc
    checks=0
    maxerr=0.0_dp
    do i=1,ng
        read(unit,*) n,d,m,df
        allocate(x(n),y(n),w(n),q(m),c(d+1),cov(d+1,d+1),fv(n),mu(m),der(m),var(m),lo(m),hi(m))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) w
        read(unit,*) q
        read(unit,*) info
        read(unit,*) c
        read(unit,*) cov
        read(unit,*) fv
        read(unit,*) mu
        read(unit,*) der
        read(unit,*) var
        read(unit,*) lo
        read(unit,*) hi
        g=poly_smoother_fit(x,y,d,w)
        call require(g%status==smoother_success,'global fit')
        call require(g%df_resid==df.and.g%rank==d+1,'global rank and df')
        call check([g%center,g%scale,g%sigma2],info,'global metadata')
        call check(g%coef,c,'global coefficients')
        call check(reshape(g%covariance,[(d+1)**2]),reshape(cov,[(d+1)**2]),'global covariance')
        call check(g%fittedvalues,fv,'global fitted')
        p=g%predict(q)
        call require(p%status==smoother_success,'global predict')
        call check(p%mean,mu,'global mean')
        call check(p%derivative,der,'global derivative')
        call check(p%variance,var,'global variance')
        call check(p%lower,lo,'global lower')
        call check(p%upper,hi,'global upper')
        p=g%predict()
        call check(p%mean,fv,'global training predict')
        deallocate(x,y,w,q,c,cov,fv,mu,der,var,lo,hi)
    end do
    print '(a,i0)', 'Global fits: ',ng
    do i=1,nl
        read(unit,*) n,d,m,ki,rb
        allocate(x(n),y(n),w(n),q(m),mu(m),der(m),var(m),noise(m),lo(m),hi(m))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) w
        read(unit,*) q
        read(unit,*) h
        read(unit,*) mu
        read(unit,*) der
        read(unit,*) var
        read(unit,*) noise
        read(unit,*) lo
        read(unit,*) hi
        if (ki==8) then
            p=local_polynomial_predict(x,y,q,h,d,weights=w,robust=rb==1,custom=custom_kernel)
        else
            p=local_polynomial_predict(x,y,q,h,d,names(ki),w,robust=rb==1)
        end if
        call require(p%status==smoother_success,'local predict')
        call check(p%mean,mu,'local mean')
        call check(p%derivative,der,'local derivative')
        call check(p%variance,var,'local variance')
        call check(p%noise_variance,noise,'local noise')
        call check(p%lower,lo,'local lower')
        call check(p%upper,hi,'local upper')
        if (ki==8) then
            k=kernel_smoother_fit(x,y,h,d,weights=w,robust=rb==1,custom=custom_kernel)
        else
            k=kernel_smoother_fit(x,y,h,d,names(ki),w,robust=rb==1)
        end if
        call require(k%status==smoother_success,'kernel fit')
        p=k%predict(q)
        call check(p%mean,mu,'kernel object mean')
        deallocate(x,y,w,q,mu,der,var,noise,lo,hi)
    end do
    print '(a,i0)', 'Local cases: ',nl
    do i=1,nc
        read(unit,*) n,d,m,ki
        allocate(x(n),y(n),w(n),bw(m),v(m))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) w
        read(unit,*) bw
        read(unit,*) v
        if (ki==8) then
            k=kernel_smoother_fit(x,y,degree=d,weights=w,bandwidths=bw,custom=custom_kernel)
        else
            k=kernel_smoother_fit(x,y,degree=d,kernel=names(ki),weights=w,bandwidths=bw)
        end if
        call require(k%status==smoother_success,'CV fit')
        call check(k%cv_scores,v,'CV scores')
        call check([k%bandwidth],[bw(minloc(v,dim=1))],'CV bandwidth')
        call check([k%cv_score],[minval(v)],'CV optimum')
        deallocate(x,y,w,bw,v)
    end do
    close(unit)
    print '(a,i0)', 'CV cases: ',nc
    ! Reproduction of a quadratic and stable rescaling of the x coordinates.
    xsmall=[(real(j-11,dp)/10.0_dp,j=1,21)]
    ysmall=1.0_dp+2.0_dp*xsmall+3.0_dp*xsmall*xsmall
    p=local_polynomial_predict(xsmall,ysmall,xsmall,0.65_dp,2)
    call check(p%mean,ysmall,'quadratic reproduction')
    call check(p%derivative,2.0_dp+6.0_dp*xsmall,'quadratic derivative')
    tinyx=xsmall*1.0e-140_dp
    bigx=xsmall*1.0e140_dp
    p=local_polynomial_predict(tinyx,ysmall,tinyx,0.65e-140_dp,2)
    call check(p%mean,ysmall,'tiny x scale')
    call check(p%derivative*1.0e-140_dp,2.0_dp+6.0_dp*xsmall,'tiny derivative')
    p=local_polynomial_predict(bigx,ysmall,bigx,0.65e140_dp,2)
    call check(p%mean,ysmall,'large x scale')
    call check(p%derivative*1.0e140_dp,2.0_dp+6.0_dp*xsmall,'large derivative')
    g=poly_smoother_fit(xsmall,ysmall,2)
    p=g%predict()
    call check(p%mean,ysmall,'global quadratic')
    g=poly_smoother_fit(xsmall,ysmall,2,weights=spread(1.0e100_dp,1,21))
    p=g%predict()
    call check(p%mean,ysmall,'global weight scale')
    xhigh=[(cos(acos(-1.0_dp)*real(j-1,dp)/100.0_dp),j=1,101)]
    yhigh=cos(20.0_dp*acos(xhigh))+0.5_dp*cos(8.0_dp*acos(xhigh))
    g=poly_smoother_fit(xhigh,yhigh,20)
    call require(g%status==smoother_success,'degree 20 global fit')
    call check(g%fittedvalues,yhigh,'degree 20 Chebyshev reproduction')
    p=local_polynomial_predict(xhigh,yhigh,[0.0_dp],2.0_dp,20)
    call require(p%status==smoother_success,'degree 20 local fit')
    call check(p%mean,[1.5_dp],'degree 20 local reproduction')
    g=poly_smoother_fit([1.0_dp,1.0_dp,1.0_dp],[1.0_dp,2.0_dp,3.0_dp],1)
    call require(g%status==smoother_rank_deficient,'global singular')
    p=local_polynomial_predict(xsmall,ysmall,[10.0_dp],0.1_dp,0,'uniform')
    call require(p%status==smoother_no_support.and.ieee_is_nan(p%mean(1)),'empty support')
    p=local_polynomial_predict(xsmall,ysmall,[0.0_dp],0.01_dp,2,'uniform')
    call require(p%status==smoother_rank_deficient,'local singular')
    p=local_polynomial_predict(xsmall,ysmall,[0.0_dp],0.01_dp,0,'uniform')
    call require(p%status==smoother_success.and.ieee_is_nan(p%variance(1)),'no residual degrees of freedom')
    p=local_polynomial_predict(xsmall,ysmall,[1000.0_dp],1.0_dp,0)
    call require(p%status==smoother_success.and.ieee_is_finite(p%mean(1)),'Gaussian log weights')
    p=local_polynomial_predict(xsmall,ysmall,[0.0_dp],-1.0_dp,0)
    call require(p%status==smoother_invalid,'invalid bandwidth')
    p=local_polynomial_predict(xsmall,ysmall,[0.0_dp],1.0_dp,0,custom=bad_kernel)
    call require(p%status==smoother_invalid,'invalid custom kernel')
    score=local_polynomial_cv(xsmall,ysmall,0.6_dp,2)
    call require(score<1.0e-25_dp,'quadratic CV')
    k=kernel_smoother_fit(xsmall,ysmall,degree=1)
    call require(k%status==smoother_success.and.k%bandwidth>0.0_dp,'default bandwidth grid')
    print '(a,i0,a,es12.4)', 'PASS: ',checks,' scalar checks; maximum scaled error ',maxerr
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'FAIL ',label,' case ',i
            error stop 1
        end if
    end subroutine

    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        call require(size(a)==size(b),label)
        call require(all(ieee_is_finite(a)).and.all(ieee_is_finite(b)),label)
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (err>3.0e-8_dp) print *, 'Error ',err,' for ',label, ' case ',i
        call require(err<=3.0e-8_dp,label)
        maxerr=max(maxerr,err)
        checks=checks+size(a)
    end subroutine

    function custom_kernel(u) result(w)
        real(dp), intent(in) :: u
        real(dp) :: w
        w=1.0_dp/(1.0_dp+u*u)**2
    end function

    function bad_kernel(u) result(w)
        real(dp), intent(in) :: u
        real(dp) :: w
        w=-1.0_dp-abs(u)
    end function
end program
