! SPDX-License-Identifier: MIT
! Compare against explicit conditional outcome enumeration and independent optimization.
program test_conditional_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: conditional_logit_fit_regularized, conditional_poisson_fit_regularized, &
        conditional_mnlogit_fit_regularized, conditional_results, conditional_mnlogit_results, &
        conditional_enet_result, conditional_logit_fit, conditional_poisson_fit, conditional_mnlogit_fit
    implicit none
    integer, parameter :: dp=real64
    integer :: ncases,model,n,p,k,d,irefit,used,scalar,i,j,ic,u,ios,checks
    integer, allocatable :: y(:),groups(:)
    real(dp), allocatable :: x(:,:),off(:),a(:),start(:),b(:),final(:),cov(:,:),pred(:,:),got(:,:)
    real(dp) :: rho,ll,obj,llfinal,maxerr
    character(len=512) :: path
    type(conditional_results) :: fit,other,plain
    type(conditional_mnlogit_results) :: mn,mnother,mnplain
    type(conditional_enet_result) :: reg
    checks=0
    maxerr=0.0_dp
    path='test/fixtures/conditional_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing conditional regularization reference data'
    read(u,*) ncases
    do ic=1,ncases
        read(u,*) model,n,p,k,irefit,used,scalar
        d=p
        if (model==3) d=p*(k-1)
        allocate(y(n),groups(n),x(n,p),off(n),a(d),start(d),b(d),final(d),cov(d,d))
        j=1
        if (model==3) j=k
        allocate(pred(n,j),got(n,j))
        read(u,*) rho,ll,obj,llfinal
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) y(i),groups(i),off(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) final
        read(u,*) cov
        read(u,*) pred
        select case(model)
        case(1)
            if (scalar==1) then
                fit=conditional_logit_fit_regularized(y,x,groups,alpha=a(1),l1_wt=rho, &
                    offset=off,start_params=start,refit=irefit==1)
            else
                fit=conditional_logit_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho, &
                    offset=off,start_params=start,refit=irefit==1)
            end if
            call check(fit%status==0,trim(fit%message))
            reg=fit%regularization
            call check(fit%nobs_used==used,'logit informative observations')
            call compare(fit%params,final,4.0e-7_dp,'logit public params')
            call check(fit%converged,'logit public converged')
            got(:,1)=fit%fittedvalues
        case(2)
            if (scalar==1) then
                fit=conditional_poisson_fit_regularized(y,x,groups,alpha=a(1),l1_wt=rho, &
                    offset=off,start_params=start,refit=irefit==1)
            else
                fit=conditional_poisson_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho, &
                    offset=off,start_params=start,refit=irefit==1)
            end if
            call check(fit%status==0,trim(fit%message))
            reg=fit%regularization
            call check(fit%nobs_used==used,'Poisson informative observations')
            call compare(fit%params,final,4.0e-7_dp,'Poisson public params')
            call check(fit%converged,'Poisson public converged')
            got(:,1)=fit%fittedvalues
        case(3)
            if (scalar==1) then
                mn=conditional_mnlogit_fit_regularized(y,x,groups,alpha=a(1),l1_wt=rho, &
                    start_params=start,refit=irefit==1)
            else
                mn=conditional_mnlogit_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho, &
                    start_params=start,refit=irefit==1)
            end if
            call check(mn%status==0,trim(mn%message))
            reg=mn%regularization
            call check(mn%nobs_used==used,'MNLogit informative observations')
            call check(all(shape(mn%params)==[p,k-1]),'MNLogit coefficient shape')
            call compare(reshape(mn%params,[d]),final,4.0e-7_dp,'MNLogit public params')
            call check(mn%converged,'MNLogit public converged')
            got=mn%fitted_probabilities
        case default
            error stop 'Unknown model'
        end select
        call compare(reg%penalized_params,b,4.0e-7_dp,'penalized coefficients')
        call compare(reg%params,final,4.0e-7_dp,'final coefficients')
        call compare(reg%alpha,a,1.0e-14_dp,'alpha')
        call compare([reg%penalized_llf,reg%objective,reg%llf,reg%l1_wt], &
            [ll,obj,llfinal,rho],5.0e-9_dp,'likelihood and objective')
        call check(reg%kkt_inf_norm<=1.00001e-9_dp,'full KKT residual')
        call check(reg%refitted.eqv.(irefit==1),'refit flag')
        if (rho>0.0_dp) then
            ! Unpenalized coordinates in a mixed penalty can be zero up to roundoff;
            ! require exact zeros only for coordinates with positive L1 penalty.
            do i=1,d
                if (a(i)<=0.0_dp) cycle
                call check((abs(reg%penalized_params(i))>0.0_dp).eqv.(abs(b(i))>0.0_dp),'support')
            end do
        end if
        if (irefit==1) then
            call check(allocated(reg%cov_params),'refit covariance allocated')
            call compare(reshape(reg%cov_params,[d*d]),reshape(cov,[d*d]),4.0e-7_dp,'refit covariance')
            if (model==3) then
                call compare(reshape(mn%cov_params,[d*d]),reshape(cov,[d*d]),4.0e-7_dp,'public covariance')
                call compare(reshape(mn%bse,[d]),sqrt([(cov(i,i),i=1,d)]),4.0e-7_dp,'public SE')
            else
                call compare(reshape(fit%cov_params,[d*d]),reshape(cov,[d*d]),4.0e-7_dp,'public covariance')
                call compare(fit%bse,sqrt([(cov(i,i),i=1,d)]),4.0e-7_dp,'public SE')
            end if
        else
            call check(.not.allocated(reg%cov_params),'no covariance for penalized coefficients')
            if (model==3) then
                call check(.not.allocated(mn%bse),'MNLogit no naive penalized SE')
            else
                call check(.not.allocated(fit%bse),'no naive penalized SE')
            end if
        end if
        do j=1,size(pred,2)
            do i=1,n
                if (pred(i,j)<0.0_dp) then
                    call check(ieee_is_nan(got(i,j)),'filtered group prediction is NaN')
                else
                    call compare([got(i,j)],[pred(i,j)],5.0e-7_dp,'prediction')
                end if
            end do
        end do
        ! Refit from zero on reversed rows and with renamed group identifiers.
        if (mod(ic,4)==2) then
            select case(model)
            case(1)
                other=conditional_logit_fit_regularized(y(n:1:-1),x(n:1:-1,:),-groups(n:1:-1)+73, &
                    alpha_vector=a,l1_wt=rho,offset=off(n:1:-1))
                call check(other%status==0,trim(other%message))
                call compare(other%params,b,4.0e-7_dp,'reordered logit')
            case(2)
                other=conditional_poisson_fit_regularized(y(n:1:-1),x(n:1:-1,:),-groups(n:1:-1)+73, &
                    alpha_vector=a,l1_wt=rho,offset=off(n:1:-1))
                call check(other%status==0,trim(other%message))
                call compare(other%params,b,4.0e-7_dp,'reordered Poisson')
            case(3)
                mnother=conditional_mnlogit_fit_regularized(y(n:1:-1),x(n:1:-1,:),-groups(n:1:-1)+73, &
                    alpha_vector=a,l1_wt=rho)
                call check(mnother%status==0,trim(mnother%message))
                call compare(reshape(mnother%params,[d]),b,4.0e-7_dp,'reordered MNLogit')
            end select
        end if
        ! Zero penalty recovers the ordinary fit in full-rank reference cases.
        if (mod(ic-1,16)==0) then
            select case(model)
            case(1)
                plain=conditional_logit_fit(y,x,groups,offset=off)
                other=conditional_logit_fit_regularized(y,x,groups,offset=off,refit=.true.)
                call check(plain%status==0.and.other%status==0,'ordinary logit equivalence')
                call compare(other%params,plain%params,2.0e-7_dp,'ordinary logit coefficients')
            case(2)
                plain=conditional_poisson_fit(y,x,groups,offset=off)
                other=conditional_poisson_fit_regularized(y,x,groups,offset=off,refit=.true.)
                call check(plain%status==0.and.other%status==0,'ordinary Poisson equivalence')
                call compare(other%params,plain%params,2.0e-7_dp,'ordinary Poisson coefficients')
            case(3)
                mnplain=conditional_mnlogit_fit(y,x,groups)
                mnother=conditional_mnlogit_fit_regularized(y,x,groups,refit=.true.)
                call check(mnplain%status==0.and.mnother%status==0,'ordinary MNLogit equivalence')
                call compare(reshape(mnother%params,[d]),reshape(mnplain%params,[d]),2.0e-7_dp,'ordinary MNLogit')
            end select
        end if
        if (mod(ic-1,16)==12) then
            ! Duplicate columns: ridge is identified but the unpenalized refit is not.
            select case(model)
            case(1)
                other=conditional_logit_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho, &
                    offset=off,refit=.true.)
                call check(other%status==4,'singular logit refit rejected')
                call compare(other%params,b,4.0e-7_dp,'retained ridge logit fit')
            case(2)
                other=conditional_poisson_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho, &
                    offset=off,refit=.true.)
                call check(other%status==4,'singular Poisson refit rejected')
                call compare(other%params,b,4.0e-7_dp,'retained ridge Poisson fit')
            case(3)
                mnother=conditional_mnlogit_fit_regularized(y,x,groups,alpha_vector=a,l1_wt=rho,refit=.true.)
                call check(mnother%status==4,'singular MNLogit refit rejected')
                call compare(reshape(mnother%params,[d]),b,4.0e-7_dp,'retained ridge MNLogit fit')
            end select
        end if
        print '(a,i0,a,i0,a,es12.4)', 'Case ',ic,', model ',model,', KKT ',reg%kkt_inf_norm
        deallocate(y,groups,x,off,a,start,b,final,cov,pred,got)
    end do
    close(u)
    ! Rejection of invalid parameters and no informative groups.
    x=reshape([1.0_dp,-1.0_dp,2.0_dp,0.0_dp],[4,1])
    y=[0,1,1,0]
    groups=[1,1,2,2]
    fit=conditional_logit_fit_regularized(y,x,groups,alpha=-1.0_dp)
    call check(fit%status/=0,'negative alpha')
    fit=conditional_logit_fit_regularized(y,x,groups,alpha=0.1_dp,alpha_vector=[0.1_dp])
    call check(fit%status/=0,'mutually exclusive alpha inputs')
    fit=conditional_logit_fit_regularized(y,x,groups,l1_wt=1.1_dp)
    call check(fit%status/=0,'invalid L1 weight')
    fit=conditional_logit_fit_regularized(y,x,groups,start_params=[0.0_dp,0.0_dp])
    call check(fit%status/=0,'wrong starting vector length')
    fit=conditional_logit_fit_regularized(y,x,groups,alpha_vector=[0.1_dp,0.1_dp])
    call check(fit%status/=0,'wrong penalty vector length')
    fit=conditional_logit_fit_regularized([0,0,1,1],x,groups,alpha=0.2_dp)
    call check(fit%status/=0,'all groups homogeneous')
    fit=conditional_poisson_fit_regularized([-1,1,1,0],x,groups,alpha=0.2_dp)
    call check(fit%status/=0,'negative counts')
    mn=conditional_mnlogit_fit_regularized([0,2,2,0],x,groups,alpha=0.2_dp)
    call check(mn%status/=0,'missing category')
    fit=conditional_logit_fit_regularized([1,0,1,0],x,groups,alpha=0.05_dp,l1_wt=0.0_dp,max_iter=1)
    call check(fit%status==2,'iteration limit reported')
    print '(a,i0,a,i0,a,es14.6)', 'PASS: ',ncases,' reference cases, ',checks,' checks; max scaled error ',maxerr
contains
    subroutine check(valid,label)
        logical, intent(in) :: valid
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.valid) then
            print *, 'Case ',ic,' FAILED: ',label
            error stop 'Conditional regularization validation failure'
        end if
    end subroutine check
    subroutine compare(actual,expected,tol,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'Reference shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite numerical result'
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        checks=checks+size(actual)
        maxerr=max(maxerr,err)
        if (err>tol) then
            print *, 'Case ',ic,trim(label),err,tol
            print *, 'Actual: ',actual
            print *, 'Expected: ',expected
            error stop 'Conditional regularization numerical mismatch'
        end if
    end subroutine compare
end program test_conditional_regularized
