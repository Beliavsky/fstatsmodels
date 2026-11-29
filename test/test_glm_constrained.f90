! SPDX-License-Identifier: MIT
program test_glm_constrained
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels, only: glm_fit_constrained, glm_constrained_results, glm_binomial, glm_poisson, glm_results
    implicit none
    integer, parameter :: dp=real64
    type(glm_constrained_results) :: fit, other
    type(glm_results) :: ordinary
    real(dp), allocatable :: y(:), x(:,:), offset(:), r(:,:), q(:), params(:), cov(:,:), mu(:)
    real(dp), allocatable :: raw(:,:), rr(:,:), qq(:), identity(:,:)
    real(dp) :: values(8), errmax=0.0_dp, a(6,2), b(6), c(2,2), d(2), o(6), invalid(6,2)
    integer :: u, cases, case_id, n,k,m,family_code,insert,rank,j,checks=0,ios
    character(len=1024) :: filename
    character(len=8) :: family
    filename='test/fixtures/glm_constrained_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open constrained GLM fixtures'
    read(u,*) cases
    do case_id=1,cases
        read(u,*) n,k,m,family_code,insert,rank
        allocate(y(n),x(n,k),offset(n),r(m,k),q(m),params(k),cov(k,k),mu(n))
        read(u,*) y
        read(u,*) x
        read(u,*) offset
        if (m>0) then
            read(u,*) r
            read(u,*) q
        end if
        read(u,*) params
        read(u,*) cov
        read(u,*) mu
        read(u,*) values
        family='poisson'
        if (family_code==1) family='binomial'
        if (insert==1) then
            raw=x(:,2:)
        else
            raw=x
        end if
        fit=glm_fit_constrained(y,raw,r,q,trim(family),add_intercept=insert==1,offset=offset)
        if (fit%status/=0) then
            print *, 'Case',case_id,trim(fit%message)
            error stop 'Constrained fit failed'
        end if
        call require(fit%converged,'Convergence flag')
        call require(fit%constraint_rank==rank,'Restriction rank')
        call require(fit%df_resid==n-k+rank,'Residual degrees of freedom')
        call require(fit%inserted_intercept.eqv.(insert==1),'Inserted intercept flag')
        call check(fit%params,params,'Parameters')
        call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'Covariance')
        call check(fit%bse,sqrt(max(0.0_dp,[(cov(j,j),j=1,k)])),'Standard errors')
        call check(fit%fittedvalues,mu,'Fitted means')
        call check(fit%resid_response,y-mu,'Residuals')
        call check(fit%predict(raw,offset),mu,'Prediction raw design')
        call check(fit%predict(x,offset),mu,'Prediction full design')
        call check([fit%llf,fit%deviance,fit%pearson_chi2,fit%aic,fit%bic_llf],values(:5),'Fit statistics')
        call require(fit%constraint_error<1.0e-12_dp,'Constraint accuracy')
        call require(size(fit%null_basis,2)==k-rank,'Null-space dimension')
        allocate(identity(k-rank,k-rank));identity=0.0_dp
        do j=1,k-rank
            identity(j,j)=1.0_dp
        end do
        call check(reshape(matmul(transpose(fit%null_basis),fit%null_basis),[(k-rank)**2]), &
            reshape(identity,[(k-rank)**2]),'Null-space orthonormality')
        deallocate(identity)
        if (rank>0) then
            call require(fit%lr_available.and.fit%lr_df==rank,'Likelihood-ratio availability')
            call check([fit%lr_statistic,fit%lr_pvalue,fit%unrestricted_llf],values(6:8),'LR statistics')
        else
            call require(.not.fit%lr_available,'No null restrictions for LR')
        end if
        do j=1,k
            if (fit%fixed_params(j)) then
                call require(abs(fit%bse(j))<tiny(1.0_dp),'Fixed coefficient SE')
                call require(ieee_is_nan(fit%zvalues(j)).and.ieee_is_nan(fit%pvalues(j)),'Fixed coefficient inference')
            else
                call check([fit%zvalues(j),fit%pvalues(j)], &
                    [params(j)/fit%bse(j),erfc(abs(params(j)/fit%bse(j))/sqrt(2.0_dp))],'Coefficient inference')
            end if
        end do
        if (m>0) then
            rr=r(m:1:-1,:); qq=q(m:1:-1)
            other=glm_fit_constrained(y,x,rr,qq,trim(family),offset=offset,lr_test=.false.)
            call require(other%status==0.and..not.other%lr_available,'Reordered restriction fit')
            call check(other%params,fit%params,'Restriction order invariance')
            call check(reshape(other%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'Covariance invariance')
            deallocate(rr,qq)
        else
            if (family_code==1) then
                ordinary=glm_binomial(y,raw,add_intercept=insert==1,offset=offset)
            else
                ordinary=glm_poisson(y,raw,add_intercept=insert==1,offset=offset)
            end if
            call require(ordinary%status==0,'Offset-only unrestricted fit')
            call check(ordinary%params,fit%params,'Unrestricted agreement')
        end if
        deallocate(y,x,offset,r,q,params,cov,mu,raw)
    end do
    close(u)
    ! A fixed model is valid even when the unrestricted intercept MLE does not exist.
    a(:,1)=1.0_dp
    a(:,2)=[-1.0_dp,-0.5_dp,0.0_dp,0.2_dp,0.5_dp,1.0_dp]
    b=0.0_dp; o=0.0_dp
    c=0.0_dp; c(1,1)=1.0_dp; c(2,2)=1.0_dp; d=[0.1_dp,0.2_dp]
    fit=glm_fit_constrained(b,a,c,d,'binomial')
    call require(fit%status==0.and..not.fit%lr_available.and.all(fit%fixed_params),'Fixed all-zero model')
    call check(fit%params,d,'Fixed parameters')
    call check(fit%fittedvalues,1.0_dp/(1.0_dp+exp(-matmul(a,d))),'Fixed means')
    call require(fit%df_resid==6,'Fully fixed model degrees of freedom')
    fit=glm_fit_constrained(b,a,c,d,'poisson')
    call require(fit%status==0.and..not.fit%lr_available,'Fixed all-zero Poisson model')
    call check(fit%fittedvalues,exp(matmul(a,d)),'Fixed Poisson means')
    c(2,:)=2.0_dp*c(1,:); d=[0.1_dp,0.3_dp]
    fit=glm_fit_constrained(b,a,c,d,'binomial')
    call require(fit%status==2,'Inconsistent dependent restrictions')
    c(2,:)=0.0_dp
    fit=glm_fit_constrained(b,a,c,d,'binomial')
    call require(fit%status==2,'Inconsistent zero restriction')
    b=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    c=0.0_dp; c(1,2)=1.0_dp; d=0.0_dp
    invalid(:,1)=1.0_dp; invalid(:,2)=1.0_dp
    fit=glm_fit_constrained(b,invalid,c,d,'binomial')
    call require(fit%status==0.and..not.fit%lr_available,'Restricted identified, unrestricted singular')
    fit=glm_fit_constrained(b,a,c,d,'binomial',offset=o(:5))
    call require(fit%status/=0,'Invalid offset shape')
    fit=glm_fit_constrained(b,a,c(:,:1),d,'poisson')
    call require(fit%status/=0,'Invalid restriction shape')
    fit=glm_fit_constrained(b,a,c,d,'gamma')
    call require(fit%status/=0,'Unsupported family')
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',cases,' reference fits; ',checks,' checks; max scaled error ',errmax
contains
    subroutine require(condition,name)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: name
        checks=checks+1
        if (.not.condition) then
            print *, 'Case ',case_id, ': ',name
            error stop 'Validation check failed'
        end if
    end subroutine
    subroutine check(actual,expected,name)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: name
        real(dp) :: error
        call require(size(actual)==size(expected),'Array shape')
        if (size(actual)==0) return
        checks=checks+size(actual)
        error=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        errmax=max(errmax,error)
        if (.not.(error<=3.0e-7_dp)) then
            print *, 'Case ',case_id,': ',name,' error=',error
            print *, 'Actual: ',actual
            print *, 'Reference: ',expected
            error stop 'Reference check failed'
        end if
    end subroutine
end program
