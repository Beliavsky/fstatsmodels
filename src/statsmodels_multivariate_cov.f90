! SPDX-License-Identifier: MIT
! Independent Fortran implementation of covariance hypothesis tests from
! statsmodels.stats.multivariate (statsmodels BSD-3-Clause).
! Inputs are unbiased (ddof=1) sample covariance estimates, not raw data.
! Uses scaled Cholesky factors and SciFort distribution tails; no BLAS/LAPACK.
module statsmodels_multivariate_cov
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_incomplete_beta, only : betainc
    implicit none
    private
    integer, parameter :: dp = real64
    public :: covariance_test_results, test_cov_oneway, test_cov_spherical
    public :: test_cov_diagonal, test_cov_blockdiagonal, test_cov

    type :: covariance_test_results
        !! Covariance hypothesis test. The primary statistic is F for Box's M,
        !! and chi-square for all one-sample tests.
        real(dp) :: statistic = 0.0_dp         !! primary F or chi-square statistic
        real(dp) :: pvalue = 1.0_dp           !! right-tail probability
        real(dp) :: df = 0.0_dp               !! chi-square df (one-sample)
        real(dp) :: statistic_base = 0.0_dp    !! uncorrected Box M log likelihood ratio
        real(dp) :: statistic_chi2 = 0.0_dp    !! Box M chi-square approximation
        real(dp) :: pvalue_chi2 = 1.0_dp      !! Box M chi-square upper tail
        real(dp) :: df_chi2 = 0.0_dp          !! Box M chi-square degrees of freedom
        real(dp) :: statistic_f = 0.0_dp      !! Box M F approximation
        real(dp) :: pvalue_f = 1.0_dp        !! Box M F upper tail
        real(dp) :: df_f(2) = 0.0_dp          !! Box M numerator and denominator df
        integer :: status = 1               !! 0 success, 1 shape, 2 covariance, 3 degenerate, 4 numerical
        character(len=180) :: message = 'Not calculated'
    end type covariance_test_results

contains

    function test_cov_oneway(cov_list, nobs_list) result(res)
        !! Box M test for equal covariance across m independent groups.
        real(dp), intent(in) :: cov_list(:,:,:)  !! unbiased group covariances (p,p,m)
        integer, intent(in) :: nobs_list(:)    !! observed group sizes (m), each > p
        type(covariance_test_results) :: res
        real(dp), allocatable :: pooled(:,:), l(:,:)
        real(dp) :: pooled_ld, corr_ld, ld, stat0, c1, c2, a1, a2, b1, b2, tmp, delta
        integer :: p,m,n,g,ng
        logical :: ok
        p = size(cov_list,1)
        m = size(cov_list,3)
        if (p < 1 .or. m < 2 .or. size(cov_list,2) /= p .or. size(nobs_list) /= m) then
            res%message = 'Require covariance array (p,p,m), m>=2, and m group sizes'
            return
        end if
        if (any(nobs_list <= p)) then
            res%message = 'Every group must have more observations than variables'
            return
        end if
        n=sum(nobs_list)
        ng=n-m
        allocate(pooled(p,p))
        pooled=0.0_dp
        stat0=0.0_dp
        c1=0.0_dp
        c2=0.0_dp
        do g=1,m
            call cholesky_cov(cov_list(:,:,g),l,ld,corr_ld,ok)
            if (.not. ok) then
                res%status=2
                res%message='Every group covariance must be finite, symmetric, positive definite'
                return
            end if
            pooled=pooled+real(nobs_list(g)-1,dp)*cov_list(:,:,g)
            stat0=stat0-real(nobs_list(g)-1,dp)*ld
            c1=c1+1.0_dp/real(nobs_list(g)-1,dp)
            c2=c2+1.0_dp/real(nobs_list(g)-1,dp)**2
        end do
        pooled=pooled/real(ng,dp)
        call cholesky_cov(pooled,l,pooled_ld,corr_ld,ok)
        if (.not. ok) then
            res%status=3
            res%message='Pooled sample covariance is not positive definite'
            return
        end if
        stat0=stat0+real(ng,dp)*pooled_ld
        c1=(c1-1.0_dp/real(ng,dp))*real(2*p*p+3*p-1,dp)/real(6*(p+1)*(m-1),dp)
        c2=(c2-1.0_dp/real(ng,dp)**2)*real((p-1)*(p+2),dp)/real(6*(m-1),dp)
        a1=real((m-1)*p*(p+1),dp)/2.0_dp
        delta=c2-c1*c1
        if (abs(delta) <= tiny(1.0_dp)) then
            res%status=4
            res%message='Box M F approximation is numerically undefined'
            return
        end if
        a2=(a1+2.0_dp)/abs(delta)
        b1=(1.0_dp-c1-a1/a2)/a1
        b2=(1.0_dp-c1+2.0_dp/a2)/a2
        if (delta > 0.0_dp) then
            res%statistic_f=b1*stat0
        else
            tmp=b2*stat0
            if (1.0_dp+tmp <= 0.0_dp) then
                res%status=4
                res%message='Box M F statistic denominator is not positive'
                return
            end if
            res%statistic_f=a2/a1*tmp/(1.0_dp+tmp)
        end if
        if (.not. ieee_is_finite(res%statistic_f) .or. a2 <= 0.0_dp) then
            res%status=4
            res%message='Box M F approximation is not finite'
            return
        end if
        res%statistic_base=stat0
        res%df_chi2=a1
        res%statistic_chi2=(1.0_dp-c1)*stat0
        res%pvalue_chi2=chi2_tail(res%statistic_chi2,a1)
        res%df_f=[a1,a2]
        res%pvalue_f=f_tail(res%statistic_f,a1,a2)
        res%statistic=res%statistic_f
        res%pvalue=res%pvalue_f
        res%status=0
        res%message='OK'
    end function test_cov_oneway

    function test_cov_spherical(cov,nobs) result(res)
        !! Bartlett-corrected likelihood-ratio test: Sigma = sigma^2 I.
        real(dp), intent(in) :: cov(:,:)   !! unbiased covariance (p,p)
        integer, intent(in) :: nobs       !! number of sample observations
        type(covariance_test_results) :: res
        real(dp), allocatable :: l(:,:)
        real(dp) :: ld,ldcorr,factor,s
        integer :: p
        logical :: ok
        p=size(cov,1)
        if (p < 2 .or. size(cov,2) /= p .or. nobs <= p) then
            res%message='Require covariance (p,p), p>=2, nobs>p'
            return
        end if
        call cholesky_cov(cov,l,ld,ldcorr,ok)
        if (.not. ok) then
            res%status=2
            res%message='Covariance must be finite, symmetric, positive definite'
            return
        end if
        s=sum_diagonal(cov)
        factor=real(nobs-1,dp)-real(2*p*p+p+2,dp)/real(6*p,dp)
        res%statistic=factor*(real(p,dp)*log(s/real(p,dp))-ld)
        res%df=real(p*(p+1),dp)/2.0_dp-1.0_dp
        res%pvalue=chi2_tail(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function test_cov_spherical

    function test_cov_diagonal(cov,nobs) result(res)
        !! Bartlett-corrected likelihood-ratio test: Sigma is diagonal.
        real(dp), intent(in) :: cov(:,:) !! unbiased covariance (p,p)
        integer, intent(in) :: nobs     !! sample count
        type(covariance_test_results) :: res
        real(dp), allocatable :: l(:,:)
        real(dp) :: ld,ldcorr
        integer :: p
        logical :: ok
        p=size(cov,1)
        if (p < 2 .or. size(cov,2) /= p .or. nobs <= p) then
            res%message='Require covariance (p,p), p>=2, nobs>p'
            return
        end if
        call cholesky_cov(cov,l,ld,ldcorr,ok)
        if (.not. ok) then
            res%status=2
            res%message='Covariance must be finite, symmetric, positive definite'
            return
        end if
        res%statistic=-(real(nobs-1,dp)-real(2*p+5,dp)/6.0_dp)*ldcorr
        res%df=real(p*(p-1),dp)/2.0_dp
        res%pvalue=chi2_tail(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function test_cov_diagonal

    function test_cov_blockdiagonal(cov,nobs,block_len) result(res)
        !! Test block-diagonal covariance against an unrestricted alternative.
        real(dp), intent(in) :: cov(:,:) !! unbiased covariance (p,p)
        integer, intent(in) :: nobs     !! sample count
        integer, intent(in) :: block_len(:) !! contiguous diagonal block dimensions; sum=p
        type(covariance_test_results) :: res
        real(dp), allocatable :: l(:,:)
        real(dp) :: ld,ldcorr,blocks_ld,a2,a3,factor
        integer :: p,j,ib,nblock
        logical :: ok
        p=size(cov,1)
        nblock=size(block_len)
        if (p < 2 .or. size(cov,2) /= p .or. nobs <= p .or. nblock < 2) then
            res%message='Require covariance (p,p), nobs>p, at least two blocks'
            return
        end if
        if (any(block_len < 1)) then
            res%message='Block lengths must be strictly positive'
            return
        end if
        if (sum(block_len) /= p) then
            res%message='Block lengths must sum to the covariance dimension'
            return
        end if
        call cholesky_cov(cov,l,ld,ldcorr,ok)
        if (.not. ok) then
            res%status=2
            res%message='Covariance must be finite, symmetric, positive definite'
            return
        end if
        blocks_ld=0.0_dp
        ib=1
        do j=1,nblock
            call cholesky_cov(cov(ib:ib+block_len(j)-1,ib:ib+block_len(j)-1),l, &
                              ldcorr,factor,ok)
            if (.not. ok) then
                res%status=3
                res%message='A diagonal covariance block is not positive definite'
                return
            end if
            blocks_ld=blocks_ld+ldcorr
            ib=ib+block_len(j)
        end do
        a2=real(p,dp)**2-sum(real(block_len,dp)**2)
        a3=real(p,dp)**3-sum(real(block_len,dp)**3)
        factor=real(nobs-1,dp)-(2.0_dp*a3+3.0_dp*a2)/(6.0_dp*a2)
        res%statistic=factor*(blocks_ld-ld)
        res%df=a2/2.0_dp
        res%pvalue=chi2_tail(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function test_cov_blockdiagonal

    function test_cov(cov,nobs,cov_null) result(res)
        !! Bartlett-corrected test against a specified positive-definite Sigma0.
        real(dp), intent(in) :: cov(:,:)      !! unbiased covariance (p,p)
        integer, intent(in) :: nobs          !! sample count
        real(dp), intent(in) :: cov_null(:,:) !! covariance under null (p,p)
        type(covariance_test_results) :: res
        real(dp), allocatable :: l(:,:),l0(:,:)
        real(dp) :: ld,ld0,ldcorr,tr,factor
        integer :: p
        logical :: ok
        p=size(cov,1)
        if (p < 1 .or. size(cov,2) /= p .or. any(shape(cov_null) /= [p,p]) .or. nobs <= p) then
            res%message='Require covariance matrices (p,p) and nobs>p'
            return
        end if
        call cholesky_cov(cov,l,ld,ldcorr,ok)
        if (.not. ok) then
            res%status=2
            res%message='Sample covariance must be finite, symmetric, positive definite'
            return
        end if
        call cholesky_cov(cov_null,l0,ld0,ldcorr,ok)
        if (.not. ok) then
            res%status=2
            res%message='Null covariance must be finite, symmetric, positive definite'
            return
        end if
        call trace_inverse_times(l0,cov,tr)
        factor=real(nobs-1,dp)*(1.0_dp-(real(2*p+1,dp)-2.0_dp/real(p+1,dp)) / &
                                (6.0_dp*real(nobs-1,dp)-1.0_dp))
        res%statistic=factor*(ld0-ld+tr-real(p,dp))
        res%df=real(p*(p+1),dp)/2.0_dp
        res%pvalue=chi2_tail(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function test_cov

    subroutine cholesky_cov(a,l,logdet,logdetcorr,ok)
        !! Diagonally scale to a correlation matrix before factoring.
        !! Returned L is the Cholesky factor of the original covariance.
        real(dp), intent(in) :: a(:,:)
        real(dp), allocatable, intent(out) :: l(:,:)
        real(dp), intent(out) :: logdet
        real(dp), intent(out) :: logdetcorr
        logical, intent(out) :: ok
        real(dp), allocatable :: diag(:)
        real(dp) :: v,scale
        integer :: p,i,j
        ok=.false.
        logdet=0.0_dp
        logdetcorr=0.0_dp
        p=size(a,1)
        if (p < 1 .or. size(a,2) /= p) return
        if (.not. all(ieee_is_finite(a))) return
        scale=maxval(abs(a))
        if (maxval(abs(a-transpose(a))) > 2.0e-10_dp*scale) return
        if (any([(a(i,i) <= 0.0_dp,i=1,p)])) return
        allocate(l(p,p),diag(p))
        diag=sqrt([(a(i,i),i=1,p)])
        l=0.0_dp
        do i=1,p
            do j=1,i
                if (i == j) then
                    v=1.0_dp
                else
                    v=a(i,j)/(diag(i)*diag(j))
                end if
                if (j > 1) v=v-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i == j) then
                    if (.not. ieee_is_finite(v) .or. v <= 0.0_dp) return
                    l(i,i)=sqrt(v)
                    logdetcorr=logdetcorr+2.0_dp*log(l(i,i))
                else
                    l(i,j)=v/l(j,j)
                end if
            end do
        end do
        logdet=logdetcorr+2.0_dp*sum(log(diag))
        if (.not. ieee_is_finite(logdet)) return
        do i=1,p
            l(i,1:i)=l(i,1:i)*diag(i)
        end do
        ok=.true.
    end subroutine cholesky_cov

    subroutine trace_inverse_times(l,b,tr)
        !! Trace(A^-1 B), with the lower Cholesky factor of A.
        real(dp), intent(in) :: l(:,:) !! lower triangular factor of A
        real(dp), intent(in) :: b(:,:) !! second symmetric matrix
        real(dp), intent(out) :: tr     !! trace(A^-1 B)
        real(dp), allocatable :: y(:),x(:)
        integer :: p,i,j,k
        p=size(l,1)
        allocate(y(p),x(p))
        tr=0.0_dp
        do j=1,p
            do i=1,p
                y(i)=(b(i,j)-dot_product(l(i,1:i-1),y(1:i-1)))/l(i,i)
            end do
            do i=p,1,-1
                x(i)=(y(i)-dot_product(l(i+1:p,i),x(i+1:p)))/l(i,i)
            end do
            tr=tr+x(j)
        end do
    end subroutine trace_inverse_times

    pure function sum_diagonal(a) result(t)
        real(dp), intent(in) :: a(:,:) !! square covariance
        real(dp) :: t
        integer :: i
        t=0.0_dp
        do i=1,size(a,1)
            t=t+a(i,i)
        end do
    end function sum_diagonal

    pure function chi2_tail(x,df) result(p)
        real(dp), intent(in) :: x    !! chi-square statistic
        real(dp), intent(in) :: df   !! degrees of freedom
        real(dp) :: p
        p=gammaincc(df/2.0_dp,max(0.0_dp,x)/2.0_dp)
    end function chi2_tail

    pure function f_tail(x,df1,df2) result(p)
        real(dp), intent(in) :: x   !! F statistic
        real(dp), intent(in) :: df1 !! numerator degrees of freedom
        real(dp), intent(in) :: df2 !! denominator degrees of freedom
        real(dp) :: p,z
        z=df2/(df2+df1*max(0.0_dp,x))
        p=betainc(df2/2.0_dp,df1/2.0_dp,z)
    end function f_tail

end module statsmodels_multivariate_cov
