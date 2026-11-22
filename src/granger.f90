! SPDX-License-Identifier: MIT
! Bivariate Granger non-causality tests, in the spirit of
! statsmodels.tsa.stattools.grangercausalitytests.
module statsmodels_granger
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_incomplete_beta, only : betainc
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    implicit none
    private
    integer, parameter :: dp=real64
    public :: grangercausalitytests, granger_lag_results, granger_tests_results

    type :: granger_lag_results
        !! Second column Granger-causes first column: four tests of the same null.
        real(dp) :: ssr_ftest=0.0_dp             !! SSR-based F statistic
        real(dp) :: ssr_ftest_pvalue=1.0_dp      !! F(df_num,df_denom) survival probability
        real(dp) :: ssr_chi2test=0.0_dp          !! SSR-based chi-square statistic
        real(dp) :: ssr_chi2test_pvalue=1.0_dp   !! chi-square(df_num) survival probability
        real(dp) :: lrtest=0.0_dp                !! Gaussian likelihood ratio statistic
        real(dp) :: lrtest_pvalue=1.0_dp         !! chi-square(df_num) survival probability
        real(dp) :: params_ftest=0.0_dp          !! Wald F for excluded lag coefficients
        real(dp) :: params_ftest_pvalue=1.0_dp   !! F(df_num,df_denom) survival probability
        real(dp) :: ssr_restricted=0.0_dp        !! SSR from own-lag regression
        real(dp) :: ssr_unrestricted=0.0_dp      !! SSR from both-variable-lag regression
        real(dp) :: llf_restricted=0.0_dp        !! Gaussian log likelihood, restricted
        real(dp) :: llf_unrestricted=0.0_dp      !! Gaussian log likelihood, unrestricted
        integer :: lag=0                       !! lag length in both regressions
        integer :: nobs=0                      !! usable observations, n-lag
        integer :: df_num=0                    !! restrictions, normally lag
        integer :: df_denom=0                  !! unrestricted residual degrees of freedom
        integer :: rank_restricted=0           !! rank of first regression design
        integer :: rank_unrestricted=0         !! rank of full regression design
        integer :: status=3                    !! 0=OK, 1=invalid, 2=infeasible, 3=not requested
        character(len=160) :: message='Not requested'
    end type granger_lag_results

    type :: granger_tests_results
        !! Access tests by their one-based lag: result%tests(lag), 1:maxlag.
        type(granger_lag_results), allocatable :: tests(:) !! result for each possible lag
        integer, allocatable :: requested_lags(:)        !! requested lag numbers, in input order
        integer :: maxlag=0                    !! largest requested lag
        integer :: nobs=0                      !! original sample size
        integer :: status=1                    !! 0=all valid, 1=bad input, 2=any infeasible
        logical :: addconst=.true.             !! include an intercept in both regressions
        character(len=160) :: message='Not evaluated'
    end type granger_tests_results

    interface grangercausalitytests
        module procedure grangercausalitytests_maxlag, grangercausalitytests_lags
    end interface grangercausalitytests

contains

    function grangercausalitytests_maxlag(x,maxlag,addconst) result(out)
        !! Test each lag from 1 to maxlag; x(:,2) predicts x(:,1).
        real(dp), intent(in) :: x(:,:)             !! observed data, shape (n,2)
        integer, intent(in) :: maxlag              !! positive highest lag
        logical, intent(in), optional :: addconst  !! include intercept, default true
        type(granger_tests_results) :: out         !! four test statistics at each lag
        integer, allocatable :: lags(:)
        integer :: i
        if (maxlag<1) then
            out%nobs=size(x,1)
            out%message='Maximum lag must be positive'
            return
        end if
        allocate(lags(maxlag))
        lags=[(i,i=1,maxlag)]
        out=grangercausalitytests_lags(x,lags,addconst)
    end function grangercausalitytests_maxlag

    function grangercausalitytests_lags(x,maxlag,addconst) result(out)
        !! Test only selected positive lag orders. Results are indexed by lag, not list position.
        real(dp), intent(in) :: x(:,:)             !! observed bivariate data (n,2)
        integer, intent(in) :: maxlag(:)             !! nonempty list of positive lag orders
        logical, intent(in), optional :: addconst  !! add intercept, default true
        type(granger_tests_results) :: out         !! test matrices with status metadata
        integer :: n,pmax,j,lag,nconstant
        logical :: intercept

        n=size(x,1)
        out%nobs=n
        out%message='Expected a bivariate (n,2) matrix and nonempty positive lag list'
        if (size(x,2)/=2 .or. size(maxlag)==0) return
        if (any(maxlag<=0)) return
        pmax=maxval(maxlag)
        intercept=.true.
        if (present(addconst)) intercept=addconst
        out%addconst=intercept
        nconstant=0
        if (intercept) nconstant=1
        out%message='Insufficient observations: require n>3*maxlag+int(addconst)'
        if (n<=3*pmax+nconstant) return
        out%message='Series must contain only finite observations'
        if (.not.all(ieee_is_finite(x))) return
        out%maxlag=pmax
        out%requested_lags=maxlag
        allocate(out%tests(pmax))
        out%status=0
        out%message='OK'
        do j=1,size(maxlag)
            lag=maxlag(j)
            if (out%tests(lag)%status==0) cycle
            out%tests(lag)=evaluate_lag(x,lag,intercept)
            if (out%tests(lag)%status/=0) then
                out%status=2
                out%message='At least one lag test is infeasible'
            end if
        end do
    end function grangercausalitytests_lags

    function evaluate_lag(x,lag,intercept) result(out)
        !! Regress x1_t on its own lags, then add lagged x2 and test their joint exclusion.
        real(dp), intent(in) :: x(:,:)       !! finite array, (n,2)
        integer, intent(in) :: lag           !! tested lag p >= 1
        logical, intent(in) :: intercept    !! include trailing constant column
        type(granger_lag_results) :: out    !! four Granger test results
        type(regression_results) :: restricted, unrestricted
        type(hypothesis_results) :: wald
        real(dp), allocatable :: yy(:), own(:,:), joint(:,:), restriction(:,:)
        real(dp) :: change, fstat, chi2stat, lrstat, tss, an, bn
        integer :: n,m,nconst,t,j,k

        n=size(x,1)
        m=n-lag
        nconst=0
        if (intercept) nconst=1
        out%lag=lag
        out%nobs=m
        out%df_num=lag
        out%df_denom=m-(2*lag+nconst)
        out%status=2
        out%message='Unable to fit unrestricted/restricted lag regressions'
        allocate(yy(m),own(m,lag+nconst),joint(m,2*lag+nconst))
        do t=1,m
            yy(t)=x(t+lag,1)
            do j=1,lag
                own(t,j)=x(t+lag-j,1)
                joint(t,j)=own(t,j)
                joint(t,lag+j)=x(t+lag-j,2)
            end do
        end do
        if (intercept) then
            own(:,lag+1)=1.0_dp
            joint(:,2*lag+1)=1.0_dp
        end if
        ! Explicitly reject lagged constant series, as in statsmodels.
        out%message='A lagged predictor is constant and Granger testing is infeasible'
        do k=1,2*lag
            if (all(joint(:,k)==joint(1,k))) return
        end do
        restricted=ols(yy,own,add_intercept=.false.)
        unrestricted=ols(yy,joint,add_intercept=.false.)
        out%message='OLS failed, rank deficient, or has no residual degrees of freedom'
        if (restricted%status/=0 .or. unrestricted%status/=0) return
        out%rank_restricted=restricted%rank
        out%rank_unrestricted=unrestricted%rank
        if (restricted%rank/=size(own,2)) return
        if (unrestricted%rank/=size(joint,2)) return
        if (unrestricted%df_resid<=0) return
        out%ssr_restricted=restricted%ssr
        out%ssr_unrestricted=unrestricted%ssr
        out%llf_restricted=restricted%llf
        out%llf_unrestricted=unrestricted%llf
        out%df_denom=unrestricted%df_resid
        out%message='Perfect or nearly perfect unrestricted regression fit'
        if (unrestricted%ssr<=0.0_dp) return
        if (unrestricted%k_constant/=0) then
            tss=unrestricted%centered_tss
        else
            tss=sum(yy**2)
        end if
        if (tss<=0.0_dp) return
        if (unrestricted%ssr/tss<epsilon(1.0_dp)) return

        change=restricted%ssr-unrestricted%ssr
        fstat=(change/unrestricted%ssr)*real(out%df_denom,dp)/real(lag,dp)
        chi2stat=(change/unrestricted%ssr)*real(m,dp)
        lrstat=-2.0_dp*(restricted%llf-unrestricted%llf)
        out%ssr_ftest=fstat
        out%ssr_chi2test=chi2stat
        out%lrtest=lrstat
        an=real(lag,dp)
        bn=real(out%df_denom,dp)
        out%ssr_ftest_pvalue=betainc(0.5_dp*bn,0.5_dp*an, &
            1.0_dp/(1.0_dp+(an/bn)*max(fstat,0.0_dp)))
        out%ssr_chi2test_pvalue=gammaincc(0.5_dp*an,0.5_dp*max(chi2stat,0.0_dp))
        out%lrtest_pvalue=gammaincc(0.5_dp*an,0.5_dp*max(lrstat,0.0_dp))

        allocate(restriction(lag,2*lag+nconst))
        restriction=0.0_dp
        do j=1,lag
            restriction(j,lag+j)=1.0_dp
        end do
        wald=unrestricted%f_test(restriction)
        out%message='Joint parameter restriction F test failed'
        if (wald%status/=0) return
        out%params_ftest=wald%statistic
        out%params_ftest_pvalue=wald%pvalue
        out%status=0
        out%message='OK'
    end function evaluate_lag

end module statsmodels_granger
