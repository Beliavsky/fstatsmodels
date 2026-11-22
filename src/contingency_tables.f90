! SPDX-License-Identifier: MIT
! Independent Fortran 2008 implementation of statsmodels.stats.contingency_tables.
! Statistics are for independent categorical counts; McNemar and Cochran Q
! instead analyze paired / repeated binary outcomes.
module statsmodels_contingency_tables
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.4142135623730950488_dp
    real(dp), parameter :: tiny_frac = 1.0e-300_dp

    public :: contingency_test_results, table2x2_results, stratified_table_results
    public :: table2x2, stratified_table, mcnemar, cochrans_q
    public :: squaretable_symmetry, squaretable_homogeneity

    type :: contingency_test_results
        !! Chi-squared or exact binomial result with validation status.
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: statistic = 0.0_dp
        real(dp) :: pvalue = 1.0_dp
        integer :: df = 0
    end type contingency_test_results

    type :: table2x2_results
        !! Odds/risk ratio inference and Pearson chi-squared independence test.
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: table(2,2) = 0.0_dp
        real(dp) :: oddsratio = 0.0_dp
        real(dp) :: log_oddsratio = 0.0_dp
        real(dp) :: log_oddsratio_se = 0.0_dp
        real(dp) :: oddsratio_pvalue = 1.0_dp
        real(dp) :: oddsratio_confint(2) = 0.0_dp
        real(dp) :: riskratio = 0.0_dp
        real(dp) :: log_riskratio = 0.0_dp
        real(dp) :: log_riskratio_se = 0.0_dp
        real(dp) :: riskratio_pvalue = 1.0_dp
        real(dp) :: riskratio_confint(2) = 0.0_dp
        real(dp) :: nominal_chi2 = 0.0_dp
        real(dp) :: nominal_pvalue = 1.0_dp
    end type table2x2_results

    type :: stratified_table_results
        !! Mantel-Haenszel pooled ratios, Robins-Breslow-Greenland SE,
        !! CMH null-odds and Breslow-Day (with optional Tarone correction).
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        integer :: k = 0
        real(dp) :: oddsratio_pooled = 0.0_dp
        real(dp) :: logodds_pooled = 0.0_dp
        real(dp) :: logodds_pooled_se = 0.0_dp
        real(dp) :: oddsratio_pooled_confint(2) = 0.0_dp
        real(dp) :: riskratio_pooled = 0.0_dp
        real(dp) :: null_odds_statistic = 0.0_dp
        real(dp) :: null_odds_pvalue = 1.0_dp
        real(dp) :: null_odds_corrected_statistic = 0.0_dp
        real(dp) :: null_odds_corrected_pvalue = 1.0_dp
        real(dp) :: equal_odds_statistic = 0.0_dp
        real(dp) :: equal_odds_pvalue = 1.0_dp
        real(dp) :: tarone_statistic = 0.0_dp
        real(dp) :: tarone_pvalue = 1.0_dp
        real(dp), allocatable :: corrected_tables(:,:,:)
    end type stratified_table_results

contains

    function table2x2(table, alpha, shift_zeros) result(res)
        !! Analyze independent 2x2 counts: [[a,b],[c,d]], exposure in rows.
        real(dp), intent(in) :: table(2,2)          !! Nonnegative cell counts
        real(dp), intent(in), optional :: alpha   !! CI tail probability, default 0.05
        logical, intent(in), optional :: shift_zeros !! Replace each zero by 0.5 (default true)
        type(table2x2_results) :: res
        real(dp) :: a,b,c,d,n,critical,tail,r1,r2,expected,chi
        real(dp) :: ci_log(2), ci_risk_log(2), t(2,2)
        integer :: i,j
        logical :: shift
        shift=.true.
        if (present(shift_zeros)) shift=shift_zeros
        tail=0.05_dp
        if (present(alpha)) tail=alpha
        if (.not. all(ieee_is_finite(table))) then
            res%message='Table cells must be finite'
            return
        end if
        if (any(table<0.0_dp) .or. .not. ieee_is_finite(tail) .or. tail<=0.0_dp .or. tail>=1.0_dp) then
            res%message='Cell counts must be nonnegative and alpha in (0,1)'
            return
        end if
        t=table
        if (shift) where(t<=0.0_dp) t=0.5_dp
        if (any(t<=0.0_dp)) then
            res%message='Zero cells require shift_zeros=.true. for log ratio inference'
            return
        end if
        res%table=t
        a=t(1,1); b=t(1,2); c=t(2,1); d=t(2,2)
        n=a+b+c+d
        r1=a+b; r2=c+d
        if (.not. ieee_is_finite(n) .or. n<=1.0_dp) then
            res%message='Need positive finite total count greater than one'
            return
        end if
        critical=normal_isf(tail/2.0_dp)
        res%oddsratio=a*d/(b*c)
        res%log_oddsratio=log(a)+log(d)-log(b)-log(c)
        res%log_oddsratio_se=sqrt(1.0_dp/a+1.0_dp/b+1.0_dp/c+1.0_dp/d)
        res%oddsratio_pvalue=erfc(abs(res%log_oddsratio)/res%log_oddsratio_se/sqrt_two)
        ci_log=res%log_oddsratio+critical*res%log_oddsratio_se*[-1.0_dp,1.0_dp]
        res%oddsratio_confint=exp(ci_log)
        res%riskratio=(a/r1)/(c/r2)
        res%log_riskratio=log(res%riskratio)
        res%log_riskratio_se=sqrt(1.0_dp/a-1.0_dp/r1+1.0_dp/c-1.0_dp/r2)
        res%riskratio_pvalue=erfc(abs(res%log_riskratio)/res%log_riskratio_se/sqrt_two)
        ci_risk_log=res%log_riskratio+critical*res%log_riskratio_se*[-1.0_dp,1.0_dp]
        res%riskratio_confint=exp(ci_risk_log)
        chi=0.0_dp
        do j=1,2
            do i=1,2
                expected=sum(t(i,:))*sum(t(:,j))/n
                chi=chi+(t(i,j)-expected)**2/expected
            end do
        end do
        res%nominal_chi2=chi
        res%nominal_pvalue=chi2_sf(chi,1)
        if (.not. all(ieee_is_finite([res%oddsratio,res%oddsratio_confint,res%riskratio, &
            res%riskratio_confint,res%nominal_chi2]))) then
            res%message='Nonfinite results (very large or imbalanced counts)'
            return
        end if
        res%status=0
        res%message='OK'
    end function table2x2

    function stratified_table(tables, alpha, shift_zeros) result(res)
        !! Pool independent 2x2xk tables and test common and null odds ratios.
        real(dp), intent(in) :: tables(:,:,:)          !! Counts, shape (2,2,k), k>=2
        real(dp), intent(in), optional :: alpha      !! CI tail probability, default 0.05
        logical, intent(in), optional :: shift_zeros !! Add 0.5 to *all 4* cells of zero strata
        type(stratified_table_results) :: res
        integer :: k, i
        real(dp) :: tail, r, a,b,c,d,apb,apc,bpd,cpd,apd,n,adns,bcns, &
            sum_rr_num,sum_rr_den,mid,critical,variance,denom, &
            numerator, e, v, sumdev, sumvar, sta, stcorr, &
            w1, w2, w3, exp_diff, lower_e, upper_e
        real(dp), allocatable :: t(:,:,:)
        if (size(tables,1)/=2 .or. size(tables,2)/=2) then
            res%message='Expected 2x2xk input array'
            return
        end if
        k=size(tables,3)
        res%k=k
        if (k<2) then
            res%message='At least 2 strata required for odds homogeneity test'
            return
        end if
        if (.not. all(ieee_is_finite(tables)) .or. any(tables<0.0_dp)) then
            res%message='Counts must be finite and nonnegative'
            return
        end if
        tail=0.05_dp
        if (present(alpha)) tail=alpha
        if (.not. ieee_is_finite(tail) .or. tail<=0.0_dp .or. tail>=1.0_dp) then
            res%message='alpha must be in (0,1)'
            return
        end if
        t=tables
        if (present(shift_zeros)) then
            if (shift_zeros) then
                do i=1,k
                    if (any(t(:,:,i)<=0.0_dp)) t(:,:,i)=t(:,:,i)+0.5_dp
                end do
            end if
        end if
        allocate(res%corrected_tables(2,2,k))
        res%corrected_tables=t
        adns=0.0_dp; bcns=0.0_dp; sum_rr_num=0.0_dp; sum_rr_den=0.0_dp
        w1=0.0_dp; w2=0.0_dp; w3=0.0_dp
        numerator=0.0_dp; denom=0.0_dp
        do i=1,k
            a=t(1,1,i); b=t(1,2,i); c=t(2,1,i); d=t(2,2,i)
            n=a+b+c+d
            apb=a+b; apc=a+c; bpd=b+d; cpd=c+d; apd=a+d
            if (n<=1.0_dp .or. min(apb,apc,bpd,cpd)<=0.0_dp) then
                res%message='Every stratum needs n>1 and positive row/column margins'
                return
            end if
            adns=adns+a*d/n
            bcns=bcns+b*c/n
            sum_rr_num=sum_rr_num+a*cpd/n
            sum_rr_den=sum_rr_den+c*apb/n
            w1=w1+apd*a*d/n**2
            mid=apd*b*c/n**2+(1.0_dp-apd/n)*a*d/n
            w2=w2+mid
            w3=w3+(1.0_dp-apd/n)*b*c/n
            numerator=numerator+a-apb*apc/n
            denom=denom+apb*apc*bpd*cpd/(n*n*(n-1.0_dp))
        end do
        if (adns<=0.0_dp .or. bcns<=0.0_dp .or. sum_rr_den<=0.0_dp .or. denom<=0.0_dp) then
            res%message='Pooled odds/risk ratios or CMH variance not identifiable'
            return
        end if
        res%oddsratio_pooled=adns/bcns
        res%logodds_pooled=log(res%oddsratio_pooled)
        res%riskratio_pooled=sum_rr_num/sum_rr_den
        variance=0.5_dp*(w1/adns**2+w2/(adns*bcns)+w3/bcns**2)
        if (variance<=0.0_dp) then
            res%message='Nonpositive pooled log-odds variance'
            return
        end if
        res%logodds_pooled_se=sqrt(variance)
        critical=normal_isf(tail/2.0_dp)
        res%oddsratio_pooled_confint=exp(res%logodds_pooled+ &
            [-1.0_dp,1.0_dp]*critical*res%logodds_pooled_se)
        res%null_odds_statistic=numerator**2/denom
        res%null_odds_pvalue=chi2_sf(res%null_odds_statistic,1)
        res%null_odds_corrected_statistic=(abs(numerator)-0.5_dp)**2/denom
        res%null_odds_corrected_pvalue=chi2_sf(res%null_odds_corrected_statistic,1)
        r=res%oddsratio_pooled
        sta=0.0_dp; sumdev=0.0_dp; sumvar=0.0_dp
        do i=1,k
            a=t(1,1,i); b=t(1,2,i); c=t(2,1,i); d=t(2,2,i)
            apb=a+b; apc=a+c; n=a+b+c+d
            lower_e=max(0.0_dp,apb+apc-n)
            upper_e=min(apb,apc)
            e=expected_a_given_odds(apb,apc,n,r)
            if (e<=lower_e .or. e>=upper_e) then
                res%message='Degenerate fitted stratum in Breslow-Day test'
                return
            end if
            v=1.0_dp/(1.0_dp/e+1.0_dp/(apc-e)+1.0_dp/(apb-e)+ &
                1.0_dp/(n-apb-apc+e))
            if (v<=0.0_dp .or. .not. ieee_is_finite(v)) then
                res%message='Nonpositive Breslow-Day fitted variance'
                return
            end if
            exp_diff=a-e
            sta=sta+exp_diff**2/v
            sumdev=sumdev+exp_diff
            sumvar=sumvar+v
        end do
        stcorr=sta-sumdev**2/sumvar
        res%equal_odds_statistic=sta
        res%equal_odds_pvalue=chi2_sf(sta,k-1)
        res%tarone_statistic=max(0.0_dp,stcorr)
        res%tarone_pvalue=chi2_sf(res%tarone_statistic,k-1)
        if (.not. all(ieee_is_finite([res%oddsratio_pooled,res%logodds_pooled_se, &
            res%riskratio_pooled,res%equal_odds_statistic,res%tarone_statistic]))) then
            res%message='Nonfinite pooled statistic'
            return
        end if
        res%status=0
        res%message='OK'
    end function stratified_table

    pure function expected_a_given_odds(row1, col1, n, odds) result(e)
        !! Solve noncentral-hypergeometric moment equation by monotone bisection.
        real(dp), intent(in) :: row1, col1, n, odds
        real(dp) :: e,lo,hi,mid,part
        integer :: j
        lo=max(0.0_dp,row1+col1-n)
        hi=min(row1,col1)
        do j=1,85
            mid=0.5_dp*(lo+hi)
            part=mid*(n-row1-col1+mid)-odds*(row1-mid)*(col1-mid)
            if (part>0.0_dp) then
                hi=mid
            else
                lo=mid
            end if
        end do
        e=0.5_dp*(lo+hi)
    end function expected_a_given_odds

    function mcnemar(table, exact, correction) result(res)
        !! Paired 2x2 McNemar test: default exact two-sided binomial, else chi2.
        real(dp), intent(in) :: table(2,2)             !! Matched-pair 2x2 counts
        logical, intent(in), optional :: exact       !! Exact binomial, default true
        logical, intent(in), optional :: correction  !! Chi-square continuity correction, default true
        type(contingency_test_results) :: res
        real(dp) :: b,c,n,minbc,corr
        integer :: nn, nk
        logical :: isexact, iscorrected
        isexact=.true.
        if (present(exact)) isexact=exact
        iscorrected=.true.
        if (present(correction)) iscorrected=correction
        if (.not. all(ieee_is_finite(table)) .or. any(table<0.0_dp)) then
            res%message='Counts must be finite and nonnegative'
            return
        end if
        b=table(1,2); c=table(2,1)
        n=b+c
        if (n<=0.0_dp) then
            res%message='No discordant observations: chi-square undefined'
            return
        end if
        res%df=1
        if (isexact) then
            if (n>real(huge(nn),dp) .or. abs(b-anint(b))>0.0_dp .or. abs(c-anint(c))>0.0_dp) then
                res%message='Exact McNemar test requires integer discordant counts'
                return
            end if
            nn=nint(n); nk=nint(min(b,c))
            minbc=real(nk,dp)
            res%statistic=minbc
            res%pvalue=min(1.0_dp,2.0_dp*binom_half_cdf(nk,nn))
        else
            corr=0.0_dp
            if (iscorrected) corr=1.0_dp
            res%statistic=(abs(b-c)-corr)**2/n
            res%pvalue=chi2_sf(res%statistic,1)
        end if
        res%status=0
        res%message='OK'
    end function mcnemar

    function cochrans_q(data) result(res)
        !! Cochran Q for N matched subjects and k>=2 binary repeated outcomes.
        real(dp), intent(in) :: data(:,:)           !! Entries must be 0 or 1, shape (N,k)
        type(contingency_test_results) :: res
        integer :: n, k
        real(dp) :: sum_success, num, den
        real(dp), allocatable :: row(:), col(:)
        n=size(data,1); k=size(data,2)
        if (n<1 .or. k<2) then
            res%message='Need N>=1 subjects and k>=2 treatments'
            return
        end if
        if (.not. all(ieee_is_finite(data))) then
            res%message='Missing or nonfinite binary outcomes'
            return
        end if
        if (any(data<0.0_dp .or. data>1.0_dp .or. abs(data-anint(data))>0.0_dp)) then
            res%message='Data must contain only 0 and 1'
            return
        end if
        row=sum(data,dim=2)
        col=sum(data,dim=1)
        sum_success=sum(row)
        num=real(k,dp)*sum(col**2)-sum_success**2
        den=real(k,dp)*sum_success-sum(row**2)
        if (den<=0.0_dp) then
            res%message='Cochran Q denominator is zero (no within-subject variation)'
            return
        end if
        res%statistic=real(k-1,dp)*num/den
        res%df=k-1
        res%pvalue=chi2_sf(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function cochrans_q

    function squaretable_symmetry(table, shift_zeros) result(res)
        !! Bowker symmetry test, kxk, df=k(k-1)/2.
        real(dp), intent(in) :: table(:,:)        !! Nonnegative square count table
        logical, intent(in), optional :: shift_zeros !! Replace individual zero cells by 0.5
        type(contingency_test_results) :: res
        real(dp), allocatable :: t(:,:)
        integer :: i,j,k
        if (.not. valid_square(table)) then
            res%message='Need a square nonnegative finite table with k>=2'
            return
        end if
        t=table
        if (present(shift_zeros)) then
            if (shift_zeros) where(t<=0.0_dp) t=0.5_dp
        else
            where(t<=0.0_dp) t=0.5_dp
        end if
        k=size(t,1)
        res%statistic=0.0_dp
        do j=2,k
            do i=1,j-1
                res%statistic=res%statistic+(t(i,j)-t(j,i))**2/ &
                    (t(i,j)+t(j,i)+1.0e-20_dp)
            end do
        end do
        res%df=k*(k-1)/2
        res%pvalue=chi2_sf(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function squaretable_symmetry

    function squaretable_homogeneity(table, method, shift_zeros) result(res)
        !! Stuart-Maxwell or Bhapkar equality of row and column margins.
        real(dp), intent(in) :: table(:,:)       !! Nonnegative square contingency counts
        character(len=*), intent(in), optional :: method !! 'stuart_maxwell' or 'bhapkar'
        logical, intent(in), optional :: shift_zeros !! Default true, individual zero cells ->0.5
        type(contingency_test_results) :: res
        real(dp), allocatable :: t(:,:),p(:,:),d(:),v(:,:),sol(:),row(:),col(:)
        real(dp) :: n
        integer :: k,i,j
        character(len=:), allocatable :: meth
        if (.not. valid_square(table)) then
            res%message='Need a square nonnegative finite table with k>=2'
            return
        end if
        meth='stuart_maxwell'
        if (present(method)) meth=trim(adjustl(lower_ascii(method)))
        if (meth/='stuart_maxwell' .and. meth/='bhapkar') then
            res%message='method must be stuart_maxwell or bhapkar'
            return
        end if
        t=table
        if (present(shift_zeros)) then
            if (shift_zeros) where(t<=0.0_dp) t=0.5_dp
        else
            where(t<=0.0_dp) t=0.5_dp
        end if
        n=sum(t)
        if (n<=0.0_dp) then
            res%message='No observations'
            return
        end if
        k=size(t,1)
        p=t/n
        row=sum(p,dim=2)
        col=sum(p,dim=1)
        d=col(:k-1)-row(:k-1)
        allocate(v(k-1,k-1),sol(k-1))
        do j=1,k-1
            do i=1,k-1
                v(i,j)=-(p(i,j)+p(j,i))
                if (meth=='bhapkar') v(i,j)=v(i,j)-d(i)*d(j)
            end do
        end do
        do i=1,k-1
            v(i,i)=row(i)+col(i)-2.0_dp*p(i,i)
            if (meth=='bhapkar') v(i,i)=v(i,i)-d(i)**2
        end do
        call dense_solve(v,d,sol,res%status)
        if (res%status/=0) then
            res%message='Covariance of marginal differences is singular'
            return
        end if
        res%statistic=n*dot_product(d,sol)
        res%df=k-1
        res%pvalue=chi2_sf(res%statistic,res%df)
        res%status=0
        res%message='OK'
    end function squaretable_homogeneity

    pure logical function valid_square(table)
        real(dp), intent(in) :: table(:,:)     !! Candidate count matrix
        valid_square=.false.
        if (size(table,1)/=size(table,2) .or. size(table,1)<2) return
        if (.not. all(ieee_is_finite(table)) .or. any(table<0.0_dp)) return
        valid_square=.true.
    end function valid_square

    subroutine dense_solve(aa, bb, xx, status)
        !! Partial-pivot Gaussian elimination on a small dense matrix.
        real(dp), intent(in) :: aa(:,:)     !! Square nonsingular coefficient matrix
        real(dp), intent(in) :: bb(:)       !! RHS vector
        real(dp), intent(out) :: xx(:)      !! Solution vector
        integer, intent(out) :: status     !! 0 successful, 2 singular/ill-conditioned
        real(dp) :: a(size(bb),size(bb)), b(size(bb)), t, pivot_scale
        integer :: n, i,j,ind
        n=size(bb)
        a=aa; b=bb; xx=0.0_dp; status=2
        pivot_scale=maxval(abs(a))
        if (pivot_scale<=0.0_dp) return
        do j=1,n
            ind=maxloc(abs(a(j:n,j)),dim=1)+j-1
            if (abs(a(ind,j))<=epsilon(1.0_dp)*pivot_scale*real(n,dp)) return
            if (ind/=j) then
                do i=j,n
                    t=a(j,i); a(j,i)=a(ind,i); a(ind,i)=t
                end do
                t=b(j); b(j)=b(ind); b(ind)=t
            end if
            do i=j+1,n
                t=a(i,j)/a(j,j)
                a(i,j:n)=a(i,j:n)-t*a(j,j:n)
                b(i)=b(i)-t*b(j)
            end do
        end do
        do i=n,1,-1
            if (abs(a(i,i))<=epsilon(1.0_dp)*pivot_scale*real(n,dp)) return
            xx(i)=(b(i)-dot_product(a(i,i+1:n),xx(i+1:n)))/a(i,i)
        end do
        status=0
    end subroutine dense_solve

    pure function lower_ascii(s) result(out)
        character(len=*), intent(in) :: s  !! Input option text
        character(len=len(s)) :: out
        integer :: i,c
        out=s
        do i=1,len(s)
            c=iachar(s(i:i))
            if (c>=iachar('A') .and. c<=iachar('Z')) out(i:i)=achar(c+32)
        end do
    end function lower_ascii

    pure function normal_isf(tail_probability) result(x)
        !! Acklam inverse-normal rational approximation, refined by erfc.
        real(dp), intent(in) :: tail_probability  !! Normal upper-tail probability
        real(dp) :: x, p,q,r,err
        real(dp), parameter :: a(6)=[-3.969683028665376e1_dp,2.209460984245205e2_dp, &
            -2.759285104469687e2_dp,1.383577518672690e2_dp,-3.066479806614716e1_dp,2.506628277459239e0_dp]
        real(dp), parameter :: b(5)=[-5.447609879822406e1_dp,1.615858368580409e2_dp, &
            -1.556989798598866e2_dp,6.680131188771972e1_dp,-1.328068155288572e1_dp]
        real(dp), parameter :: c(6)=[-7.784894002430293e-3_dp,-3.223964580411365e-1_dp, &
            -2.400758277161838e0_dp,-2.549732539343734e0_dp,4.374664141464968e0_dp,2.938163982698783e0_dp]
        real(dp), parameter :: d(4)=[7.784695709041462e-3_dp,3.224671290700398e-1_dp, &
            2.445134137142996e0_dp,3.754408661907416e0_dp]
        p=tail_probability
        if (p<=0.0_dp .or. p>=1.0_dp) then
            x=0.0_dp
            return
        end if
        if (p<0.02425_dp) then
            q=sqrt(-2.0_dp*log(p))
            x=-(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else if (p>0.97575_dp) then
            q=sqrt(-2.0_dp*log(1.0_dp-p))
            x=(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else
            q=0.5_dp-p
            r=q*q
            x=(((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
        end if
        err=0.5_dp*erfc(x/sqrt_two)-p
        if (abs(x)<36.0_dp) x=x+err*sqrt(2.0_dp*acos(-1.0_dp))*exp(x*x/2.0_dp)
    end function normal_isf

    pure function binom_half_cdf(k,n) result(v)
        !! P(Bin(n,0.5)<=k) via incomplete beta for stable large n.
        integer, intent(in) :: k    !! Number of successes
        integer, intent(in) :: n    !! Number of trials
        real(dp) :: v
        if (k>=n) then
            v=1.0_dp
        else if (k<0) then
            v=0.0_dp
        else
            v=regularized_beta(real(n-k,dp),real(k+1,dp),0.5_dp)
        end if
    end function binom_half_cdf

    pure function beta_fraction(a,b,x) result(h)
        !! Lentz continued fraction for regularized incomplete beta.
        real(dp), intent(in) :: a,b,x
        real(dp) :: h,c,d,aa,delta,qab,qam,qap
        integer :: m,m2
        qab=a+b; qap=a+1.0_dp; qam=a-1.0_dp
        c=1.0_dp
        d=1.0_dp-qab*x/qap
        if (abs(d)<tiny_frac) d=tiny_frac
        d=1.0_dp/d
        h=d
        do m=1,500
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny_frac) d=tiny_frac
            c=1.0_dp+aa/c
            if (abs(c)<tiny_frac) c=tiny_frac
            d=1.0_dp/d
            h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny_frac) d=tiny_frac
            c=1.0_dp+aa/c
            if (abs(c)<tiny_frac) c=tiny_frac
            d=1.0_dp/d
            delta=d*c
            h=h*delta
            if (abs(delta-1.0_dp)<5.0e-15_dp) exit
        end do
    end function beta_fraction

    pure function regularized_beta(a,b,x) result(v)
        real(dp), intent(in) :: a,b,x   !! Positive beta shape parameters, x in [0,1]
        real(dp) :: v,t
        if (x<=0.0_dp) then
            v=0.0_dp
        else if (x>=1.0_dp) then
            v=1.0_dp
        else
            t=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                v=t*beta_fraction(a,b,x)/a
            else
                v=1.0_dp-t*beta_fraction(b,a,1.0_dp-x)/b
            end if
            v=max(0.0_dp,min(1.0_dp,v))
        end if
    end function regularized_beta

    pure function chi2_sf(statistic,df) result(p)
        real(dp), intent(in) :: statistic  !! Nonnegative chi-squared value
        integer, intent(in) :: df         !! Positive degrees of freedom
        real(dp) :: p
        p=regularized_gamma_q(0.5_dp*real(df,dp),0.5_dp*max(0.0_dp,statistic))
    end function chi2_sf

    pure function regularized_gamma_q(a,x) result(q)
        !! Regularized upper incomplete gamma Q(a,x), no SciPy/BLAS required.
        real(dp), intent(in) :: a,x
        real(dp) :: q,term,summ,b,c,d,h,an,delta,logfac
        integer :: j
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        logfac=a*log(x)-x-log_gamma(a)
        if (x<a+1.0_dp) then
            term=1.0_dp/a
            summ=term
            do j=1,2000
                term=term*x/(a+real(j,dp))
                summ=summ+term
                if (abs(term)<abs(summ)*1.0e-15_dp) exit
            end do
            q=1.0_dp-summ*exp(logfac)
        else
            b=x+1.0_dp-a
            c=1.0_dp/tiny_frac
            d=1.0_dp/max(b,tiny_frac)
            h=d
            do j=1,2000
                an=-real(j,dp)*(real(j,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<tiny_frac) d=tiny_frac
                c=b+an/c
                if (abs(c)<tiny_frac) c=tiny_frac
                d=1.0_dp/d
                delta=d*c
                h=h*delta
                if (abs(delta-1.0_dp)<1.0e-15_dp) exit
            end do
            q=exp(logfac)*h
        end if
        q=max(0.0_dp,min(1.0_dp,q))
    end function regularized_gamma_q

end module statsmodels_contingency_tables
