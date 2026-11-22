! SPDX-License-Identifier: MIT
! Independent Fortran 2008 implementation of statsmodels.stats.multitest.
! Family-wise and false-discovery rate adjustments for independent p-values.
module statsmodels_multitest
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64

    public :: multitest_results, multipletests, fdrcorrection, fdrcorrection_twostage

    type :: multitest_results
        !! Results retain the input order unless returnsorted=.true. or is_sorted=.true.
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        character(len=32) :: method = ''
        integer :: ntests = 0
        integer :: m0 = -1                         !! Estimated true-null count for two-stage FDR
        real(dp) :: alpha = 0.05_dp
        real(dp) :: alpha_sidak = 0.0_dp
        real(dp) :: alpha_bonferroni = 0.0_dp
        logical, allocatable :: reject(:)
        real(dp), allocatable :: pvalues_corrected(:)
        real(dp), allocatable :: alpha_stages(:)    !! Only populated for two-stage FDR
    end type multitest_results

contains

    function multipletests(pvalues, alpha, method, maxiter, is_sorted, returnsorted) result(res)
        !! Statsmodels-style familywise error and FDR corrections.
        real(dp), intent(in) :: pvalues(:)           !! Raw p-values, all finite and in [0,1]
        real(dp), intent(in), optional :: alpha       !! Significance threshold, default 0.05
        character(len=*), intent(in), optional :: method !! Statsmodels method or alias, default 'hs'
        integer, intent(in), optional :: maxiter      !! Two-stage FDR iterations, -1 means full
        logical, intent(in), optional :: is_sorted    !! Input already ascending (default false)
        logical, intent(in), optional :: returnsorted !! Output ascending rather than input order
        type(multitest_results) :: res
        integer :: n, i, m, j, nr, itermax, r1, rold, rnow, nzero
        integer, allocatable :: order(:)
        real(dp), allocatable :: p(:), adjusted(:), a(:), stages(:)
        logical, allocatable :: rejected(:)
        real(dp) :: tail, h, c, raw, minimum, alpha_prime, factor, nzero_real
        logical :: sorted_input, sorted_output
        character(len=:), allocatable :: meth

        n = size(pvalues)
        res%ntests = n
        tail = 0.05_dp
        if (present(alpha)) tail = alpha
        res%alpha = tail
        if (n < 1) then
            res%message = 'At least one p-value is required'
            return
        end if
        if (.not. ieee_is_finite(tail)) then
            res%message = 'alpha must be finite and in (0,1)'
            return
        end if
        if (tail <= 0.0_dp .or. tail >= 1.0_dp) then
            res%message = 'alpha must be in (0,1)'
            return
        end if
        if (.not. all(ieee_is_finite(pvalues))) then
            res%message = 'All p-values must be finite'
            return
        end if
        if (any(pvalues < 0.0_dp) .or. any(pvalues > 1.0_dp)) then
            res%message = 'All p-values must be in [0,1]'
            return
        end if
        itermax = 1
        if (present(maxiter)) itermax = maxiter
        if (itermax < -1) then
            res%message = 'maxiter must be -1 or nonnegative'
            return
        end if
        sorted_input = .false.
        if (present(is_sorted)) sorted_input = is_sorted
        sorted_output = sorted_input
        if (present(returnsorted)) sorted_output = sorted_output .or. returnsorted
        meth = 'hs'
        if (present(method)) meth = trim(to_lower(adjustl(method)))
        res%method = meth
        select case (meth)
        case ('b','bonf','bonferroni','s','sidak','hs','holm-sidak','h','holm', &
              'sh','simes-hochberg','ho','hommel', &
              'fdr_bh','fdr_i','fdr_p','fdri','fdrp', &
              'fdr_by','fdr_n','fdr_c','fdrn','fdrcorr','fdr_gbs')
            continue
        case ('fdr_tsbh','fdr_2sbh','fdr_tsbky','fdr_2sbky','fdr_twostage')
        case default
            res%message = 'Unknown multiple-testing correction method'
            return
        end select
        if (sorted_input) then
            do i=2,n
                if (pvalues(i) < pvalues(i-1)) then
                    res%message = 'is_sorted requires ascending input p-values'
                    return
                end if
            end do
        end if

        allocate(order(n),p(n),adjusted(n),rejected(n))
        if (sorted_input) then
            order = [(i,i=1,n)]
        else
            call stable_sort_index(pvalues, order)
        end if
        p = pvalues(order)
        res%alpha_sidak = sidak_adjust(tail, 1.0_dp / real(n,dp))
        res%alpha_bonferroni = tail / real(n,dp)
        rejected = .false.

        select case (meth)
        case ('b','bonf','bonferroni')
            adjusted = min(1.0_dp, real(n,dp)*p)
            rejected = p <= res%alpha_bonferroni
        case ('s','sidak')
            do i=1,n
                adjusted(i)=sidak_adjust(p(i),real(n,dp))
            end do
            rejected = p <= res%alpha_sidak
        case ('hs','holm-sidak','h','holm')
            do i=1,n
                m=n-i+1
                if (meth == 'h' .or. meth == 'holm') then
                    raw = real(m,dp)*p(i)
                else
                    raw = sidak_adjust(p(i),real(m,dp))
                end if
                if (i==1) then
                    adjusted(i)=raw
                else
                    adjusted(i)=max(adjusted(i-1),raw)
                end if
            end do
            rejected=adjusted<=tail
        case ('sh','simes-hochberg')
            do i=n,1,-1
                raw=real(n-i+1,dp)*p(i)
                if (i==n) then
                    adjusted(i)=raw
                else
                    adjusted(i)=min(adjusted(i+1),raw)
                end if
            end do
            rejected=adjusted<=tail
        case ('ho','hommel')
            a=p
            do m=n,2,-1
                minimum=huge(1.0_dp)
                do j=1,m
                    minimum=min(minimum,real(m,dp)*p(n-m+j)/real(j,dp))
                end do
                do i=n-m+1,n
                    a(i)=max(a(i),minimum)
                end do
                do i=1,n-m
                    a(i)=max(a(i),min(real(m,dp)*p(i),minimum))
                end do
            end do
            adjusted=a
            rejected=adjusted<=tail
        case ('fdr_bh','fdr_i','fdr_p','fdri','fdrp')
            call bh_adjust(p,1.0_dp,adjusted)
            nr=bh_rejections(p,tail)
            if (nr>0) rejected(:nr)=.true.
        case ('fdr_by','fdr_n','fdr_c','fdrn','fdrcorr')
            h=0.0_dp
            do i=1,n
                h=h+1.0_dp/real(i,dp)
            end do
            call bh_adjust(p,h,adjusted)
            nr=bh_rejections(p,tail/h)
            if (nr>0) rejected(:nr)=.true.
        case ('fdr_gbs')
            c=0.0_dp
            do i=1,n
                if (p(i)>=1.0_dp) then
                    raw=huge(1.0_dp)
                else
                    raw=(real(n-i+1,dp)/real(i,dp))*p(i)/(1.0_dp-p(i))
                end if
                c=max(c,raw)
                adjusted(i)=c
            end do
            do i=n-1,1,-1
                adjusted(i)=min(adjusted(i),adjusted(i+1))
            end do
            rejected=adjusted<=tail
        case ('fdr_tsbh','fdr_2sbh','fdr_tsbky','fdr_2sbky','fdr_twostage')
            factor=1.0_dp
            if (meth == 'fdr_tsbky' .or. meth == 'fdr_2sbky' .or. meth == 'fdr_twostage') &
                factor=1.0_dp+tail
            alpha_prime=tail/factor
            call bh_adjust(p,1.0_dp,adjusted)
            r1=bh_rejections(p,alpha_prime)
            rnow=r1
            nzero_real=real(n,dp)
            itermax=merge(n,itermax,itermax==-1)
            itermax=min(itermax,n)
            allocate(stages(itermax+1))
            stages(1)=alpha_prime
            j=1
            if (r1/=0 .and. r1/=n) then
                rold=r1
                do i=1,itermax
                    nzero=n-rold
                    nzero_real=real(nzero,dp)
                    j=j+1
                    stages(j)=alpha_prime*real(n,dp)/nzero_real
                    rnow=bh_rejections(p,stages(j))
                    if (i==itermax .or. rnow==rold) exit
                    if (rnow<rold) then
                        res%message='Two-stage FDR rejected count decreased unexpectedly'
                        return
                    end if
                    rold=rnow
                end do
            end if
            adjusted=adjusted*(nzero_real/real(n,dp))*factor
            res%m0=n-rnow
            res%alpha_stages=stages(:j)
            if (rnow>0) rejected(:rnow)=.true.
        end select

        adjusted=max(0.0_dp,min(1.0_dp,adjusted))
        allocate(res%pvalues_corrected(n), res%reject(n))
        if (sorted_output) then
            res%pvalues_corrected=adjusted
            res%reject=rejected
        else
            res%pvalues_corrected(order)=adjusted
            res%reject(order)=rejected
        end if
        res%status=0
        res%message='OK'
    end function multipletests

    function fdrcorrection(pvalues, alpha, method, is_sorted) result(res)
        !! Benjamini-Hochberg (indep/poscorr) or Benjamini-Yekutieli (negcorr).
        real(dp), intent(in) :: pvalues(:)           !! Raw p-values
        real(dp), intent(in), optional :: alpha       !! FDR threshold
        character(len=*), intent(in), optional :: method !! 'indep' or 'negcorr'
        logical, intent(in), optional :: is_sorted    !! Input sorted ascending
        type(multitest_results) :: res
        character(len=:), allocatable :: meth
        meth='indep'
        if (present(method)) meth=trim(to_lower(adjustl(method)))
        select case (meth)
        case ('i','indep','p','poscorr')
            res=multipletests(pvalues,alpha,method='fdr_bh',is_sorted=is_sorted)
        case ('n','negcorr')
            res=multipletests(pvalues,alpha,method='fdr_by',is_sorted=is_sorted)
        case default
            res%message='fdrcorrection method must be indep/poscorr or negcorr'
        end select
    end function fdrcorrection

    function fdrcorrection_twostage(pvalues, alpha, method, maxiter, is_sorted) result(res)
        !! Two-stage or iterated BH (method='bh') or BKY (method='bky').
        real(dp), intent(in) :: pvalues(:)           !! Raw p-values
        real(dp), intent(in), optional :: alpha       !! FDR threshold
        character(len=*), intent(in), optional :: method !! 'bh' or 'bky' (default)
        integer, intent(in), optional :: maxiter      !! -1 fully iterated, 0 or 1 etc.
        logical, intent(in), optional :: is_sorted    !! Input sorted ascending
        type(multitest_results) :: res
        character(len=:), allocatable :: meth
        meth='bky'
        if (present(method)) meth=trim(to_lower(adjustl(method)))
        select case (meth)
        case ('bky')
            res=multipletests(pvalues,alpha,method='fdr_tsbky',maxiter=maxiter,is_sorted=is_sorted)
        case ('bh')
            res=multipletests(pvalues,alpha,method='fdr_tsbh',maxiter=maxiter,is_sorted=is_sorted)
        case default
            res%message='fdrcorrection_twostage method must be bky or bh'
        end select
    end function fdrcorrection_twostage

    subroutine bh_adjust(p, factor, adjusted)
        !! Step-up correction, with BY harmonic factor when factor > 1.
        real(dp), intent(in) :: p(:)                 !! Sorted p-values
        real(dp), intent(in) :: factor               !! Multiplicative correction
        real(dp), intent(out) :: adjusted(:)         !! Monotone adjusted p-values
        integer :: i,n
        real(dp) :: raw
        n=size(p)
        do i=n,1,-1
            raw=real(n,dp)*factor*p(i)/real(i,dp)
            if (i==n) then
                adjusted(i)=raw
            else
                adjusted(i)=min(adjusted(i+1),raw)
            end if
        end do
    end subroutine bh_adjust

    pure integer function bh_rejections(p, threshold) result(nrej)
        !! Step-up rejection count, not the count of individual passing cutoffs.
        real(dp), intent(in) :: p(:)                 !! Sorted p-values
        real(dp), intent(in) :: threshold            !! FDR level
        integer :: i
        nrej=0
        do i=1,size(p)
            if (p(i)<=threshold*real(i,dp)/real(size(p),dp)) nrej=i
        end do
    end function bh_rejections

    pure real(dp) function sidak_adjust(p, power) result(adjusted)
        !! Numerically stable 1-(1-p)**power, including p=0 and p=1.
        real(dp), intent(in) :: p                    !! Probability in [0,1]
        real(dp), intent(in) :: power                !! Positive exponent
        real(dp) :: l
        if (p<=0.0_dp) then
            adjusted=0.0_dp
        else if (p>=1.0_dp) then
            adjusted=1.0_dp
        else
            l=power*log_one_minus(p)
            adjusted=-expm1_accurate(l)
        end if
    end function sidak_adjust

    pure real(dp) function log_one_minus(x) result(v)
        !! Accurate logarithm near unity without a nonstandard log1p intrinsic.
        real(dp), intent(in) :: x                    !! 0 < x < 1
        real(dp) :: t,s
        integer :: k
        if (x>=1.0e-5_dp) then
            v=log(1.0_dp-x)
        else
            t=x
            s=0.0_dp
            do k=1,8
                s=s+t/real(k,dp)
                t=t*x
            end do
            v=-s
        end if
    end function log_one_minus

    pure real(dp) function expm1_accurate(x) result(v)
        !! Accurate exp(x)-1 for small x without a nonstandard intrinsic.
        real(dp), intent(in) :: x                    !! Exponent
        real(dp) :: term
        integer :: k
        if (abs(x)>=1.0e-5_dp) then
            v=exp(x)-1.0_dp
        else
            term=x
            v=term
            do k=2,9
                term=term*x/real(k,dp)
                v=v+term
            end do
        end if
    end function expm1_accurate

    pure function to_lower(input) result(output)
        !! ASCII lowercase method and alias names.
        character(len=*), intent(in) :: input       !! Input name
        character(len=len(input)) :: output
        integer :: i,k
        output=input
        do i=1,len(input)
            k=iachar(input(i:i))
            if (k>=iachar('A') .and. k<=iachar('Z')) output(i:i)=achar(k+32)
        end do
    end function to_lower

    subroutine stable_sort_index(p, order)
        !! O(n log n) stable bottom-up mergesort of the p-value indices.
        real(dp), intent(in) :: p(:)                 !! Raw unsorted p-values
        integer, intent(out) :: order(:)            !! Ascending permutation
        integer, allocatable :: work(:)
        integer :: n,width,left,mid,last,i,j,k
        n=size(p)
        allocate(work(n))
        order=[(i,i=1,n)]
        width=1
        do while (width<n)
            do left=1,n,2*width
                mid=min(left+width-1,n)
                last=min(left+2*width-1,n)
                i=left
                j=mid+1
                do k=left,last
                    if (i>mid) then
                        work(k)=order(j)
                        j=j+1
                    else if (j>last) then
                        work(k)=order(i)
                        i=i+1
                    else if (p(order(i))<=p(order(j))) then
                        work(k)=order(i)
                        i=i+1
                    else
                        work(k)=order(j)
                        j=j+1
                    end if
                end do
            end do
            order=work
            if (width>=n/2+mod(n,2)) exit
            width=2*width
        end do
    end subroutine stable_sort_index

end module statsmodels_multitest
