! SPDX-License-Identifier: MIT
! Trimmed/Winsorized statistics and robust mean comparison.
! Independent Fortran 2008 implementation, validated against
! statsmodels.stats.robust_compare 0.14.6 and SciPy's Yuen-Welch test.
module statsmodels_robust_compare
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    use statsmodels_power, only : f_distribution_sf
    implicit none
    private
    integer, parameter :: dp=real64

    type, public :: trimmed_mean_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        integer :: nobs=0
        integer :: ntrim=0
        integer :: nobs_reduced=0
        real(dp) :: mean_trimmed=0.0_dp
        real(dp) :: mean_winsorized=0.0_dp
        real(dp) :: var_winsorized=0.0_dp
        real(dp) :: std_mean_trimmed=0.0_dp
        real(dp) :: std_mean_winsorized=0.0_dp
        real(dp), allocatable :: data_trimmed(:)
        real(dp), allocatable :: data_winsorized(:)
    end type trimmed_mean_results

    type, public :: trimmed_matrix_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        integer :: nobs_reduced=0
        real(dp), allocatable :: mean_trimmed(:)
        real(dp), allocatable :: mean_winsorized(:)
        real(dp), allocatable :: var_winsorized(:)
        real(dp), allocatable :: std_mean_trimmed(:)
        real(dp), allocatable :: std_mean_winsorized(:)
    end type trimmed_matrix_results

    type, public :: robust_test_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: statistic=0.0_dp
        real(dp) :: pvalue=1.0_dp
        real(dp) :: df=0.0_dp
        real(dp) :: estimate=0.0_dp       !! Trimmed/Winsorized mean or group difference
        real(dp) :: stderr=0.0_dp
    end type robust_test_results

    type, public :: robust_interval_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: lower=0.0_dp
        real(dp) :: upper=0.0_dp
        real(dp) :: df=0.0_dp
    end type robust_interval_results

    type, public :: robust_transform_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: center=0.0_dp
        real(dp), allocatable :: values(:)
    end type robust_transform_results

    public :: trimboth, trim_mean, trimmed_mean_stats, trimmed_mean_matrix
    public :: trimmed_mean_test, trimmed_mean_interval
    public :: yuen_welch_test, yuen_welch_interval, trimmed_paired_test
    public :: scale_transform

contains

    pure subroutine insertion_sort(x)
        real(dp), intent(inout) :: x(:)      !! Finite observations, sorted in place
        integer :: i,j
        real(dp) :: v
        do i=2,size(x)
            v=x(i)
            j=i-1
            do while(j>=1)
                if (x(j)<=v) exit
                x(j+1)=x(j)
                j=j-1
            end do
            x(j+1)=v
        end do
    end subroutine insertion_sort

    pure logical function valid_sample(x,fraction) result(ok)
        real(dp), intent(in) :: x(:)         !! Univariate sample
        real(dp), intent(in) :: fraction     !! Fraction trimmed at each end, [0,0.5)
        integer :: g
        ok=.false.
        if (size(x)<2) return
        if (.not.ieee_is_finite(fraction)) return
        if (fraction<0.0_dp .or. fraction>=0.5_dp) return
        if (.not.all(ieee_is_finite(x))) return
        g=int(fraction*real(size(x),dp))
        if (size(x)-2*g<2) return
        ok=.true.
    end function valid_sample

    pure function trimboth(data,proportiontocut) result(out)
        !! Trim an already-sorted vector, just as Python trimboth does.
        real(dp), intent(in) :: data(:)                 !! Presorted input vector
        real(dp), intent(in) :: proportiontocut         !! Fraction removed at each end
        real(dp), allocatable :: out(:)
        integer :: n,g
        n=size(data)
        if (n==0 .or. .not.ieee_is_finite(proportiontocut)) then
            allocate(out(0))
            return
        end if
        if (proportiontocut<0.0_dp .or. proportiontocut>=0.5_dp) then
            allocate(out(0))
            return
        end if
        g=int(proportiontocut*real(n,dp))
        out=data(g+1:n-g)
    end function trimboth

    pure real(dp) function trim_mean(data,proportiontocut) result(mean)
        !! Mean after sorting and removing floor(fraction*n) observations per tail.
        real(dp), intent(in) :: data(:)                  !! Unsorted sample
        real(dp), intent(in) :: proportiontocut          !! Fraction removed at each end
        real(dp), allocatable :: sorted(:)
        integer :: n,g
        mean=0.0_dp
        n=size(data)
        if (.not.valid_sample(data,proportiontocut)) return
        sorted=data
        call insertion_sort(sorted)
        g=int(proportiontocut*real(n,dp))
        mean=sum(sorted(g+1:n-g))/real(n-2*g,dp)
    end function trim_mean

    pure function trimmed_mean_stats(data,fraction) result(res)
        !! Return statsmodels TrimmedMean properties for a one-dimensional sample.
        real(dp), intent(in) :: data(:)             !! Sample observations, at least 2
        real(dp), intent(in) :: fraction            !! Fraction trimmed at each end
        type(trimmed_mean_results) :: res
        real(dp), allocatable :: sorted(:)
        integer :: n,g,h
        real(dp) :: v,mu
        if (.not.valid_sample(data,fraction)) then
            res%message='Expected finite data, at least two retained values and fraction in [0,0.5)'
            return
        end if
        n=size(data)
        g=int(fraction*real(n,dp))
        h=n-2*g
        sorted=data
        call insertion_sort(sorted)
        res%data_trimmed=sorted(g+1:n-g)
        res%data_winsorized=sorted
        if (g>0) then
            res%data_winsorized(:g)=sorted(g+1)
            res%data_winsorized(n-g+1:)=sorted(n-g)
        end if
        res%nobs=n
        res%ntrim=g
        res%nobs_reduced=h
        res%mean_trimmed=sum(res%data_trimmed)/real(h,dp)
        mu=sum(res%data_winsorized)/real(n,dp)
        res%mean_winsorized=mu
        v=sum((res%data_winsorized-mu)**2)/real(n-1,dp)
        res%var_winsorized=v
        res%std_mean_trimmed=sqrt(v/real(h,dp))*sqrt(real(n,dp)/real(h,dp))
        res%std_mean_winsorized=sqrt(v/real(n,dp))*real(n-1,dp)/real(h-1,dp)
        res%status=0
        res%message='OK'
    end function trimmed_mean_stats

    pure function trimmed_mean_matrix(data,fraction) result(res)
        !! Apply statsmodels TrimmedMean independently to columns (axis=0).
        real(dp), intent(in) :: data(:,:)          !! Observations x variables
        real(dp), intent(in) :: fraction           !! Fraction trimmed at each end
        type(trimmed_matrix_results) :: res
        type(trimmed_mean_results) :: one
        integer :: i,p
        p=size(data,2)
        if (p<1) then
            res%message='Data must contain at least one column'
            return
        end if
        allocate(res%mean_trimmed(p),res%mean_winsorized(p),res%var_winsorized(p))
        allocate(res%std_mean_trimmed(p),res%std_mean_winsorized(p))
        do i=1,p
            one=trimmed_mean_stats(data(:,i),fraction)
            if (one%status/=0) then
                res%message=one%message
                return
            end if
            res%mean_trimmed(i)=one%mean_trimmed
            res%mean_winsorized(i)=one%mean_winsorized
            res%var_winsorized(i)=one%var_winsorized
            res%std_mean_trimmed(i)=one%std_mean_trimmed
            res%std_mean_winsorized(i)=one%std_mean_winsorized
            res%nobs_reduced=one%nobs_reduced
        end do
        res%status=0
        res%message='OK'
    end function trimmed_mean_matrix

    pure integer function alternative_code(alternative) result(code)
        character(len=*), intent(in), optional :: alternative !! 'two-sided', 'larger', 'smaller'
        code=0
        if (.not.present(alternative)) return
        select case(trim(adjustl(alternative)))
        case('two-sided','2-sided','2s')
            code=0
        case('larger','l')
            code=1
        case('smaller','s')
            code=-1
        case default
            code=99
        end select
    end function alternative_code

    pure real(dp) function student_sf(x,df) result(p)
        !! Student-t upper tail from F(1,df); preserves symmetry for x<0.
        real(dp), intent(in) :: x             !! t-statistic
        real(dp), intent(in) :: df            !! Positive degrees of freedom
        real(dp) :: tail
        tail=0.5_dp*f_distribution_sf(x*x,1.0_dp,df)
        if(x>=0.0_dp) then
            p=tail
        else
            p=1.0_dp-tail
        end if
        p=min(1.0_dp,max(0.0_dp,p))
    end function student_sf

    pure real(dp) function student_isf(p,df) result(x)
        !! Quantile t such that P(T>x)=p for 0<p<=0.5.
        real(dp), intent(in) :: p             !! Right-tail probability
        real(dp), intent(in) :: df            !! Positive degrees of freedom
        real(dp) :: lo,hi,mid
        integer :: i
        if(p>=0.5_dp) then
            x=0.0_dp
            return
        end if
        lo=0.0_dp
        hi=1.0_dp
        do i=1,80
            if(student_sf(hi,df)<=p) exit
            hi=hi*2.0_dp
        end do
        do i=1,76
            mid=0.5_dp*(lo+hi)
            if(student_sf(mid,df)>p) then
                lo=mid
            else
                hi=mid
            end if
        end do
        x=0.5_dp*(lo+hi)
    end function student_isf

    pure function make_test(estimate,stderr,df,value,alternative) result(res)
        real(dp), intent(in) :: estimate      !! Estimated quantity
        real(dp), intent(in) :: stderr        !! Estimated standard error
        real(dp), intent(in) :: df            !! Reference t degrees of freedom
        real(dp), intent(in) :: value         !! Null hypothesis value
        character(len=*), intent(in), optional :: alternative !! Alternative
        type(robust_test_results) :: res
        integer :: a
        a=alternative_code(alternative)
        if (a==99 .or. .not.ieee_is_finite(value) .or. &
            .not.ieee_is_finite(stderr) .or. stderr<=0.0_dp .or. &
            .not.ieee_is_finite(df) .or. df<=0.0_dp) then
            res%message='Invalid alternative, null value, standard error or degrees of freedom'
            return
        end if
        res%estimate=estimate
        res%stderr=stderr
        res%df=df
        res%statistic=(estimate-value)/stderr
        select case(a)
        case(0)
            res%pvalue=min(1.0_dp,2.0_dp*student_sf(abs(res%statistic),df))
        case(1)
            res%pvalue=student_sf(res%statistic,df)
        case(-1)
            res%pvalue=student_sf(-res%statistic,df)
        end select
        res%status=0
        res%message='OK'
    end function make_test

    pure function make_interval(estimate,stderr,df,alpha,alternative) result(res)
        real(dp), intent(in) :: estimate       !! Estimate
        real(dp), intent(in) :: stderr         !! Standard error
        real(dp), intent(in) :: df             !! Degrees of freedom
        real(dp), intent(in) :: alpha          !! Tail significance level, 0<alpha<1
        character(len=*), intent(in), optional :: alternative !! Alternative
        type(robust_interval_results) :: res
        real(dp) :: critical
        integer :: a
        a=alternative_code(alternative)
        if (a==99 .or. .not.ieee_is_finite(alpha) .or. alpha<=0.0_dp .or. alpha>=1.0_dp &
            .or. .not.ieee_is_finite(stderr) .or. stderr<=0.0_dp .or. df<=0.0_dp) then
            res%message='Invalid alpha, alternative or estimated standard error'
            return
        end if
        if (a==0) then
            critical=student_isf(alpha*0.5_dp,df)
            res%lower=estimate-critical*stderr
            res%upper=estimate+critical*stderr
        else
            critical=student_isf(min(alpha,1.0_dp-alpha),df)
            if (alpha>0.5_dp) critical=-critical
            if (a==1) then
                res%lower=estimate-critical*stderr
                res%upper=ieee_value(0.0_dp,ieee_positive_inf)
            else
                res%lower=-ieee_value(0.0_dp,ieee_positive_inf)
                res%upper=estimate+critical*stderr
            end if
        end if
        res%df=df
        res%status=0
        res%message='OK'
    end function make_interval

    pure function trimmed_mean_test(data,fraction,value,transform,alternative) result(res)
        !! One-sample statsmodels TrimmedMean.ttest_mean.
        real(dp), intent(in) :: data(:)              !! Raw observations
        real(dp), intent(in) :: fraction             !! Trimming fraction per tail
        real(dp), intent(in), optional :: value      !! Null mean, default zero
        character(len=*), intent(in), optional :: transform !! 'trimmed' (default) or 'winsorized'
        character(len=*), intent(in), optional :: alternative !! Alternative hypothesis
        type(robust_test_results) :: res
        type(trimmed_mean_results) :: tm
        real(dp) :: v,mu,se
        character(len=20) :: method
        tm=trimmed_mean_stats(data,fraction)
        if(tm%status/=0) then
            res%message=tm%message
            return
        end if
        method='trimmed'
        if(present(transform)) method=trim(adjustl(transform))
        select case(method)
        case('trimmed')
            mu=tm%mean_trimmed
            se=tm%std_mean_trimmed
        case('winsorized')
            mu=tm%mean_winsorized
            se=tm%std_mean_winsorized
        case default
            res%message='transform must be trimmed or winsorized'
            return
        end select
        v=0.0_dp
        if(present(value)) v=value
        res=make_test(mu,se,real(tm%nobs_reduced-1,dp),v,alternative)
    end function trimmed_mean_test

    pure function trimmed_mean_interval(data,fraction,alpha,transform,alternative) result(res)
        !! Student-t interval for statsmodels trimmed or Winsorized mean.
        real(dp), intent(in) :: data(:)              !! Raw observations
        real(dp), intent(in) :: fraction             !! Trimming fraction
        real(dp), intent(in), optional :: alpha      !! Significance level, default 0.05
        character(len=*), intent(in), optional :: transform !! 'trimmed' or 'winsorized'
        character(len=*), intent(in), optional :: alternative !! Alternative hypothesis
        type(robust_interval_results) :: res
        type(trimmed_mean_results) :: tm
        real(dp) :: a,mu,se
        character(len=20) :: method
        tm=trimmed_mean_stats(data,fraction)
        if(tm%status/=0) then
            res%message=tm%message
            return
        end if
        a=0.05_dp
        if(present(alpha)) a=alpha
        method='trimmed'
        if(present(transform)) method=trim(adjustl(transform))
        select case(method)
        case('trimmed')
            mu=tm%mean_trimmed
            se=tm%std_mean_trimmed
        case('winsorized')
            mu=tm%mean_winsorized
            se=tm%std_mean_winsorized
        case default
            res%message='transform must be trimmed or winsorized'
            return
        end select
        res=make_interval(mu,se,real(tm%nobs_reduced-1,dp),a,alternative)
    end function trimmed_mean_interval

    pure subroutine yuen_parameters(data1,data2,fraction,difference,stderr,df,message,status)
        !! Independent-sample Yuen-Welch test with Winsorized sample variances.
        real(dp), intent(in) :: data1(:)               !! Independent sample one
        real(dp), intent(in) :: data2(:)               !! Independent sample two
        real(dp), intent(in) :: fraction               !! Fraction trimmed at each tail
        real(dp), intent(out) :: difference            !! Trimmed group mean difference
        real(dp), intent(out) :: stderr                !! Robust standard error
        real(dp), intent(out) :: df                    !! Welch-Satterthwaite degrees of freedom
        character(len=*), intent(out) :: message       !! Validation text
        integer, intent(out) :: status                 !! Zero for success
        type(trimmed_mean_results) :: t1,t2
        real(dp) :: d1,d2
        status=1
        message='Invalid input'
        difference=0.0_dp
        stderr=0.0_dp
        df=0.0_dp
        t1=trimmed_mean_stats(data1,fraction)
        t2=trimmed_mean_stats(data2,fraction)
        if(t1%status/=0 .or. t2%status/=0) then
            message='Invalid sample or fraction'
            return
        end if
        ! Equivalent to scipy.stats.ttest_ind(trim=fraction,equal_var=False).
        ! s_w^2 = sum((winsor-mean)^2)/(n-2*g-1) and d = s_w^2/(n-2*g).
        d1=t1%var_winsorized*real(t1%nobs-1,dp)/ &
            (real(t1%nobs_reduced-1,dp)*real(t1%nobs_reduced,dp))
        d2=t2%var_winsorized*real(t2%nobs-1,dp)/ &
            (real(t2%nobs_reduced-1,dp)*real(t2%nobs_reduced,dp))
        if(d1+d2<=0.0_dp .or. .not.ieee_is_finite(d1+d2)) then
            message='Zero or nonfinite Winsorized variance'
            return
        end if
        difference=t1%mean_trimmed-t2%mean_trimmed
        stderr=sqrt(d1+d2)
        df=(d1+d2)**2/(d1*d1/real(t1%nobs_reduced-1,dp)+ &
            d2*d2/real(t2%nobs_reduced-1,dp))
        status=0
        message='OK'
    end subroutine yuen_parameters

    pure function yuen_welch_test(data1,data2,fraction,value,alternative) result(res)
        !! Two-sample Yuen-Welch robust comparison, reference SciPy trimmed t-test.
        real(dp), intent(in) :: data1(:)                !! First independent sample
        real(dp), intent(in) :: data2(:)                !! Second independent sample
        real(dp), intent(in) :: fraction                !! Fraction to trim per tail
        real(dp), intent(in), optional :: value         !! Null difference, default zero
        character(len=*), intent(in), optional :: alternative !! Alternative
        type(robust_test_results) :: res
        real(dp) :: difference,se,df,v
        character(len=160) :: message
        integer :: status
        call yuen_parameters(data1,data2,fraction,difference,se,df,message,status)
        if(status/=0) then
            res%message=message
            return
        end if
        v=0.0_dp
        if(present(value)) v=value
        res=make_test(difference,se,df,v,alternative)
    end function yuen_welch_test

    pure function yuen_welch_interval(data1,data2,fraction,alpha,alternative) result(res)
        !! Student-t confidence interval for the difference of trimmed means.
        real(dp), intent(in) :: data1(:)                !! First independent sample
        real(dp), intent(in) :: data2(:)                !! Second independent sample
        real(dp), intent(in) :: fraction                !! Fraction to trim per tail
        real(dp), intent(in), optional :: alpha         !! Significance, default 0.05
        character(len=*), intent(in), optional :: alternative !! Alternative
        type(robust_interval_results) :: res
        real(dp) :: difference,se,df,a
        character(len=160) :: message
        integer :: status
        call yuen_parameters(data1,data2,fraction,difference,se,df,message,status)
        if(status/=0) then
            res%message=message
            return
        end if
        a=0.05_dp
        if(present(alpha)) a=alpha
        res=make_interval(difference,se,df,a,alternative)
    end function yuen_welch_interval

    pure function trimmed_paired_test(data1,data2,fraction,value,alternative) result(res)
        !! Trim observation-wise paired differences then apply the one-sample t-test.
        real(dp), intent(in) :: data1(:)                !! First paired measurements
        real(dp), intent(in) :: data2(:)                !! Second paired measurements
        real(dp), intent(in) :: fraction                !! Fraction trimmed
        real(dp), intent(in), optional :: value         !! Null paired difference
        character(len=*), intent(in), optional :: alternative !! Alternative
        type(robust_test_results) :: res
        if(size(data1)/=size(data2)) then
            res%message='Paired samples must have equal lengths'
            return
        end if
        res=trimmed_mean_test(data1-data2,fraction,value,alternative=alternative)
    end function trimmed_paired_test

    pure function scale_transform(data,center,transform,trim_frac,center_value) result(res)
        !! One-dimensional version of statsmodels robust_compare.scale_transform.
        real(dp), intent(in) :: data(:)                 !! Original observations
        character(len=*), intent(in), optional :: center !! 'median', 'mean', 'trimmed', 'fixed'
        character(len=*), intent(in), optional :: transform !! 'abs', 'square', 'identity'
        real(dp), intent(in), optional :: trim_frac     !! Fraction for 'trimmed', default 0.2
        real(dp), intent(in), optional :: center_value  !! Explicit numeric center, overrides center
        type(robust_transform_results) :: res
        character(len=24) :: method,how
        real(dp), allocatable :: ordered(:)
        real(dp) :: mu,fraction
        integer :: n
        n=size(data)
        if(n<1 .or. .not.all(ieee_is_finite(data))) then
            res%message='Expected nonempty finite observations'
            return
        end if
        method='median'
        if(present(center)) method=trim(adjustl(center))
        how='abs'
        if(present(transform)) how=trim(adjustl(transform))
        if(how/='abs' .and. how/='square' .and. how/='identity') then
            res%message='Transform must be abs, square or identity'
            return
        end if
        fraction=0.2_dp
        if(present(trim_frac)) fraction=trim_frac
        if(.not.ieee_is_finite(fraction) .or. fraction<0.0_dp .or. fraction>=0.5_dp) then
            res%message='trim_frac must be in [0,0.5)'
            return
        end if
        if(present(center_value)) then
            mu=center_value
        else
            select case(method)
            case('median')
                ordered=data
                call insertion_sort(ordered)
                if(mod(n,2)==1) then
                    mu=ordered((n+1)/2)
                else
                    mu=0.5_dp*(ordered(n/2)+ordered(n/2+1))
                end if
            case('mean')
                mu=sum(data)/real(n,dp)
            case('trimmed')
                if(.not.valid_sample(data,fraction)) then
                    res%message='Insufficient observations for trimmed center'
                    return
                end if
                mu=trim_mean(data,fraction)
            case default
                res%message='Center must be median, mean, trimmed or explicit center_value'
                return
            end select
        end if
        if(.not.ieee_is_finite(mu)) then
            res%message='Center must be finite'
            return
        end if
        res%center=mu
        select case(how)
        case('abs')
            res%values=abs(data-mu)
        case('square')
            res%values=(data-mu)**2
        case('identity')
            res%values=data-mu
        end select
        res%status=0
        res%message='OK'
    end function scale_transform
end module statsmodels_robust_compare
