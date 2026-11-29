! SPDX-License-Identifier: MIT
program test_skew_distributions
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_positive_inf
    use statsmodels, only : skewnorm_pdf, skewnorm_logpdf, skewnorm_cdf, skewnorm_sf, skewnorm_logcdf, &
        skewnorm_logsf, skewnorm_ppf, skewnorm_isf, skewnorm_stats, skewnorm_rvs, &
        acskewt_pdf, acskewt_logpdf, acskewt_cdf, acskewt_sf, acskewt_logcdf, acskewt_logsf, &
        acskewt_ppf, acskewt_isf, acskewt_stats, acskewt_rvs, skew_distribution_stats
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, nr, nm, i, checks, inversions, nseed
    integer, allocatable :: seed(:)
    real(dp) :: df,a,loc,scale,x,lp,lc,ls,actual(6),p,errmax,q,expected(4),inf,inv
    real(dp), allocatable :: draws(:)
    type(skew_distribution_stats) :: moments
    character(len=512) :: filename
    filename = 'test/fixtures/skew_distributions_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) nr,nm
    checks=0
    inversions=0
    errmax=0.0_dp
    do i=1,nr
        read(unit,*) df,a,loc,scale,x,lp,lc,ls,inv
        if (df==0.0_dp) then
            actual = [skewnorm_logpdf(x,a,loc,scale),skewnorm_logcdf(x,a,loc,scale), &
                skewnorm_logsf(x,a,loc,scale),skewnorm_pdf(x,a,loc,scale), &
                skewnorm_cdf(x,a,loc,scale),skewnorm_sf(x,a,loc,scale)]
        else
            actual = [acskewt_logpdf(x,df,a,loc,scale),acskewt_logcdf(x,df,a,loc,scale), &
                acskewt_logsf(x,df,a,loc,scale),acskewt_pdf(x,df,a,loc,scale), &
                acskewt_cdf(x,df,a,loc,scale),acskewt_sf(x,df,a,loc,scale)]
        end if
        call compare(actual(1),lp,'logpdf')
        call compare(actual(2),lc,'logcdf')
        call compare(actual(3),ls,'logsf')
        call compare(actual(4),exp(lp),'pdf')
        call compare(actual(5),exp(lc),'cdf')
        call compare(actual(6),exp(ls),'sf')
        call compare(actual(5)+actual(6),1.0_dp,'cdf+sf')
        if (inv==0.0_dp) cycle
        if (lc<=ls) then
            p=exp(lc)
            if (df==0.0_dp) then
                q=skewnorm_ppf(p,a,loc,scale)
            else
                q=acskewt_ppf(p,df,a,loc,scale)
            end if
        else
            p=exp(ls)
            if (df==0.0_dp) then
                q=skewnorm_isf(p,a,loc,scale)
            else
                q=acskewt_isf(p,df,a,loc,scale)
            end if
        end if
        call compare(q,x,'quantile')
        inversions=inversions+1
    end do
    do i=1,nm
        read(unit,*) df,a,loc,scale,expected
        if (df==0.0_dp) then
            moments=skewnorm_stats(a,loc,scale)
        else
            moments=acskewt_stats(df,a,loc,scale)
        end if
        call compare(moments%mean,expected(1),'mean')
        call compare(moments%variance,expected(2),'variance')
        call compare(moments%skewness,expected(3),'skewness')
        call compare(moments%excess_kurtosis,expected(4),'kurtosis')
    end do
    close(unit)
    inf=ieee_value(1.0_dp,ieee_positive_inf)
    call compare(skewnorm_cdf(-inf,3.0_dp),0.0_dp,'lower endpoint')
    call compare(acskewt_sf(inf,3.0_dp,3.0_dp),0.0_dp,'upper endpoint')
    call compare(skewnorm_ppf(0.0_dp,1.0_dp),-inf,'ppf endpoint')
    call compare(acskewt_isf(0.0_dp,3.0_dp,1.0_dp),inf,'isf endpoint')
    call compare(acskewt_logpdf(1.0_dp,inf,2.0_dp),skewnorm_logpdf(1.0_dp,2.0_dp),'normal limit')
    call compare(acskewt_logcdf(-1.0_dp,inf,2.0_dp),skewnorm_logcdf(-1.0_dp,2.0_dp),'normal limit cdf')
    if (.not.ieee_is_nan(acskewt_cdf(1.0_dp,-1.0_dp,0.0_dp))) error stop 'invalid df'
    if (.not.ieee_is_nan(skewnorm_ppf(1.1_dp,0.0_dp))) error stop 'invalid p'
    if (.not.ieee_is_nan(skewnorm_pdf(1.0_dp,1.0_dp,scale=0.0_dp))) error stop 'invalid scale'
    if (.not.ieee_is_nan(skewnorm_pdf(1.0_dp,inf))) error stop 'invalid shape'
    call compare(skewnorm_logcdf(skewnorm_ppf(1.0e-300_dp,3.0_dp),3.0_dp),log(1.0e-300_dp),'normal extreme p')
    call compare(acskewt_logsf(acskewt_isf(1.0e-300_dp,4.0_dp,3.0_dp),4.0_dp,3.0_dp), &
        log(1.0e-300_dp),'t extreme p')
    call compare(skewnorm_logcdf(0.0_dp,1.0e20_dp),log(atan(1.0e-20_dp)/acos(-1.0_dp)),'large shape zero')
    call compare(skewnorm_logsf(0.0_dp,-1.0e20_dp),skewnorm_logcdf(0.0_dp,1.0e20_dp),'large shape reflection')
    if (abs(skewnorm_logcdf(0.0_dp,-1.0e20_dp))<1.0e-22_dp) error stop 'lost near-one log probability'
    call random_seed(size=nseed)
    allocate(seed(nseed)); seed=1729
    call random_seed(put=seed)
    draws=skewnorm_rvs(150000,3.0_dp,loc=0.5_dp,scale=1.2_dp)
    moments=skewnorm_stats(3.0_dp,loc=0.5_dp,scale=1.2_dp)
    call check_sample(draws,moments,skewnorm_cdf(1.0_dp,3.0_dp,0.5_dp,1.2_dp))
    draws=acskewt_rvs(150000,8.0_dp,-2.0_dp)
    moments=acskewt_stats(8.0_dp,-2.0_dp)
    call check_sample(draws,moments,acskewt_cdf(1.0_dp,8.0_dp,-2.0_dp))
    if (size(skewnorm_rvs(0,1.0_dp))/=0) error stop 'empty draws'
    print '(a,i0,a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',nr,' evaluations; ',nm,' moments; ', &
        inversions,' quantiles; ',checks,' scalar checks; maximum scaled error ',errmax
contains
    subroutine compare(v,ref,label)
        real(dp), intent(in) :: v
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        real(dp) :: e
        checks=checks+1
        if (ieee_is_nan(ref)) then
            if (ieee_is_nan(v)) return
        else if (.not.ieee_is_finite(ref)) then
            if (v==ref) return
        else if (ieee_is_finite(v)) then
            e=abs(v-ref)/(1.0_dp+abs(ref))
            errmax=max(errmax,e)
            if (e<=2.0e-8_dp) return
        end if
        print *, 'FAIL ',trim(label),' row ',i,' df, shape, x:',df,a,x
        print *, 'actual, reference:',v,ref
        error stop 1
    end subroutine compare
    subroutine check_sample(y,m,prob)
        real(dp), intent(in) :: y(:)
        type(skew_distribution_stats), intent(in) :: m
        real(dp), intent(in) :: prob
        real(dp) :: avg,var,frac
        if (.not.all(ieee_is_finite(y))) error stop 'nonfinite random draw'
        avg=sum(y)/size(y)
        var=sum((y-avg)**2)/size(y)
        frac=real(count(y<=1.0_dp),dp)/size(y)
        if (abs(avg-m%mean)>0.02_dp*sqrt(m%variance)) error stop 'random mean'
        if (abs(var-m%variance)>0.04_dp*m%variance) error stop 'random variance'
        if (abs(frac-prob)>0.012_dp) error stop 'random CDF'
    end subroutine check_sample
end program test_skew_distributions
