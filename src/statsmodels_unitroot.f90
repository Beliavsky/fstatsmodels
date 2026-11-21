! SPDX-License-Identifier: MIT
! Unit-root tests corresponding to statsmodels.tsa.stattools (v0.14.6).
! The ZA Monte Carlo critical-value tables and RUR table are reproduced
! with acknowledgment to the statsmodels BSD-3-Clause project and its
! cited statistical sources; see THIRD_PARTY_NOTICES.md.
module statsmodels_unitroot
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols
    use statsmodels_tsa, only : stationarity_results, adfuller
    implicit none
    private
    integer, parameter :: dp = real64
    public :: za_results, range_unitroot_results, zivot_andrews, range_unit_root_test

    type :: za_results
        real(dp) :: statistic = 0.0_dp    !! most negative lagged-level t-statistic
        real(dp) :: pvalue = 0.0_dp       !! Monte Carlo table interpolation
        real(dp) :: critical_values(3) = 0.0_dp !! 1%, 5%, 10%
        integer :: usedlag = -1          !! common ADF-selected lag length
        integer :: break_index = -1      !! 0-based index for Python compatibility
        integer :: status = 1           !! zero on success
        character(len=160) :: message = 'Not evaluated'
    end type za_results

    type :: range_unitroot_results
        real(dp) :: statistic = 0.0_dp  !! number of successive records / sqrt(n)
        real(dp) :: pvalue = 0.0_dp     !! tabulated, discrete upper-tail probability
        real(dp) :: critical_values(4) = 0.0_dp !! 10%, 5%, 2.5%, 1%
        integer :: n_records = 0       !! new maxima or minima after first observation
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
    end type range_unitroot_results

    real(dp), parameter :: za_prob(48) = [ &
        0.001_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp, &
        0.5_dp, 0.6_dp, 0.7_dp, 0.8_dp, 0.9_dp, &
        1.0_dp, 2.5_dp, 5.0_dp, 7.5_dp, 10.0_dp, &
        12.5_dp, 15.0_dp, 17.5_dp, 20.0_dp, 22.5_dp, &
        25.0_dp, 27.5_dp, 30.0_dp, 32.5_dp, 35.0_dp, &
        37.5_dp, 40.0_dp, 42.5_dp, 45.0_dp, 47.5_dp, &
        50.0_dp, 52.5_dp, 55.0_dp, 57.5_dp, 60.0_dp, &
        65.0_dp, 70.0_dp, 75.0_dp, 80.0_dp, 85.0_dp, &
        90.0_dp, 92.5_dp, 95.0_dp, 96.0_dp, 97.0_dp, &
        98.0_dp, 99.0_dp, 99.9_dp ]
    real(dp), parameter :: za_c(48) = [ &
        -6.78442_dp, -5.83192_dp, -5.68139_dp, -5.58461_dp, -5.51308_dp, &
        -5.45043_dp, -5.39924_dp, -5.36023_dp, -5.33219_dp, -5.30294_dp, &
        -5.27644_dp, -5.0334_dp, -4.81067_dp, -4.67636_dp, -4.56618_dp, &
        -4.4813_dp, -4.40507_dp, -4.33947_dp, -4.28155_dp, -4.22683_dp, &
        -4.1783_dp, -4.13101_dp, -4.08586_dp, -4.04455_dp, -4.0038_dp, &
        -3.96144_dp, -3.92078_dp, -3.88178_dp, -3.84503_dp, -3.80549_dp, &
        -3.77031_dp, -3.73209_dp, -3.696_dp, -3.65985_dp, -3.62126_dp, &
        -3.5458_dp, -3.46848_dp, -3.38533_dp, -3.29112_dp, -3.17832_dp, &
        -3.04165_dp, -2.95146_dp, -2.83179_dp, -2.76465_dp, -2.68624_dp, &
        -2.57884_dp, -2.40044_dp, -1.88932_dp ]
    real(dp), parameter :: za_t(48) = [ &
        -83.9094_dp, -13.8837_dp, -9.13205_dp, -6.32564_dp, -5.60803_dp, &
        -5.38794_dp, -5.26585_dp, -5.18734_dp, -5.12756_dp, -5.07984_dp, &
        -5.03421_dp, -4.65634_dp, -4.4058_dp, -4.25214_dp, -4.13678_dp, &
        -4.03765_dp, -3.95185_dp, -3.87945_dp, -3.81295_dp, -3.75273_dp, &
        -3.69836_dp, -3.64785_dp, -3.59819_dp, -3.55146_dp, -3.50522_dp, &
        -3.45987_dp, -3.41672_dp, -3.37465_dp, -3.33394_dp, -3.29393_dp, &
        -3.25316_dp, -3.21244_dp, -3.17124_dp, -3.13211_dp, -3.09204_dp, &
        -3.01135_dp, -2.92897_dp, -2.83614_dp, -2.73893_dp, -2.6284_dp, &
        -2.49611_dp, -2.41337_dp, -2.3082_dp, -2.25797_dp, -2.19648_dp, &
        -2.1132_dp, -1.99138_dp, -1.67466_dp ]
    real(dp), parameter :: za_ct(48) = [ &
        -38.178_dp, -6.43107_dp, -6.07279_dp, -5.95496_dp, -5.86254_dp, &
        -5.77081_dp, -5.72541_dp, -5.68406_dp, -5.65163_dp, -5.60419_dp, &
        -5.57556_dp, -5.29704_dp, -5.07332_dp, -4.93003_dp, -4.82668_dp, &
        -4.73711_dp, -4.6602_dp, -4.5897_dp, -4.52855_dp, -4.471_dp, &
        -4.42011_dp, -4.37387_dp, -4.32705_dp, -4.28126_dp, -4.23793_dp, &
        -4.19822_dp, -4.158_dp, -4.11946_dp, -4.08064_dp, -4.04286_dp, &
        -4.00489_dp, -3.96837_dp, -3.932_dp, -3.89496_dp, -3.85577_dp, &
        -3.77795_dp, -3.69794_dp, -3.61852_dp, -3.52485_dp, -3.41665_dp, &
        -3.28527_dp, -3.19724_dp, -3.08769_dp, -3.03088_dp, -2.96091_dp, &
        -2.85581_dp, -2.71015_dp, -2.28767_dp ]
    real(dp), parameter :: rur_n(12) = [ &
        25.0_dp, 50.0_dp, 100.0_dp, 150.0_dp, 200.0_dp, &
        250.0_dp, 500.0_dp, 1000.0_dp, 2000.0_dp, 3000.0_dp, &
        4000.0_dp, 5000.0_dp ]
    real(dp), parameter :: rur_prob(6) = [ &
        0.01_dp, 0.025_dp, 0.05_dp, 0.1_dp, 0.9_dp, &
        0.95_dp ]
    real(dp), parameter :: rur_critical(12,6) = reshape([ &
        0.6626_dp, 0.7977_dp, 0.907_dp, 0.9543_dp, 0.9833_dp, 0.9982_dp, &
        1.0494_dp, 1.0846_dp, 1.1121_dp, 1.1204_dp, 1.1309_dp, 1.1377_dp, &
        0.8126_dp, 0.9274_dp, 1.0243_dp, 1.0768_dp, 1.0984_dp, 1.1137_dp, &
        1.1643_dp, 1.1959_dp, 1.22_dp, 1.2295_dp, 1.2347_dp, 1.2402_dp, &
        0.9192_dp, 1.0478_dp, 1.1412_dp, 1.1869_dp, 1.2101_dp, 1.2242_dp, &
        1.2712_dp, 1.2988_dp, 1.323_dp, 1.3303_dp, 1.3378_dp, 1.3408_dp, &
        1.0712_dp, 1.1964_dp, 1.2888_dp, 1.3294_dp, 1.3494_dp, 1.3632_dp, &
        1.4076_dp, 1.4344_dp, 1.4556_dp, 1.4656_dp, 1.4693_dp, 1.4729_dp, &
        2.4863_dp, 2.6821_dp, 2.8317_dp, 2.8915_dp, 2.9308_dp, 2.9571_dp, &
        3.0207_dp, 3.0653_dp, 3.0948_dp, 3.1054_dp, 3.1165_dp, 3.1252_dp, &
        2.7312_dp, 2.9613_dp, 3.1393_dp, 3.2049_dp, 3.2482_dp, 3.2842_dp, &
        3.3584_dp, 3.4073_dp, 3.4439_dp, 3.4632_dp, 3.4717_dp, 3.4807_dp ], [12,6])

contains
    function zivot_andrews(x, trim, maxlag, regression, autolag) result(ans)
        !! Zivot-Andrews (1992) test with Baum's single-upfront-ADF-lag approximation.
        !! The null is a unit root; break date is chosen by minimum auxiliary t-statistic.
        real(dp), intent(in) :: x(:)       !! finite univariate observations
        real(dp), intent(in), optional :: trim !! excluded fraction at each end, default 0.15
        integer, intent(in), optional :: maxlag !! maximum augmented lag, default Schwert
        character(len=*), intent(in), optional :: regression !! 'c', 't', or 'ct'
        character(len=*), intent(in), optional :: autolag !! 'aic', 'bic', 't-stat', 'none'
        type(za_results) :: ans
        type(stationarity_results) :: lagfit
        type(regression_results) :: fit
        integer :: n,p,maxp,base,m,i,j,bp,bpstart,bpend,trimcnt,onset
        character(len=6) :: lag_mode
        character(len=2) :: mode
        real(dp) :: fraction,scale_diff,scale_y,const,trend_factor,tval
        real(dp), allocatable :: dy(:),series(:),dep(:),reg(:,:)
        real(dp) :: crit_table(48)

        ans%message='Input must be a finite, nonconstant time series of adequate length'
        n=size(x)
        if (n<20) return
        if (.not.all(ieee_is_finite(x))) return
        if (maxval(x)==minval(x)) return
        fraction=0.15_dp
        if (present(trim)) fraction=trim
        if (.not.ieee_is_finite(fraction)) return
        ans%message='trim must be within [0, 1/3]'
        if (fraction<0.0_dp .or. fraction>1.0_dp/3.0_dp) return
        mode='c'
        if (present(regression)) mode=regression
        ans%message='regression must be c, t, or ct'
        if (mode/='c' .and. mode/='t' .and. mode/='ct') return
        lag_mode='aic'
        if (present(autolag)) lag_mode=autolag
        ans%message='autolag must be aic, bic, t-stat, or none'
        select case(lag_mode)
        case('aic','AIC','bic','BIC','t-stat','T-STAT','none','NONE')
        case default
            return
        end select
        maxp=int(12.0_dp*(real(n,dp)/100.0_dp)**0.25_dp)
        ! statsmodels adfuller clips the default Schwert lag to the available sample.
        maxp=min(maxp,n/2-3)
        if (present(maxlag)) maxp=maxlag
        ans%message='maxlag leaves too few observations for the auxiliary regression'
        if (maxp<0 .or. maxp>n/2-3) return
        p=maxp
        if (lag_mode/='none' .and. lag_mode/='NONE') then
            lagfit=adfuller(x,maxp,regression='ct',autolag=lag_mode)
            ans%message='ADF lag-selection regression failed'
            if (lagfit%status/=0) return
            p=lagfit%usedlag
        end if
        if (mode=='ct') then
            base=5
            crit_table=za_ct
        else
            base=4
            if (mode=='c') then
                crit_table=za_c
            else
                crit_table=za_t
            end if
        end if
        m=n-1-p
        trimcnt=int(real(n,dp)*fraction)
        bpstart=trimcnt+1
        bpend=n-trimcnt
        ans%message='Candidate break regressions are underidentified'
        if (m<=base+p .or. bpstart>bpend) return
        allocate(dy(n-1),series(n),dep(m),reg(m,base+p))
        dy=x(2:n)-x(1:n-1)
        scale_diff=sqrt(dot_product(dy,dy))
        scale_y=sqrt(dot_product(x,x))
        ans%message='Series or first-difference norm must be finite and positive'
        if (.not.ieee_is_finite(scale_diff) .or. .not.ieee_is_finite(scale_y)) return
        if (scale_diff<=0.0_dp .or. scale_y<=0.0_dp) return
        dy=dy/scale_diff
        series=x/scale_y
        dep=dy(p+1:n-1)
        const=1.0_dp/sqrt(real(n,dp))
        trend_factor=sqrt(3.0_dp)/real(n,dp)**1.5_dp
        reg=0.0_dp
        reg(:,1)=const
        reg(:,base)=series(p+1:n-1)
        do j=1,p
            reg(:,base+j)=dy(p+1-j:n-1-j)
        end do
        if (mode=='t') then
            do i=1,m
                reg(i,2)=real(p+i+2,dp)*trend_factor
            end do
        else
            do i=1,m
                reg(i,3)=real(p+i+2,dp)*trend_factor
            end do
        end if
        ans%statistic=huge(1.0_dp)
        do bp=bpstart,bpend
            if (mode=='t') then
                onset=bp-p-1
                reg(:,3)=0.0_dp
                do i=max(1,onset),m
                    reg(i,3)=real(i-onset+1,dp)*trend_factor
                end do
            else
                onset=bp-p
                reg(:,2)=0.0_dp
                if (onset<=m) reg(max(1,onset):m,2)=const
                if (mode=='ct') then
                    reg(:,4)=0.0_dp
                    do i=max(1,onset),m
                        reg(i,4)=real(i-onset+2,dp)*trend_factor
                    end do
                end if
            end if
            fit=ols(dep,reg,add_intercept=.false.)
            ans%message='Auxiliary regression is singular or otherwise invalid'
            if (fit%status/=0 .or. fit%rank<base+p) return
            tval=fit%tvalues(base)
            if (.not.ieee_is_finite(tval)) return
            if (tval<ans%statistic) then
                ans%statistic=tval
                ans%break_index=bp-1 ! zero-based, as statsmodels
            end if
        end do
        ans%pvalue=interp_clamped(ans%statistic,crit_table,za_prob)/100.0_dp
        ans%critical_values=[ &
            interp_clamped(1.0_dp,za_prob,crit_table), &
            interp_clamped(5.0_dp,za_prob,crit_table), &
            interp_clamped(10.0_dp,za_prob,crit_table)]
        ans%usedlag=p
        ans%status=0
        ans%message='OK'
    end function zivot_andrews

    function range_unit_root_test(x) result(ans)
        !! Range unit root test: number of successive extrema normalized by sqrt(n).
        !! The p-value is a table category, not continuous interpolation.
        real(dp), intent(in) :: x(:) !! univariate series; sample sizes 25 to 5000
        type(range_unitroot_results) :: ans
        integer :: n,i,j,records
        real(dp) :: low,high,cut(6)
        n=size(x)
        ans%message='Range unit root lookup supports sample sizes 25 through 5000'
        if (n<25 .or. n>5000) return
        ans%message='Observations must be finite'
        if (.not.all(ieee_is_finite(x))) return
        records=0
        low=x(1)
        high=x(1)
        do i=2,n
            if (x(i)>high .or. x(i)<low) records=records+1
            low=min(low,x(i))
            high=max(high,x(i))
        end do
        ans%n_records=records
        ans%statistic=real(records,dp)/sqrt(real(n,dp))
        do j=1,6
            cut(j)=interp_clamped(real(n,dp),rur_n,rur_critical(:,j))
        end do
        ans%critical_values=[cut(4),cut(3),cut(2),cut(1)]
        ans%pvalue=rur_prob(6)
        do j=6,1,-1
            if (ans%statistic<cut(j)) then
                ans%pvalue=rur_prob(j)
            else
                exit
            end if
        end do
        ans%status=0
        ans%message='OK'
    end function range_unit_root_test

    pure function interp_clamped(value,xgrid,ygrid) result(v)
        !! Linear interpolation with constant extrapolation at either endpoint.
        real(dp), intent(in) :: value         !! interpolation argument
        real(dp), intent(in) :: xgrid(:)      !! monotone increasing knots
        real(dp), intent(in) :: ygrid(:)      !! ordinate values
        real(dp) :: v
        integer :: i
        if (value<=xgrid(1)) then
            v=ygrid(1)
            return
        end if
        do i=2,size(xgrid)
            if (value<=xgrid(i)) then
                v=ygrid(i-1)+(value-xgrid(i-1))*(ygrid(i)-ygrid(i-1))/(xgrid(i)-xgrid(i-1))
                return
            end if
        end do
        v=ygrid(size(ygrid))
    end function interp_clamped
end module statsmodels_unitroot
