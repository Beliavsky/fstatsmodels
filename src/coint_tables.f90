! SPDX-License-Identifier: MIT
! MacKinnon 1994 p-value and 2010 critical-value response-surface tables.
! Numerical tables from statsmodels.tsa.adfvalues (BSD-3-Clause).
! The source project and statistical references are credited in THIRD_PARTY_NOTICES.md.
module statsmodels_coint_tables
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: mackinnon_coint_pvalue, mackinnon_coint_critical

    real(dp), parameter :: tau_min(6,4) = reshape([ &
        -19.04_dp, -19.62_dp, -21.21_dp, &
        -23.25_dp, -21.63_dp, -25.74_dp, &
        -18.83_dp, -18.86_dp, -23.48_dp, &
        -28.07_dp, -25.96_dp, -23.27_dp, &
        -16.18_dp, -21.15_dp, -25.37_dp, &
        -26.63_dp, -26.53_dp, -26.18_dp, &
        -17.17_dp, -21.1_dp, -24.33_dp, &
        -24.03_dp, -24.33_dp, -28.22_dp &
    ], [6,4])
    real(dp), parameter :: tau_max(6,4) = reshape([ &
        huge(1.0_dp), 1.51_dp, 0.86_dp, &
        0.88_dp, 1.05_dp, 1.24_dp, &
        2.74_dp, 0.92_dp, 0.55_dp, &
        0.61_dp, 0.79_dp, 1.0_dp, &
        0.7_dp, 0.63_dp, 0.71_dp, &
        0.93_dp, 1.19_dp, 1.42_dp, &
        0.54_dp, 0.79_dp, 1.08_dp, &
        1.43_dp, 3.49_dp, 1.92_dp &
    ], [6,4])
    real(dp), parameter :: tau_star(6,4) = reshape([ &
        -1.04_dp, -1.53_dp, -2.68_dp, &
        -3.09_dp, -3.07_dp, -3.77_dp, &
        -1.61_dp, -2.62_dp, -3.13_dp, &
        -3.47_dp, -3.78_dp, -3.93_dp, &
        -2.89_dp, -3.19_dp, -3.5_dp, &
        -3.65_dp, -3.8_dp, -4.36_dp, &
        -3.21_dp, -3.51_dp, -3.81_dp, &
        -3.83_dp, -4.12_dp, -4.63_dp &
    ], [6,4])
    real(dp), parameter :: tau_small(3,6,4) = reshape([ &
        0.6344_dp, 1.2378_dp, 0.032496_dp, &
        1.9129_dp, 1.3857_dp, 0.035322_dp, &
        2.7648_dp, 1.4502_dp, 0.034186_dp, &
        3.4336_dp, 1.4835_dp, 0.0319_dp, &
        4.0999_dp, 1.5533_dp, 0.0359_dp, &
        4.5388_dp, 1.5344_dp, 0.029807_dp, &
        2.1659_dp, 1.4412_dp, 0.038269_dp, &
        2.92_dp, 1.5012_dp, 0.039796_dp, &
        3.4699_dp, 1.4856_dp, 0.03164_dp, &
        3.9673_dp, 1.4777_dp, 0.026315_dp, &
        4.5509_dp, 1.5338_dp, 0.029545_dp, &
        5.1399_dp, 1.6036_dp, 0.034445_dp, &
        3.2512_dp, 1.6047_dp, 0.049588_dp, &
        3.6646_dp, 1.5419_dp, 0.036448_dp, &
        4.0983_dp, 1.5173_dp, 0.029898_dp, &
        4.5844_dp, 1.5338_dp, 0.028796_dp, &
        5.0722_dp, 1.5634_dp, 0.029472_dp, &
        5.53_dp, 1.5914_dp, 0.030392_dp, &
        4.0003_dp, 1.658_dp, 0.048288_dp, &
        4.3534_dp, 1.6016_dp, 0.037947_dp, &
        4.7343_dp, 1.5768_dp, 0.032396_dp, &
        5.214_dp, 1.6077_dp, 0.033449_dp, &
        5.6481_dp, 1.6274_dp, 0.033455_dp, &
        5.9296_dp, 1.5929_dp, 0.028223_dp &
    ], [3,6,4])
    real(dp), parameter :: tau_large(4,6,4) = reshape([ &
        0.4797_dp, 0.93557_dp, -0.06999_dp, &
        0.033066_dp, 1.5578_dp, 0.8558_dp, &
        -0.2083_dp, -0.033549_dp, 2.2268_dp, &
        0.68093_dp, -0.32362_dp, -0.054448_dp, &
        2.7654_dp, 0.64502_dp, -0.30811_dp, &
        -0.044946_dp, 3.2684_dp, 0.68051_dp, &
        -0.26778_dp, -0.034972_dp, 3.7268_dp, &
        0.7167_dp, -0.23648_dp, -0.028288_dp, &
        1.7339_dp, 0.93202_dp, -0.12745_dp, &
        -0.010368_dp, 2.1945_dp, 0.64695_dp, &
        -0.29198_dp, -0.042377_dp, 2.5893_dp, &
        0.45168_dp, -0.36529_dp, -0.050074_dp, &
        3.0387_dp, 0.45452_dp, -0.33666_dp, &
        -0.041921_dp, 3.5049_dp, 0.52098_dp, &
        -0.29158_dp, -0.033468_dp, 3.9489_dp, &
        0.58933_dp, -0.25359_dp, -0.02721_dp, &
        2.5261_dp, 0.61654_dp, -0.37956_dp, &
        -0.060285_dp, 2.85_dp, 0.5272_dp, &
        -0.36622_dp, -0.051695_dp, 3.221_dp, &
        0.5255_dp, -0.32685_dp, -0.041501_dp, &
        3.652_dp, 0.59758_dp, -0.27483_dp, &
        -0.032081_dp, 4.0712_dp, 0.66428_dp, &
        -0.23464_dp, -0.02546_dp, 4.4735_dp, &
        0.71757_dp, -0.20681_dp, -0.021196_dp, &
        3.0778_dp, 0.49529_dp, -0.41477_dp, &
        -0.059359_dp, 3.4713_dp, 0.5967_dp, &
        -0.32507_dp, -0.042286_dp, 3.8637_dp, &
        0.67852_dp, -0.26286_dp, -0.031381_dp, &
        4.2736_dp, 0.76199_dp, -0.21534_dp, &
        -0.024026_dp, 4.6679_dp, 0.82618_dp, &
        -0.1822_dp, -0.019147_dp, 5.0009_dp, &
        0.83735_dp, -0.16994_dp, -0.016928_dp &
    ], [4,6,4])
    real(dp), parameter :: tau_2010(4,3,6,3) = reshape([ &
        -3.43035_dp, -6.5393_dp, -16.786_dp, &
        -79.433_dp, -2.86154_dp, -2.8903_dp, &
        -4.234_dp, -40.04_dp, -2.56677_dp, &
        -1.5384_dp, -2.809_dp, 0.0_dp, &
        -3.89644_dp, -10.9519_dp, -33.527_dp, &
        0.0_dp, -3.33613_dp, -6.1101_dp, &
        -6.823_dp, 0.0_dp, -3.04445_dp, &
        -4.2412_dp, -2.72_dp, 0.0_dp, &
        -4.29374_dp, -14.4354_dp, -33.195_dp, &
        47.433_dp, -3.74066_dp, -8.5632_dp, &
        -10.852_dp, 27.982_dp, -3.45218_dp, &
        -6.2143_dp, -3.718_dp, 0.0_dp, &
        -4.64332_dp, -18.1031_dp, -37.972_dp, &
        0.0_dp, -4.096_dp, -11.2349_dp, &
        -11.175_dp, 0.0_dp, -3.8102_dp, &
        -8.3931_dp, -4.137_dp, 0.0_dp, &
        -4.95756_dp, -21.8883_dp, -45.142_dp, &
        0.0_dp, -4.41519_dp, -14.0405_dp, &
        -12.575_dp, 0.0_dp, -4.13157_dp, &
        -10.7417_dp, -3.784_dp, 0.0_dp, &
        -5.24568_dp, -25.6688_dp, -57.737_dp, &
        88.639_dp, -4.70693_dp, -16.9178_dp, &
        -17.492_dp, 60.007_dp, -4.42501_dp, &
        -13.1875_dp, -5.104_dp, 27.877_dp, &
        -3.95877_dp, -9.0531_dp, -28.428_dp, &
        -134.155_dp, -3.41049_dp, -4.3904_dp, &
        -9.036_dp, -45.374_dp, -3.12705_dp, &
        -2.5856_dp, -3.925_dp, -22.38_dp, &
        -4.32762_dp, -15.4387_dp, -35.679_dp, &
        0.0_dp, -3.78057_dp, -9.5106_dp, &
        -12.074_dp, 0.0_dp, -3.49631_dp, &
        -7.0815_dp, -7.538_dp, 21.892_dp, &
        -4.66305_dp, -18.7688_dp, -49.793_dp, &
        104.244_dp, -4.1189_dp, -11.8922_dp, &
        -19.031_dp, 77.332_dp, -3.83511_dp, &
        -9.0723_dp, -8.504_dp, 35.403_dp, &
        -4.9694_dp, -22.4694_dp, -52.599_dp, &
        51.314_dp, -4.42871_dp, -14.5876_dp, &
        -18.228_dp, 39.647_dp, -4.14633_dp, &
        -11.25_dp, -9.873_dp, 54.109_dp, &
        -5.25276_dp, -26.2183_dp, -59.631_dp, &
        50.646_dp, -4.71537_dp, -17.3569_dp, &
        -22.66_dp, 91.359_dp, -4.43422_dp, &
        -13.6078_dp, -10.238_dp, 76.781_dp, &
        -5.51727_dp, -29.976_dp, -75.222_dp, &
        202.253_dp, -4.98228_dp, -20.305_dp, &
        -25.224_dp, 132.03_dp, -4.70233_dp, &
        -16.1253_dp, -9.836_dp, 94.272_dp, &
        -4.37113_dp, -11.5882_dp, -35.819_dp, &
        -334.047_dp, -3.83239_dp, -5.9057_dp, &
        -12.49_dp, -118.284_dp, -3.55326_dp, &
        -3.6596_dp, -5.293_dp, -63.559_dp, &
        -4.69276_dp, -20.2284_dp, -64.919_dp, &
        88.884_dp, -4.15387_dp, -13.3114_dp, &
        -28.402_dp, 72.741_dp, -3.87346_dp, &
        -10.4637_dp, -17.408_dp, 66.313_dp, &
        -4.99071_dp, -23.5873_dp, -76.924_dp, &
        184.782_dp, -4.45311_dp, -15.7732_dp, &
        -32.316_dp, 122.705_dp, -4.1728_dp, &
        -12.4909_dp, -17.912_dp, 83.285_dp, &
        -5.2678_dp, -27.2836_dp, -78.971_dp, &
        137.871_dp, -4.73244_dp, -18.4833_dp, &
        -31.875_dp, 111.817_dp, -4.45268_dp, &
        -14.7199_dp, -17.969_dp, 101.92_dp, &
        -5.52826_dp, -30.9051_dp, -92.49_dp, &
        248.096_dp, -4.99491_dp, -21.236_dp, &
        -37.685_dp, 194.208_dp, -4.71587_dp, &
        -17.082_dp, -18.631_dp, 136.672_dp, &
        -5.77379_dp, -34.701_dp, -105.937_dp, &
        393.991_dp, -5.24217_dp, -24.2177_dp, &
        -39.153_dp, 232.528_dp, -4.96397_dp, &
        -19.6064_dp, -18.858_dp, 174.919_dp &
    ], [4,3,6,3])

contains
    integer function trend_index(trend) result(idx)
        character(len=*), intent(in) :: trend !! c, ct, ctt, n
        select case(trim(trend))
        case('n')
            idx=1
        case('c')
            idx=2
        case('ct')
            idx=3
        case('ctt')
            idx=4
        case default
            idx=0
        end select
    end function trend_index

    function mackinnon_coint_pvalue(statistic, trend, nseries) result(prob)
        !! MacKinnon asymptotic p-value for N integrated series (N=1:6).
        real(dp), intent(in) :: statistic             !! ADF t-statistic of cointegration residual
        character(len=*), intent(in) :: trend         !! deterministic terms in stage-one model
        integer, intent(in) :: nseries                !! total number of integrated variables, 1:6
        real(dp) :: prob
        integer :: i
        real(dp) :: z, coeff(4)
        i=trend_index(trend)
        prob=ieee_value(0.0_dp,ieee_quiet_nan)
        if (i==0 .or. nseries<1 .or. nseries>6) return
        if (statistic > tau_max(nseries,i)) then
            prob=1.0_dp
        else if (statistic < tau_min(nseries,i)) then
            prob=0.0_dp
        else
            coeff=0.0_dp
            if (statistic<=tau_star(nseries,i)) then
                coeff(1:3)=tau_small(:,nseries,i)
            else
                coeff=tau_large(:,nseries,i)
            end if
            z=coeff(1)+statistic*(coeff(2)+statistic*(coeff(3)+statistic*coeff(4)))
            prob=0.5_dp*erfc(-z/sqrt(2.0_dp))
        end if
    end function mackinnon_coint_pvalue

    function mackinnon_coint_critical(trend, nseries, nobs) result(crit)
        !! MacKinnon 2010 critical values at 1%, 5%, 10% (for c/ct/ctt).
        character(len=*), intent(in) :: trend     !! c, ct, ctt; n returns NaNs
        integer, intent(in) :: nseries            !! number of I(1) series, 1:6
        integer, intent(in) :: nobs               !! critical-value sample size, coint uses n-1
        real(dp) :: crit(3)
        integer :: i,j
        real(dp) :: invn
        crit=ieee_value(0.0_dp,ieee_quiet_nan)
        i=trend_index(trend)-1
        if (i<=0 .or. nseries<1 .or. nseries>6 .or. nobs<=0) return
        invn=1.0_dp/real(nobs,dp)
        do j=1,3
            crit(j)=tau_2010(1,j,nseries,i)+invn*(tau_2010(2,j,nseries,i)+ &
                invn*(tau_2010(3,j,nseries,i)+invn*tau_2010(4,j,nseries,i)))
        end do
    end function mackinnon_coint_critical
end module statsmodels_coint_tables
