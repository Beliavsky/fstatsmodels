program tsa_filters_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : filter_results, filter_results_2d, hpfilter, bkfilter, cffilter
    implicit none
    integer, parameter :: dp = real64
    integer :: i
    real(dp) :: x(160), many(160,2)
    type(filter_results) :: hp, cf, bk
    type(filter_results_2d) :: bk_multi, cf_multi
    do i = 1, size(x)
        x(i) = 100.0_dp + 0.2_dp*real(i,dp) + 4.0_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/20.0_dp)
    end do
    many(:,1) = x
    many(:,2) = 0.5_dp*x + 2.0_dp*cos(2.0_dp*acos(-1.0_dp)* &
        [(real(i,dp)/14.0_dp,i=1,160)])
    hp = hpfilter(x, lamb=1600.0_dp)
    bk = bkfilter(x, low=6.0_dp, high=32.0_dp, k=12)
    cf = cffilter(x, low=6.0_dp, high=32.0_dp, drift=.true.)
    bk_multi = bkfilter(many, low=6.0_dp, high=32.0_dp, k=12)
    cf_multi = cffilter(many, low=6.0_dp, high=32.0_dp)
    if (hp%status/=0 .or. bk%status/=0 .or. cf%status/=0 .or. &
        bk_multi%status/=0 .or. cf_multi%status/=0) error stop 'Time-series filter failed'
    if (size(bk%cycle)/=136 .or. bk%first_index/=13 .or. bk%last_index/=148) &
        error stop 'BK filter indexing failure'
    print '(a,3f14.7)', 'HP trend, cycle and reconstructed observation: ', &
        hp%trend(60), hp%cycle(60), hp%trend(60)+hp%cycle(60)
    print '(a,f14.7)', 'BK cycle at the first retained observation: ',bk%cycle(1)
    print '(a,2f14.7)', 'CF cycle and trend at observation 60: ',cf%cycle(60),cf%trend(60)
    print '(a,i0,a,i0)', 'Multivariate BK shape: ',size(bk_multi%cycle,1), &
        ' x ',size(bk_multi%cycle,2)
    print '(a,i0,a,i0)', 'Multivariate CF shape: ',size(cf_multi%cycle,1), &
        ' x ',size(cf_multi%cycle,2)
end program tsa_filters_example
