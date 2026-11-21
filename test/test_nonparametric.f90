! SPDX-License-Identifier: MIT
! Fixed numerical fixtures generated with Python statsmodels 0.14.6.
program test_nonparametric
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: lowess_fit, lowess, lowess_results, &
        kde_univariate_fit, kde_results
    implicit none
    integer, parameter :: dp=real64, n=90, m=80
    real(dp) :: x(n), y(n), a(m), weights(m), q(5), qk(4), nanvalue
    integer, parameter :: low_idx(12) = [1,9,17,25,33,41,49,57,65,73,81,89]
    integer, parameter :: grid_idx(5) = [5,18,31,45,62]
    real(dp), parameter :: expected_lowess(12,4) = reshape([ &
            1.16385582543601007e+00_dp, 5.47015603359489289e-01_dp, 9.16671543822529356e-01_dp, 6.48063583329059667e-01_dp, &
            6.79890816602303882e-01_dp, 7.61586225540104689e-01_dp, 4.52242272292581182e-01_dp, 8.90210442850946082e-01_dp, &
            2.31129099384334180e-01_dp, 1.00829256397519273e+00_dp, 1.33868408975440466e-02_dp, 1.07674733194723982e+00_dp, &
            6.60217428672243534e-01_dp, 3.83891228701204901e-01_dp, 4.95377039078335468e-01_dp, 5.27999693181275376e-01_dp, &
            3.32343721803541048e-01_dp, 6.46893895655590079e-01_dp, 1.71223292292264406e-01_dp, 7.35659295786980305e-01_dp, &
            1.20594870057472766e-02_dp, 7.98415990072715465e-01_dp, -1.44889201900130438e-01_dp, 8.35018829161274012e-01_dp, &
            2.97495222981090823e-01_dp, 3.04872385941651947e-01_dp, 2.02090484749683580e-01_dp, 4.10479272419808472e-01_dp, &
            1.09816929791646437e-01_dp, 4.99339638167068389e-01_dp, 2.08244044212785653e-02_dp, 5.69407991000898894e-01_dp, &
            -6.48558621333262669e-02_dp, 6.19112133564435063e-01_dp, -1.47272439097212271e-01_dp, 6.47263223657704723e-01_dp, &
            6.60299011730037244e-01_dp, 3.80536173787575649e-01_dp, 4.95957410262597043e-01_dp, 5.27574739867210707e-01_dp, &
            3.33014567430239383e-01_dp, 6.38441200863333114e-01_dp, 1.71470483232964238e-01_dp, 7.28456946361964897e-01_dp, &
            1.29107820313282065e-02_dp, 7.97621976363106389e-01_dp, -1.43797229903661339e-01_dp, 8.26794919466857237e-01_dp &
    ],[12,4])
    real(dp), parameter :: expected_eval(5) = [ &
            -1.85665163680717005e-01_dp, -5.19002305926172358e-01_dp, -4.51426025732532584e-04_dp, 6.47312254785733288e-01_dp, &
            -1.38358266849910216e+00_dp &
    ]
    real(dp), parameter :: expected_bw(7) = [ &
            3.65371334424670791e-01_dp, 3.10513881947312276e-01_dp, 9.58431003323872766e-01_dp, 4.00000000000000022e-01_dp, &
            4.00000000000000022e-01_dp, 6.35901351076597732e-01_dp, 4.38445601309604915e-01_dp &
    ]
    real(dp), parameter :: expected_density(5,7) = reshape([ &
            4.99564100521795052e-03_dp, 1.66550268660146661e-01_dp, 3.66663769165282871e-01_dp, 3.70237056970410094e-01_dp, &
            4.32511053263728157e-02_dp, 0.00000000000000000e+00_dp, 1.99614417767991159e-01_dp, 3.95943269972304612e-01_dp, &
            3.95286429877793444e-01_dp, 0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, 4.43811666324453544e-03_dp, &
            3.42720980408795506e-01_dp, 3.12034367933629708e-01_dp, 0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, &
            1.72801923267400709e-01_dp, 4.23570471054220243e-01_dp, 3.93582839705047538e-01_dp, 0.00000000000000000e+00_dp, &
            0.00000000000000000e+00_dp, 1.21074890796603107e-01_dp, 3.85028543575761550e-01_dp, 4.84287126060728657e-01_dp, &
            0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, 6.87999796288057824e-02_dp, 3.24342761107227262e-01_dp, &
            3.53828466662429786e-01_dp, 0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, 1.66258936604972818e-01_dp, &
            4.30222567742526818e-01_dp, 4.14363430716847114e-01_dp, 0.00000000000000000e+00_dp &
    ],[5,7])
    real(dp), parameter :: expected_support(5,7) = reshape([ &
            -9.51591641624108586e-01_dp, -1.32027030376913324e-03_dp, 9.48951101016570320e-01_dp, 1.97232027013078204e+00_dp, &
            3.21498283262661078e+00_dp, -8.05827553612841641e-01_dp, 8.33169420898698387e-02_dp, 9.72461437792580874e-01_dp, &
            1.93000166393396233e+00_dp, 3.09272908139135394e+00_dp, -2.52743590469913082e+00_dp, -9.16326616605394939e-01_dp, &
            6.94782671488340942e-01_dp, 2.42982344328159527e+00_dp, 4.53665866617340363e+00_dp, -1.04360495300998313e+00_dp, &
            -5.47473543342769098e-02_dp, 9.34110244341429308e-01_dp, 1.99903381214603604e+00_dp, 3.29215528733734430e+00_dp, &
            -5.23176167446402607e-01_dp, 3.23371716373462847e-01_dp, 1.16991960019332808e+00_dp, 2.08158655199933706e+00_dp, &
            3.18861070776377620e+00_dp, -1.67042854301351440e+00_dp, -4.18709438852456373e-01_dp, 8.33009665308601210e-01_dp, &
            2.18101485440512510e+00_dp, 3.81787829830804748e+00_dp, -1.14576040791836209e+00_dp, -1.14063424926238888e-01_dp, &
            9.17633558065884092e-01_dp, 2.02869184744201680e+00_dp, 3.37783405597017738e+00_dp &
    ],[5,7])
    real(dp), parameter :: expected_gaussian_cdf(4) = [ &
            8.08097114727273497e-02_dp, 2.83313841264733024e-01_dp, 4.62062361466650640e-01_dp, 8.79504345853947433e-01_dp &
    ]
    type(lowess_results) :: smooth
    type(kde_results) :: density
    real(dp), allocatable :: fitted(:,:), predictions(:), cdf(:)
    integer :: i,j

    do i=1,n
        x(i) = -3.0_dp + 0.073_dp*real(mod(17*(i-1),n),dp)
        y(i) = sin(1.3_dp*x(i)) + 0.1_dp*cos(11.0_dp*x(i))
        if (mod(i,17)==0) y(i) = y(i) + 3.0_dp
    end do
    q=[-2.2_dp,-0.7_dp,0.0_dp,1.3_dp,3.9_dp]
    do j=1,4
        select case(j)
        case(1)
            smooth=lowess_fit(y,x,frac=0.3_dp,it=0)
        case(2)
            smooth=lowess_fit(y,x,frac=0.35_dp,it=3)
        case(3)
            smooth=lowess_fit(y,x,frac=0.55_dp,it=2,xvals=q)
        case(4)
            smooth=lowess_fit(y,x,frac=0.35_dp,it=2,delta=0.24_dp)
        end select
        if (smooth%status/=0) then
            print *, trim(smooth%message)
            error stop 'LOWESS fitting failed'
        end if
        call check_vector('LOWESS values',smooth%fitted_original(low_idx), &
            expected_lowess(:,j),2.0e-10_dp)
        if (any(smooth%sorted_x(2:)<smooth%sorted_x(:n-1))) error stop 'LOWESS sort failure'
        if (minval(smooth%robust_weights)<0.0_dp .or. maxval(smooth%robust_weights)>1.0_dp) &
            error stop 'LOWESS robustness weights out of range'
        if (j==3) then
            call check_vector('LOWESS xvals',smooth%eval_y,expected_eval,2.0e-10_dp)
            if (maxval(abs(smooth%eval_x-q))>0.0_dp) error stop 'LOWESS xvals order changed'
        end if
    end do
    fitted=lowess(y,x,frac=0.35_dp,it=3)
    if (size(fitted,1)/=n .or. size(fitted,2)/=2) error stop 'LOWESS return shape'
    if (maxval(abs(fitted(:,1)-smooth%sorted_x))>0.0_dp) error stop 'LOWESS sorted x mismatch'
    smooth=lowess_fit(y,x,frac=0.35_dp,it=3)
    call check_vector('LOWESS alias',fitted(:,2),smooth%fitted,2.0e-10_dp)

    do i=1,m
        a(i)=0.6_dp*sin(0.31_dp*real(i,dp))+0.035_dp*real(i,dp) &
             +0.2_dp*cos(0.13_dp*real(i,dp))
        weights(i)=1.0_dp+0.1_dp*real(mod(i,6),dp)
    end do
    qk=[0.1_dp,0.8_dp,1.3_dp,2.5_dp]
    do j=1,7
        select case(j)
        case(1)
            density=kde_univariate_fit(a,bw_method='scott',kernel='gau',gridsize=71)
        case(2)
            density=kde_univariate_fit(a,bw_method='silverman',kernel='epa',gridsize=71)
        case(3)
            density=kde_univariate_fit(a,bw_method='normal_reference',kernel='biw',gridsize=71)
        case(4)
            density=kde_univariate_fit(a,bw=0.4_dp,kernel='cos',gridsize=71,weights=weights)
        case(5)
            density=kde_univariate_fit(a,bw=0.4_dp,kernel='triw',gridsize=71, &
                weights=weights,clip=[0.4_dp,2.6_dp])
        case(6)
            density=kde_univariate_fit(a,bw_method='normal_reference',kernel='uni',gridsize=71)
        case(7)
            density=kde_univariate_fit(a,bw_method='scott',kernel='tri',gridsize=71,adjust=1.2_dp)
        end select
        if (density%status/=0) then
            print *, trim(density%message)
            error stop 'KDE fitting failed'
        end if
        call check_value('KDE bandwidth',density%bw,expected_bw(j),1.0e-11_dp)
        call check_vector('KDE grid density',density%density(grid_idx), &
            expected_density(:,j),1.0e-10_dp)
        call check_vector('KDE grid positions',density%support(grid_idx), &
            expected_support(:,j),1.0e-11_dp)
        if (abs(sum(density%weights)-1.0_dp)>2.0e-14_dp) error stop 'KDE weights not normalized'
        predictions=density%evaluate(density%support)
        call check_vector('KDE evaluation',predictions,density%density,1.0e-13_dp)
        cdf=density%cdf_at(qk)
        if (.not.all(ieee_is_finite(cdf))) error stop 'Nonfinite KDE CDF'
        if (any(cdf<0.0_dp) .or. any(cdf>1.0_dp)) error stop 'KDE CDF out of range'
        if (any(cdf(2:)<cdf(:3))) error stop 'KDE CDF not monotone'
        if (j==1) call check_vector('Gaussian KDE CDF',cdf,expected_gaussian_cdf,1.0e-10_dp)
    end do

    ! Exercise structured status reporting for bad input.
    smooth=lowess_fit(y,x,frac=0.0_dp)
    if (smooth%status==0) error stop 'LOWESS accepted zero frac'
    smooth=lowess_fit(y,x,it=-1)
    if (smooth%status==0) error stop 'LOWESS accepted negative it'
    smooth=lowess_fit(y,x,delta=-1.0_dp)
    if (smooth%status==0) error stop 'LOWESS accepted negative delta'
    smooth=lowess_fit(y(:n-1),x)
    if (smooth%status==0) error stop 'LOWESS accepted unequal sizes'
    smooth=lowess_fit(y,x,xvals=q,delta=0.1_dp)
    if (smooth%status==0) error stop 'LOWESS accepted incompatible xvals and delta'
    nanvalue=ieee_value(0.0_dp,ieee_quiet_nan)
    x(3)=nanvalue
    smooth=lowess_fit(y,x)
    if (smooth%status==0) error stop 'LOWESS accepted NaN'
    x(3)=-3.0_dp+0.073_dp*real(mod(17*2,n),dp)
    density=kde_univariate_fit(a,kernel='nope')
    if (density%status==0) error stop 'KDE accepted bad kernel'
    density=kde_univariate_fit(a,bw_method='nope')
    if (density%status==0) error stop 'KDE accepted bad bandwidth method'
    density=kde_univariate_fit(a,bw=-1.0_dp)
    if (density%status==0) error stop 'KDE accepted bad bandwidth'
    density=kde_univariate_fit(a,gridsize=1)
    if (density%status==0) error stop 'KDE accepted bad gridsize'
    density=kde_univariate_fit(a,weights=weights(:m-1))
    if (density%status==0) error stop 'KDE accepted wrong weights shape'
    density=kde_univariate_fit(a,weights=-weights)
    if (density%status==0) error stop 'KDE accepted negative weights'
    density=kde_univariate_fit(a,weights=0.0_dp*weights)
    if (density%status==0) error stop 'KDE accepted zero total weight'
    density=kde_univariate_fit(a,clip=[4.0_dp,5.0_dp])
    if (density%status==0) error stop 'KDE accepted empty clipping region'
    density=kde_univariate_fit(a,clip=[1.0_dp,-1.0_dp])
    if (density%status==0) error stop 'KDE accepted reversed clip'
    density=kde_univariate_fit([1.0_dp,1.0_dp,1.0_dp])
    if (density%status==0) error stop 'KDE accepted zero sample dispersion'
    print *, 'test_nonparametric: PASS'
contains
    subroutine check_value(label,actual,expected,tol)
        character(len=*), intent(in) :: label  !! diagnostic label
        real(dp), intent(in) :: actual         !! observed value
        real(dp), intent(in) :: expected       !! reference value
        real(dp), intent(in) :: tol            !! absolute/relative tolerance
        if (.not.ieee_is_finite(actual)) error stop 'Nonfinite nonparametric result'
        if (abs(actual-expected)>tol*max(1.0_dp,abs(expected))) then
            print *, trim(label),actual,expected
            error stop 'Nonparametric reference mismatch'
        end if
    end subroutine check_value
    subroutine check_vector(label,actual,expected,tol)
        character(len=*), intent(in) :: label  !! diagnostic label
        real(dp), intent(in) :: actual(:)      !! obtained values
        real(dp), intent(in) :: expected(:)    !! Python reference values
        real(dp), intent(in) :: tol            !! tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Nonparametric array size mismatch'
        do j=1,size(actual)
            call check_value(label,actual(j),expected(j),tol)
        end do
    end subroutine check_vector
end program test_nonparametric
