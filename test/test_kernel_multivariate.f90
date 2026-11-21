! SPDX-License-Identifier: MIT
! Frozen Python statsmodels 0.14.6 KernelReg / KDEMultivariate reference values.
program test_kernel_multivariate
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only: kernel_reg_fit, kernel_reg_results, kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, n1=90, n2=110
    real(dp) :: x1(n1,1), y1(n1), x2(n2,2), y2(n2)
    real(dp) :: p1(5,1), p2(4,2), bad, h, deriv
    real(dp), allocatable :: prediction(:), gradients(:,:), more(:)
    type(kernel_reg_results) :: reg
    type(kde_multivariate_results) :: kde
    integer :: i, j
    real(dp), parameter :: expected_reg1_lc_mean(5) = [ &
        -1.28085433025026640e+00_dp, -1.39074085389626984e-01_dp, 6.73650859185868645e-01_dp, &
        1.36976977213078976e+00_dp, 9.65774950962719259e-01_dp &
    ]
    real(dp), parameter :: expected_reg1_ll_mean(5) = [ &
        -1.34235802529975867e+00_dp, -1.39204639300841260e-01_dp, 6.73650782628572697e-01_dp, &
        1.36740511289929034e+00_dp, 4.68611527938072925e-01_dp &
    ]
    real(dp), parameter :: expected_reg1_ll_grad(5,1) = reshape([ &
        7.17384913251953749e-01_dp, 1.39888462263425928e+00_dp, 1.22201766536466994e+00_dp, &
        -2.07273111523011783e-01_dp, -6.84054579500640858e-01_dp &
    ], [5,1])
    real(dp), parameter :: expected_reg2_lc_mean(4) = [ &
        9.06360627208464109e-01_dp, 1.89121376587148360e+00_dp, 2.49284656759864021e+00_dp, &
        2.60478915581498249e+00_dp &
    ]
    real(dp), parameter :: expected_reg2_ll_mean(4) = [ &
        1.05761261984984922e+00_dp, 1.91640818828497395e+00_dp, 2.35620612633516036e+00_dp, &
        2.12419730298231979e+00_dp &
    ]
    real(dp), parameter :: expected_reg2_ll_grad(4,2) = reshape([ &
        9.01776295357941460e-01_dp, 3.05656514392546652e-01_dp, -3.43355795690255428e-01_dp, &
        -8.83317612309066358e-01_dp, 8.57901614538615909e-02_dp, 2.41916480819173663e-01_dp, &
        6.03619553196331871e-01_dp, 7.01681663644907472e-01_dp &
    ], [4,2])
    real(dp), parameter :: expected_kde_normal_bw(2) = [ &
        4.63182578270816270e-01_dp, 4.16187569670354363e-01_dp &
    ]
    real(dp), parameter :: expected_kde_normal_pdf(4) = [ &
        2.58992067999823383e-02_dp, 3.68524934891603442e-02_dp, 6.39731159590086890e-02_dp, &
        3.27599273272489522e-03_dp &
    ]
    real(dp), parameter :: expected_kde_normal_cdf(4) = [ &
        2.50738663073197497e-02_dp, 1.73049753151592905e-01_dp, 6.84042909945459132e-01_dp, &
        9.58109662868497525e-01_dp &
    ]
    real(dp), parameter :: expected_kde_fixed_pdf(4) = [ &
        3.37118811096354665e-02_dp, 3.84461933366455830e-02_dp, 6.34156086174980649e-02_dp, &
        3.81361258281970273e-03_dp &
    ]
    real(dp), parameter :: expected_kde_fixed_cdf(4) = [ &
        3.11261073725156850e-02_dp, 1.80804289171274640e-01_dp, 6.74906438808586806e-01_dp, &
        9.47780933074563903e-01_dp &
    ]
    real(dp), parameter :: expected_kde_one_pdf(5) = [ &
        1.98774472784642137e-01_dp, 2.22210195262312116e-01_dp, 2.22222202779998101e-01_dp, &
        2.19978901496466789e-01_dp, 2.34477494375801288e-02_dp &
    ]
    real(dp), parameter :: expected_kde_one_cdf(5) = [ &
        1.21378043416975792e-01_dp, 3.61112281136890867e-01_dp, 4.94444444914157011e-01_dp, &
        7.83013919630449751e-01_dp, 9.95288623249690807e-01_dp &
    ]

    do i=1,n1
        x1(i,1)=-1.7_dp+0.05_dp*real(mod(23*(i-1),90),dp)
        y1(i)=sin(1.2_dp*x1(i,1))+0.35_dp*x1(i,1)+0.07_dp*cos(real(i,dp)*0.43_dp)
    end do
    p1(:,1)=[-1.2_dp,-0.1_dp,0.5_dp,1.8_dp,3.3_dp]
    do i=1,n2
        x2(i,1)=-0.8_dp+0.027_dp*real(i,dp)+0.6_dp*sin(0.31_dp*real(i,dp))
        x2(i,2)=0.75_dp*cos(0.19_dp*real(i,dp))+0.02_dp*real(i,dp)
        y2(i)=1.0_dp+sin(x2(i,1))+0.2_dp*x2(i,2)**2+0.07_dp*cos(0.87_dp*real(i,dp))
    end do
    p2(1,:)=[0.1_dp,-0.6_dp]
    p2(2,:)=[1.5_dp,0.2_dp]
    p2(3,:)=[2.3_dp,1.7_dp]
    p2(4,:)=[3.5_dp,2.8_dp]

    reg=kernel_reg_fit(y1,x1,bw=[0.42_dp],reg_type='lc',xvals=p1)
    call good('1D local constant',reg%status,reg%message)
    call same('1D local constant mean',reg%eval_y,expected_reg1_lc_mean,2.0e-11_dp)
    prediction=reg%predict(p1,gradients)
    call same('local constant predict',prediction,reg%eval_y,5.0e-13_dp)
    call same('local constant gradient',gradients(:,1),reg%eval_gradient(:,1),5.0e-13_dp)
    ! Unlike statsmodels 0.14.6 LC marginal effects, use the true derivative.
    h=1.0e-4_dp
    do j=1,size(p1,1)
        p1(j,1)=p1(j,1)+h
        more=reg%predict(p1(j:j,:))
        p1(j,1)=p1(j,1)-2.0_dp*h
        prediction=reg%predict(p1(j:j,:))
        p1(j,1)=p1(j,1)+h
        deriv=(more(1)-prediction(1))/(2.0_dp*h)
        call same_scalar('LC derivative finite difference',gradients(j,1),deriv,1.0e-5_dp)
    end do

    reg=kernel_reg_fit(y1,x1,bw=[0.42_dp],reg_type='ll',xvals=p1)
    call good('1D local linear',reg%status,reg%message)
    call same('1D local linear mean',reg%eval_y,expected_reg1_ll_mean,3.0e-10_dp)
    call same('1D local linear derivative',reg%eval_gradient(:,1),expected_reg1_ll_grad(:,1),3.0e-10_dp)
    if (size(reg%fitted)/=n1 .or. size(reg%marginal_effects,1)/=n1) &
        error stop 'KernelReg returned wrong training shape'

    reg=kernel_reg_fit(y2,x2,bw=[0.48_dp,0.52_dp],reg_type='lc',xvals=p2)
    call good('2D local constant',reg%status,reg%message)
    call same('2D local constant mean',reg%eval_y,expected_reg2_lc_mean,3.0e-10_dp)

    reg=kernel_reg_fit(y2,x2,bw=[0.48_dp,0.52_dp],reg_type='ll',xvals=p2)
    call good('2D local linear',reg%status,reg%message)
    call same('2D local linear mean',reg%eval_y,expected_reg2_ll_mean,3.0e-10_dp)
    call same('2D gradient first component',reg%eval_gradient(:,1),expected_reg2_ll_grad(:,1),3.0e-10_dp)
    call same('2D gradient second component',reg%eval_gradient(:,2),expected_reg2_ll_grad(:,2),3.0e-10_dp)
    prediction=reg%predict(p2,gradients)
    call same('2D refit predictions',prediction,reg%eval_y,5.0e-13_dp)
    call same('2D refit slopes',gradients(:,2),reg%eval_gradient(:,2),5.0e-13_dp)

    kde=kde_multivariate_fit(x2)
    call good('2D normal reference KDE',kde%status,kde%message)
    call same('2D automatic bandwidth',kde%bw,expected_kde_normal_bw,1.0e-12_dp)
    call same('2D KDE PDF automatic',kde%pdf(p2),expected_kde_normal_pdf,1.0e-12_dp)
    call same('2D KDE CDF automatic',kde%cdf_at(p2),expected_kde_normal_cdf,1.0e-12_dp)
    kde=kde_multivariate_fit(x2,bw=[0.48_dp,0.52_dp])
    call good('2D fixed bandwidth KDE',kde%status,kde%message)
    call same('2D KDE PDF fixed',kde%pdf(p2),expected_kde_fixed_pdf,1.0e-12_dp)
    call same('2D KDE CDF fixed',kde%cdf_at(p2),expected_kde_fixed_cdf,1.0e-12_dp)
    kde=kde_multivariate_fit(x1,bw=[0.42_dp])
    call good('1D multivariate KDE',kde%status,kde%message)
    call same('1D KDE PDF',kde%pdf(p1),expected_kde_one_pdf,1.0e-12_dp)
    call same('1D KDE CDF',kde%cdf_at(p1),expected_kde_one_cdf,1.0e-12_dp)

    ! Validation and rank-deficiency cases.
    reg=kernel_reg_fit(y2,x2,bw=[-0.1_dp,0.52_dp])
    if (reg%status==0) error stop 'Negative bandwidth accepted'
    reg=kernel_reg_fit(y2,x2,bw=[0.2_dp])
    if (reg%status==0) error stop 'Wrong number of bandwidths accepted'
    reg=kernel_reg_fit(y2,x2,reg_type='xx')
    if (reg%status==0) error stop 'Unknown regression type accepted'
    reg=kernel_reg_fit(y2,x2,xvals=p1)
    if (reg%status==0) error stop 'Wrong xvals shape accepted'
    reg=kernel_reg_fit(y2,x2,bw_method='unknown')
    if (reg%status==0) error stop 'Unknown regression bandwidth method accepted'
    reg=kernel_reg_fit(y2,reshape([x2(:,1),2.0_dp*x2(:,1)],[n2,2]), &
                       bw=[0.48_dp,0.96_dp])
    if (reg%status==0) error stop 'Singular local-linear fit accepted'
    reg=kernel_reg_fit(y2,reshape([x2(:,1),2.0_dp*x2(:,1)],[n2,2]), &
                       bw=[0.48_dp,0.96_dp],reg_type='lc')
    if (reg%status/=0) error stop 'Local constant should support collinear predictors'
    kde=kde_multivariate_fit(x2,bw=[0.48_dp])
    if (kde%status==0) error stop 'KDE bandwidth shape accepted'
    kde=kde_multivariate_fit(x2,bw=[0.0_dp,0.52_dp])
    if (kde%status==0) error stop 'KDE zero bandwidth accepted'
    kde=kde_multivariate_fit(x2,bw_method='unknown')
    if (kde%status==0) error stop 'Unknown KDE bandwidth method accepted'
    kde=kde_multivariate_fit(reshape([1.0_dp,2.0_dp],[1,2]))
    if (kde%status==0) error stop 'KDE too few observations accepted'
    bad=ieee_value(0.0_dp,ieee_quiet_nan)
    x2(5,1)=bad
    kde=kde_multivariate_fit(x2)
    if (kde%status==0) error stop 'KDE accepted NaN data'
    reg=kernel_reg_fit(y2,x2)
    if (reg%status==0) error stop 'KernelReg accepted NaN data'
    print *, 'test_kernel_multivariate: PASS'
contains
    subroutine good(label,status,message)
        character(len=*), intent(in) :: label     !! test identification
        integer, intent(in) :: status             !! fit status code
        character(len=*), intent(in) :: message   !! error details
        if (status/=0) then
            print *, trim(label), ': ', trim(message)
            error stop 'Kernel fit did not converge'
        end if
    end subroutine good
    subroutine same_scalar(label,actual,expected,tol)
        character(len=*), intent(in) :: label  !! test label
        real(dp), intent(in) :: actual         !! Fortran output
        real(dp), intent(in) :: expected       !! Python reference
        real(dp), intent(in) :: tol            !! allowed relative or absolute error
        if (.not.ieee_is_finite(actual)) error stop 'Nonfinite result'
        if (abs(actual-expected)>tol*max(1.0_dp,abs(expected))) then
            print *, trim(label), actual,expected
            error stop 'Kernel numerical reference mismatch'
        end if
    end subroutine same_scalar
    subroutine same(label,actual,expected,tol)
        character(len=*), intent(in) :: label   !! test label
        real(dp), intent(in) :: actual(:)       !! actual vector
        real(dp), intent(in) :: expected(:)     !! reference vector
        real(dp), intent(in) :: tol             !! tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Kernel array shape mismatch'
        do j=1,size(actual)
            call same_scalar(label,actual(j),expected(j),tol)
        end do
    end subroutine same
end program test_kernel_multivariate
