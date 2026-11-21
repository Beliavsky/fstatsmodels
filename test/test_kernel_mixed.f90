! SPDX-License-Identifier: MIT
! Mixed continuous, unordered, ordered kernels compared with statsmodels 0.14.6.
program test_kernel_mixed
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_kernel, only: kernel_reg_fit, kernel_reg_results, &
        kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, n=72, ncv=42
    real(dp) :: x(n,3), y(n), points(4,3), xcv(ncv,2), ycv(ncv), ycv_ll(ncv)
    real(dp), allocatable :: values(:), gradients(:,:)
    type(kernel_reg_results) :: reg
    type(kde_multivariate_results) :: kde
    integer :: i
    real(dp), parameter :: expected_cuo_lc_mean(4)=[ &
        2.16343459364050350e+00_dp, 2.16796993286602380e+00_dp, 1.75386336306845259e+00_dp, &
        1.90310832176782951e+00_dp &
    ]
    real(dp), parameter :: expected_uo_lc_mean(4)=[ &
        1.97271987257676740e+00_dp, 2.03619410572799087e+00_dp, 2.20795646513415855e+00_dp, &
        2.06405115130283345e+00_dp &
    ]
    real(dp), parameter :: expected_cuo_ll_mean(4)=[ &
        2.32551556243725788e+00_dp, 2.31830498452050016e+00_dp, 1.55564561573930638e+00_dp, &
        1.60001679883791148e+00_dp &
    ]
    real(dp), parameter :: expected_cuo_ll_gradient(4,3)=reshape([ &
        -3.92447801686943265e-01_dp, -7.41391223924137588e-01_dp, -7.76232277636883516e-01_dp, &
        -6.25985024415864899e-01_dp, -9.58554233401232025e-03_dp, 1.00942829684448121e-01_dp, &
        -2.24457646701017755e-01_dp, 9.07302153203028983e-02_dp, 1.37289686582689807e-01_dp, &
        1.49348309375770594e-01_dp, 1.24928100411050735e-01_dp, 1.38834684662032970e-01_dp &
    ], [4,3])
    real(dp), parameter :: expected_uo_ll_mean(4)=[ &
        1.93542887434729405e+00_dp, 2.03152592012472555e+00_dp, 2.23655517774683998e+00_dp, &
        2.07858389936952648e+00_dp &
    ]
    real(dp), parameter :: expected_cuo_pdf(4)=[ &
        3.06025275188755372e-02_dp, 3.47873368249052642e-02_dp, 1.57981997994199701e-02_dp, &
        2.54290826551541380e-02_dp &
    ]
    real(dp), parameter :: expected_cuo_cdf(4)=[ &
        3.92407227786414417e-02_dp, 2.30605386373634924e-01_dp, 6.04296682838999288e-01_dp, &
        7.36809304915505836e-02_dp &
    ]
    real(dp), parameter :: expected_uo_pdf(4)=[ &
        9.08300781249999911e-02_dp, 9.36472656249999758e-02_dp, 7.38068945312499863e-02_dp, &
        8.46127929687499752e-02_dp &
    ]
    real(dp), parameter :: expected_uo_cdf(4)=[ &
        1.75442871093749980e-01_dp, 4.26794746093749955e-01_dp, 7.24802343749999967e-01_dp, &
        8.46127929687499752e-02_dp &
    ]
    real(dp), parameter :: expected_cuo_reference_bw(3)=[ &
        4.17862071188149220e-01_dp, 4.67361795489511622e-01_dp, 6.26369226525008038e-01_dp &
    ]
    real(dp), parameter :: expected_cuo_reference_pdf(4)=[ &
        2.28909916332404526e-02_dp, 2.62369696995988916e-02_dp, 1.40383503206388139e-02_dp, &
        1.97745029708657934e-02_dp &
    ]
    real(dp), parameter :: expected_cu_cv_lc(2)=[ &
        1.55196020827992776e-01_dp, 4.92313638345486665e-02_dp &
    ]
    real(dp), parameter :: expected_cu_cv_ll(2)=[ &
        1.19098146513469352e-01_dp, 7.19290287033437781e-02_dp &
    ]
    real(dp), parameter :: expected_cu_cv_ml(2)=[ &
        2.92416919065924596e-01_dp, 1.48623385188008161e-01_dp &
    ]
    real(dp), parameter :: expected_cu_cv_ml_pdf(3)=[ &
        1.66826658902195862e-01_dp, 1.79197696711350801e-01_dp, 1.61034508395080184e-01_dp &
    ]
    real(dp), parameter :: expected_cu_cv_ls(2)=[ &
        3.62748741476656977e-01_dp, 1.22394726220215008e-01_dp &
    ]
    real(dp), parameter :: expected_cu_cv_ls_pdf(3)=[ &
        1.68077514875277917e-01_dp, 1.70882737953736458e-01_dp, 1.49465767861182736e-01_dp &
    ]

    do i=1,n
        x(i,1)=sin(0.27_dp*real(i,dp))+0.019_dp*real(i,dp)
        x(i,2)=real(mod(3*i+i/7,3),dp)
        x(i,3)=real(mod(i/5,4),dp)
        y(i)=1.2_dp+cos(x(i,1))+merge(0.42_dp,0.0_dp,x(i,2)==1.0_dp) &
             +0.11_dp*x(i,3)+0.04_dp*sin(1.3_dp*real(i,dp))
    end do
    points(1,:)=[0.10_dp,0.0_dp,1.0_dp]
    points(2,:)=[0.95_dp,1.0_dp,2.0_dp]
    points(3,:)=[1.60_dp,2.0_dp,3.0_dp]
    points(4,:)=[1.20_dp,0.0_dp,0.0_dp]

    reg=kernel_reg_fit(y,x,bw=[0.45_dp,0.30_dp,0.55_dp],reg_type='lc',var_type='cuo',xvals=points)
    call check_status('mixed local constant',reg%status,reg%message)
    call close_array('mixed lc',reg%eval_y,expected_cuo_lc_mean,2.0e-11_dp)
    values=reg%predict(points,gradients)
    call close_array('LC predict',values,reg%eval_y,2.0e-12_dp)
    call close_array('discrete lc slope 1',gradients(:,2),[0.0_dp,0.0_dp,0.0_dp,0.0_dp],1.0e-14_dp)
    call close_array('discrete lc slope 2',gradients(:,3),[0.0_dp,0.0_dp,0.0_dp,0.0_dp],1.0e-14_dp)
    reg=kernel_reg_fit(y,x,bw=[0.45_dp,0.30_dp,0.55_dp],reg_type='ll',var_type='cuo',xvals=points)
    call check_status('mixed local linear',reg%status,reg%message)
    call close_array('mixed ll',reg%eval_y,expected_cuo_ll_mean,3.0e-11_dp)
    call close_array('mixed ll grads',reshape(reg%eval_gradient,[12]), &
                     reshape(expected_cuo_ll_gradient,[12]),3.0e-10_dp)
    reg=kernel_reg_fit(y,x(:,2:3),bw=[0.30_dp,0.55_dp],reg_type='lc', &
                       var_type='uo',xvals=points(:,2:3))
    call check_status('discrete-only lc',reg%status,reg%message)
    call close_array('discrete-only lc',reg%eval_y,expected_uo_lc_mean,3.0e-11_dp)
    reg=kernel_reg_fit(y,x(:,2:3),bw=[0.30_dp,0.55_dp],reg_type='ll', &
                       var_type='uo',xvals=points(:,2:3))
    call check_status('discrete-only ll',reg%status,reg%message)
    call close_array('discrete-only ll',reg%eval_y,expected_uo_ll_mean,3.0e-11_dp)

    kde=kde_multivariate_fit(x,bw=[0.45_dp,0.30_dp,0.55_dp],var_type='cuo')
    call check_status('mixed KDE',kde%status,kde%message)
    values=kde%pdf(points)
    call close_array('mixed pdf',values,expected_cuo_pdf,2.0e-12_dp)
    values=kde%cdf_at(points)
    call close_array('mixed cdf',values,expected_cuo_cdf,2.0e-12_dp)
    kde=kde_multivariate_fit(x(:,2:3),bw=[0.30_dp,0.55_dp],var_type='uo')
    call check_status('discrete KDE',kde%status,kde%message)
    call close_array('discrete KDE PDF',kde%pdf(points(:,2:3)),expected_uo_pdf,2.0e-12_dp)
    call close_array('discrete KDE CDF',kde%cdf_at(points(:,2:3)),expected_uo_cdf,2.0e-12_dp)
    kde=kde_multivariate_fit(x,var_type='cuo')
    call check_status('mixed normal reference',kde%status,kde%message)
    call close_array('mixed normal bandwidths',kde%bw,expected_cuo_reference_bw,3.0e-12_dp)
    call close_array('mixed normal pdf',kde%pdf(points),expected_cuo_reference_pdf,2.0e-12_dp)

    do i=1,ncv
        xcv(i,1)=sin(0.37_dp*real(i,dp))+0.016_dp*real(i,dp)
        xcv(i,2)=real(mod(i/5,3),dp)
        ycv(i)=sin(1.4_dp*xcv(i,1))+merge(0.35_dp,0.0_dp,xcv(i,2)==1.0_dp) &
              +0.04_dp*cos(0.43_dp*real(i,dp))
        ycv_ll(i)=sin(1.4_dp*xcv(i,1))+merge(0.15_dp,0.0_dp,xcv(i,2)==1.0_dp) &
              +0.04_dp*cos(0.43_dp*real(i,dp))
    end do
    reg=kernel_reg_fit(ycv,xcv,reg_type='lc',var_type='cu',bw_method='cv_ls')
    call check_status('mixed regression lc cv',reg%status,reg%message)
    call close_array('mixed regression lc bw',reg%bw,expected_cu_cv_lc,2.0e-3_dp)
    if (.not.ieee_is_finite(reg%cv_score)) error stop 'Mixed CV-LS invalid score'
    reg=kernel_reg_fit(ycv_ll,xcv,reg_type='ll',var_type='cu',bw_method='cv_ls')
    call check_status('mixed regression ll cv',reg%status,reg%message)
    call close_array('mixed regression ll bw',reg%bw,expected_cu_cv_ll,3.0e-3_dp)
    kde=kde_multivariate_fit(xcv,var_type='cu',bw_method='cv_ml')
    call check_status('mixed kde cv_ml',kde%status,kde%message)
    call close_array('mixed kde ml bw',kde%bw,expected_cu_cv_ml,3.0e-3_dp)
    call close_array('mixed kde ml pdf',kde%pdf(xcv(1:3,:)),expected_cu_cv_ml_pdf,1.0e-3_dp)
    kde=kde_multivariate_fit(xcv,var_type='cu',bw_method='cv_ls')
    call check_status('mixed kde cv_ls',kde%status,kde%message)
    call close_array('mixed kde ls bw',kde%bw,expected_cu_cv_ls,3.0e-3_dp)
    call close_array('mixed kde ls pdf',kde%pdf(xcv(1:3,:)),expected_cu_cv_ls_pdf,1.0e-3_dp)

    ! Invalid type, negative/out-of-domain bandwidth, and noninteger ordered labels.
    reg=kernel_reg_fit(y,x,var_type='cuz')
    if (reg%status==0) error stop 'Invalid var_type accepted'
    reg=kernel_reg_fit(y,x,bw=[0.45_dp,0.90_dp,0.55_dp],var_type='cuo')
    if (reg%status==0) error stop 'Invalid unordered bandwidth accepted'
    kde=kde_multivariate_fit(x,bw=[0.45_dp,0.30_dp,1.0_dp],var_type='cuo')
    if (kde%status==0) error stop 'Invalid ordered bandwidth accepted'
    kde=kde_multivariate_fit(x,var_type='cu')
    if (kde%status==0) error stop 'Wrong var_type length accepted'
    kde=kde_multivariate_fit(x,var_type='ooo')
    if (kde%status==0) error stop 'Noninteger ordered values accepted'
    kde=kde_multivariate_fit(x(1:12,2:3),var_type='uo',bw=[0.3_dp,0.5_dp])
    ! Some categories can repeat; all-constant must be rejected.
    kde=kde_multivariate_fit(spread([1.0_dp,2.0_dp],1,10),var_type='uo',bw=[0.3_dp,0.5_dp])
    if (kde%status==0) error stop 'Constant categorical variable accepted'
    print *, 'mixed kernel regression / KDE tests passed'
contains
    subroutine check_status(label,status,message)
        character(len=*), intent(in) :: label   !! test name
        integer, intent(in) :: status           !! zero indicates success
        character(len=*), intent(in) :: message !! fitting result
        if (status/=0) then
            print *, trim(label),': ',trim(message)
            error stop 'Mixed kernel fit failed'
        end if
    end subroutine check_status

    subroutine close_array(label,actual,expected,tol)
        character(len=*), intent(in) :: label !! test name
        real(dp), intent(in) :: actual(:) !! observed test values
        real(dp), intent(in) :: expected(:) !! Python statsmodels reference
        real(dp), intent(in) :: tol !! absolute tolerance
        if (size(actual)/=size(expected)) error stop 'Mixed kernel output length'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite mixed kernel result'
        if (maxval(abs(actual-expected))>tol) then
            print *, trim(label),' max diff:',maxval(abs(actual-expected))
            print *, 'Actual:',actual
            print *, 'Expected:',expected
            error stop 'Mixed kernel reference mismatch'
        end if
    end subroutine close_array
end program test_kernel_mixed
