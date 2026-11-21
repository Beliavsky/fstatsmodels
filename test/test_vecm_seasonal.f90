! Generated from statsmodels 0.14.6 by tools/generate_test_vecm_seasonal.py.
program test_vecm_seasonal
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_select_order, vecm_results, &
        vecm_order_results, vecm_wald_results
    implicit none
    integer, parameter :: dp=real64, n=240, k=3, steps=4
    real(dp) :: y(n,k), x(n,2), xi(n,2), xf(steps,2), xif(steps-1,2)
    real(dp) :: z,e1,e2,e3,t
    real(dp), allocatable :: r(:,:),q(:)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_order_results) :: selection
    type(vecm_wald_results) :: wald
    z=0.0_dp
    y=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.31_dp*sin(.39_dp*t*t)+.27_dp*cos(1.21_dp*t)+.12_dp*sin(.19_dp*t)
        e2=.19_dp*sin(.71_dp*t*t)+.31_dp*cos(.71_dp*t)+.16_dp*sin(1.1_dp*t)
        e3=.29_dp*cos(.57_dp*t*t)+.27_dp*sin(.99_dp*t)+.11_dp*cos(1.23_dp*t*t)
        z=.65_dp*z+e2
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.035_dp+e1
        y(i,2)=.75_dp*y(i,1)+z
        y(i,3)=y(i,3)+.022_dp+e3+.13_dp*e1
        x(i,:)=[sin(.21_dp*t),cos(.13_dp*t*t)]
        xi(i,:)=[sin(.08_dp*t),cos(.051_dp*t)]
    end do
    do i=1,steps
        t=real(n+i,dp)
        xf(i,:)=[sin(.21_dp*t),cos(.13_dp*t*t)]
        if (i<steps) xif(i,:)=[sin(.08_dp*t),cos(.051_dp*t)]
    end do
    selection=vecm_select_order(y,4,ic='bic',deterministic='n',seasons=0)
    if (selection%status/=0) then
        print *,trim(selection%message)
        error stop 'selection failed'
    end if
    call assert_close('selection n aic',maxval(abs(reshape(selection%aic,[5])-[ &
        -7.71392072187937838e+00_dp, -8.46119286103755464e+00_dp, -8.53194678859615685e+00_dp, &
        -8.63713328570331385e+00_dp, -8.72766423041701778e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_aic/=4) error stop 'selection n aic'
    call assert_close('selection n bic',maxval(abs(reshape(selection%bic,[5])-[ &
        -7.53726103605074016e+00_dp, -8.15203841083743797e+00_dp, -8.09029757402456262e+00_dp, &
        -8.06298930676024028e+00_dp, -8.02102548710246666e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_bic/=1) error stop 'selection n bic'
    call assert_close('selection n hqic',maxval(abs(reshape(selection%hqic,[5])-[ &
        -7.64269966243615961e+00_dp, -8.33655600701192157e+00_dp, -8.35389413998810859e+00_dp, &
        -8.40566484251285218e+00_dp, -8.44277999264414269e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_hqic/=4) error stop 'selection n hqic'
    call assert_close('selection n fpe',maxval(abs(reshape(selection%fpe,[5])-[ &
        4.46571579875869589e-04_dp, 2.11530793636470347e-04_dp, 1.97101346452684421e-04_dp, &
        1.77454896344172780e-04_dp, 1.62143106248801867e-04_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_fpe/=4) error stop 'selection n fpe'
    if (selection%selected_lag/=selection%selected_bic) error stop 'criterion not respected'
    selection=vecm_select_order(y,4,ic='bic',deterministic='co',seasons=4)
    if (selection%status/=0) then
        print *,trim(selection%message)
        error stop 'selection failed'
    end if
    call assert_close('selection co aic',maxval(abs(reshape(selection%aic,[5])-[ &
        -7.62622149923459958e+00_dp, -8.38237865145464234e+00_dp, -8.44946359954958126e+00_dp, &
        -8.55333619200892770e+00_dp, -8.64132550241108000e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_aic/=4) error stop 'selection co aic'
    call assert_close('selection co bic',maxval(abs(reshape(selection%bic,[5])-[ &
        -7.27290212757732402e+00_dp, -7.89656451542588833e+00_dp, -7.83115469914934792e+00_dp, &
        -7.80253252723721591e+00_dp, -7.75802707326789065e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_bic/=1) error stop 'selection co bic'
    call assert_close('selection co hqic',maxval(abs(reshape(selection%hqic,[5])-[ &
        -7.48377938034816204e+00_dp, -8.18652073798579138e+00_dp, -8.20018989149831334e+00_dp, &
        -8.25064668937524637e+00_dp, -8.28522020519498525e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_hqic/=4) error stop 'selection co hqic'
    call assert_close('selection co fpe',maxval(abs(reshape(selection%fpe,[5])-[ &
        4.87537893248773360e-04_dp, 2.28911918664796081e-04_dp, 2.14105896213049381e-04_dp, &
        1.93047039450490926e-04_dp, 1.76871469676673768e-04_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_fpe/=4) error stop 'selection co fpe'
    if (selection%selected_lag/=selection%selected_bic) error stop 'criterion not respected'
    selection=vecm_select_order(y,4,ic='bic',deterministic='colo',seasons=4,exog=x,exog_coint=xi)
    if (selection%status/=0) then
        print *,trim(selection%message)
        error stop 'selection failed'
    end if
    call assert_close('selection colo aic',maxval(abs(reshape(selection%aic,[5])-[ &
        -7.55096097675425337e+00_dp, -8.36839182494443179e+00_dp, -8.41653595888025663e+00_dp, &
        -8.51803484206394046e+00_dp, -8.63914178062972660e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_aic/=4) error stop 'selection colo aic'
    call assert_close('selection colo bic',maxval(abs(reshape(selection%bic,[5])-[ &
        -6.97681699781118070e+00_dp, -7.66175308162988067e+00_dp, -7.57740245119422795e+00_dp, &
        -7.54640657000643156e+00_dp, -7.53501874420073925e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_bic/=1) error stop 'selection colo bic'
    call assert_close('selection colo hqic',maxval(abs(reshape(selection%hqic,[5])-[ &
        -7.31949253356379170e+00_dp, -8.08350758717155671e+00_dp, -8.07823592652496636e+00_dp, &
        -8.12631901512623500e+00_dp, -8.19401015910960773e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_hqic/=4) error stop 'selection colo hqic'
    call assert_close('selection colo fpe',maxval(abs(reshape(selection%fpe,[5])-[ &
        5.25783105358015868e-04_dp, 2.32235448826038308e-04_dp, 2.21414341391287518e-04_dp, &
        2.00161661150654295e-04_dp, 1.77468513755637251e-04_dp &
    ])),3.00000000000000008e-06_dp)
    if (selection%selected_fpe/=4) error stop 'selection colo fpe'
    if (selection%selected_lag/=selection%selected_bic) error stop 'criterion not respected'
    fit=vecm_fit(y,1,1,deterministic='n',seasons=4,first_season=0)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'seasonal fit failed'
    end if
    call assert_close('n0 llf',fit%llf-(8.60786969518812839e+00_dp),3.00000000000000008e-06_dp)
    call assert_close('n0 alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
        1.26821026232243426e-02_dp, 3.86601365389467988e-01_dp, 3.71111784680452014e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 beta',maxval(abs(reshape(fit%beta,[3])-[ &
        1.00000000000000000e+00_dp, -1.36404042963952832e+00_dp, 2.16424424436608143e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 gamma',maxval(abs(reshape(fit%gamma,[9])-[ &
        2.56618929278043750e-01_dp, -3.93235212831205494e-01_dp, 1.00926717471733748e-01_dp, &
        8.68661798105413267e-03_dp, 7.16456213986738089e-01_dp, -1.92083316990119997e-02_dp, &
        7.38051018454776303e-02_dp, 7.92213708415251405e-02_dp, 1.99989807933381253e-01_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 seasonal',maxval(abs(reshape(fit%seasonal,[9])-[ &
        3.47246031035100804e-03_dp, -3.28620075512311358e-02_dp, -3.00943579870643248e-02_dp, &
        4.35405587338815736e-02_dp, 8.75666260488693581e-03_dp, -6.51768591552929696e-03_dp, &
        5.34144976996059340e-02_dp, -7.81265973072266251e-03_dp, -1.52584601760477456e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
        7.12777730038441915e-02_dp, 5.29906858348305893e-02_dp, 9.87113824026416252e-03_dp, &
        5.29906858348305893e-02_dp, 7.50754822609048661e-02_dp, 9.51441944695026638e-03_dp, &
        9.87113824026416252e-03_dp, 9.51441944695026638e-03_dp, 7.49141909423636648e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 stderr season',maxval(abs(reshape(fit%stderr_seasonal,[9])-[ &
        4.91723849691508424e-02_dp, 5.04653485644285735e-02_dp, 5.04111098247221057e-02_dp, &
        4.91111866985853435e-02_dp, 5.04025411155410372e-02_dp, 5.03483698795171714e-02_dp, &
        4.87946904481634872e-02_dp, 5.00777227524111246e-02_dp, 5.00239006220439264e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('n0 forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
        9.75312146447717687e+00_dp, 9.79120325087070142e+00_dp, 9.82920672699330922e+00_dp, &
        9.81440852227085081e+00_dp, 7.31624246005763545e+00_dp, 7.31023177895385246e+00_dp, &
        7.28302390398956234e+00_dp, 7.27737953116676373e+00_dp, 7.32575265545827392e+00_dp, &
        7.32913794122404738e+00_dp, 7.33068041401710246e+00_dp, 7.35030094882915641e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (allocated(r)) deallocate(r)
    if (allocated(q)) deallocate(q)
    allocate(r(2,k),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,2)=1.0_dp
    q=0.0_dp
    wald=fit%wald_alpha_joint(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'joint alpha restriction failed'
    call assert_close('n0 joint alpha',wald%statistic-(2.17361565518295919e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('n0 joint alpha p',wald%pvalue-(6.31736192803576489e-48_dp),3.00000000000000008e-06_dp)
    q=[.02_dp,-.04_dp]
    wald=fit%wald_alpha_joint(r,q)
    call assert_close('n0 nonzero alpha',wald%statistic-(2.85081943257442163e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('n0 nonzero alpha p',wald%pvalue-(1.24520993340401080e-62_dp),3.00000000000000008e-06_dp)
    deallocate(r,q)
    allocate(r(2,18),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,11)=1.0_dp
    q=0.0_dp
    wald=fit%wald_short_run(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'short run restriction failed'
    call assert_close('n0 wald short',wald%statistic-(1.12147845240704740e+01_dp),3.00000000000000008e-06_dp)
    call assert_close('n0 wald short p',wald%pvalue-(3.67062892629440056e-03_dp),3.00000000000000008e-06_dp)
    q=[.01_dp,-.02_dp]
    wald=fit%wald_short_run(r,q)
    call assert_close('n0 nonzero short',wald%statistic-(9.88126916932793442e+00_dp),3.00000000000000008e-06_dp)
    call assert_close('n0 nonzero short p',wald%pvalue-(7.15005961417613037e-03_dp),3.00000000000000008e-06_dp)
    ! The test must reject nonconformable and singular restrictions.
    wald=fit%wald_alpha_joint(r)
    if (wald%status==0) error stop 'wrong-sized joint alpha accepted'
    r(2,:)=r(1,:)
    wald=fit%wald_short_run(r)
    if (wald%status==0) error stop 'singular short-run restriction accepted'
    fit=vecm_fit(y,1,1,deterministic='co',seasons=4,first_season=2)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'seasonal fit failed'
    end if
    call assert_close('co2 llf',fit%llf-(1.04858752400098183e+01_dp),3.00000000000000008e-06_dp)
    call assert_close('co2 alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
        1.19990059071913499e-02_dp, 3.85304466682831193e-01_dp, 3.27094931252792931e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 beta',maxval(abs(reshape(fit%beta,[3])-[ &
        1.00000000000000000e+00_dp, -1.37012271596233504e+00_dp, 3.65157680309950231e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 gamma',maxval(abs(reshape(fit%gamma,[9])-[ &
        2.44469357675631827e-01_dp, -3.99007542370887536e-01_dp, 9.45707478800269646e-02_dp, &
        9.47113553010102242e-03_dp, 7.16586794032144314e-01_dp, -2.13182329470929070e-02_dp, &
        6.56231810350347278e-02_dp, 7.26692626811263898e-02_dp, 1.94731942781691647e-01_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 seasonal',maxval(abs(reshape(fit%seasonal,[9])-[ &
        1.00193920032804265e-02_dp, -1.62836398415288283e-02_dp, -8.69638266303176220e-03_dp, &
        -4.31718962420885588e-02_dp, -8.43296668705253820e-03_dp, 6.76472775807632383e-03_dp, &
        -3.97583016259287492e-02_dp, -4.13189200615971253e-02_dp, -2.33436605232796024e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
        7.05560757816618422e-02_dp, 5.25402795295425856e-02_dp, 9.38173228633883138e-03_dp, &
        5.25402795295425856e-02_dp, 7.47101508788881458e-02_dp, 9.53919139039523939e-03_dp, &
        9.38173228633883138e-03_dp, 9.53919139039523939e-03_dp, 7.46288923216168326e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 stderr season',maxval(abs(reshape(fit%stderr_seasonal,[9])-[ &
        4.87729160619276153e-02_dp, 5.01881653251663173e-02_dp, 5.01608642999296916e-02_dp, &
        4.88625125426066717e-02_dp, 5.02803616371351181e-02_dp, 5.02530104595603141e-02_dp, &
        4.89630269195367937e-02_dp, 5.03837926511946435e-02_dp, 5.03563852099029527e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('co2 forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
        9.77739802514426692e+00_dp, 9.84916818804609484e+00_dp, 9.92397050680945902e+00_dp, &
        9.94707559137943065e+00_dp, 7.33705085178690730e+00_dp, 7.35677513092507240e+00_dp, &
        7.35555816764139436e+00_dp, 7.37585328973204657e+00_dp, 7.34286886933676897e+00_dp, &
        7.37023552174852892e+00_dp, 7.39792870324744456e+00_dp, 7.44441412679991288e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (allocated(r)) deallocate(r)
    if (allocated(q)) deallocate(q)
    allocate(r(2,k),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,2)=1.0_dp
    q=0.0_dp
    wald=fit%wald_alpha_joint(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'joint alpha restriction failed'
    call assert_close('co2 joint alpha',wald%statistic-(2.18533733375634000e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('co2 joint alpha p',wald%pvalue-(3.51562660682538997e-48_dp),3.00000000000000008e-06_dp)
    q=[.02_dp,-.04_dp]
    wald=fit%wald_alpha_joint(r,q)
    call assert_close('co2 nonzero alpha',wald%statistic-(2.86831144554399259e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('co2 nonzero alpha p',wald%pvalue-(5.19288064838349899e-63_dp),3.00000000000000008e-06_dp)
    deallocate(r,q)
    allocate(r(2,21),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,14)=1.0_dp
    q=0.0_dp
    wald=fit%wald_short_run(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'short run restriction failed'
    call assert_close('co2 wald short',wald%statistic-(9.57661454042660942e+00_dp),3.00000000000000008e-06_dp)
    call assert_close('co2 wald short p',wald%pvalue-(8.32654004184046198e-03_dp),3.00000000000000008e-06_dp)
    q=[.01_dp,-.02_dp]
    wald=fit%wald_short_run(r,q)
    call assert_close('co2 nonzero short',wald%statistic-(8.78230419209010726e+00_dp),3.00000000000000008e-06_dp)
    call assert_close('co2 nonzero short p',wald%pvalue-(1.23864506160939122e-02_dp),3.00000000000000008e-06_dp)
    ! The test must reject nonconformable and singular restrictions.
    wald=fit%wald_alpha_joint(r)
    if (wald%status==0) error stop 'wrong-sized joint alpha accepted'
    r(2,:)=r(1,:)
    wald=fit%wald_short_run(r)
    if (wald%status==0) error stop 'singular short-run restriction accepted'
    fit=vecm_fit(y,1,1,deterministic='colo',seasons=4,first_season=1,exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'seasonal fit failed'
    end if
    call assert_close('colo1 llf',fit%llf-(1.58787119754816786e+01_dp),3.00000000000000008e-06_dp)
    call assert_close('colo1 alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
        5.84019831707175991e-03_dp, 3.98028638737346452e-01_dp, 3.14862494340628352e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 beta',maxval(abs(reshape(fit%beta,[3])-[ &
        1.00000000000000000e+00_dp, -1.33625063478981465e+00_dp, 3.87774691423827950e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 gamma',maxval(abs(reshape(fit%gamma,[9])-[ &
        2.54663768294967119e-01_dp, -3.93581091971637043e-01_dp, 1.00197917947699472e-01_dp, &
        9.02128819996708513e-03_dp, 7.21302938881208222e-01_dp, -1.96952872477719129e-02_dp, &
        7.23758215828662205e-02_dp, 7.99286657383768695e-02_dp, 1.90953962467155292e-01_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 seasonal',maxval(abs(reshape(fit%seasonal,[9])-[ &
        -4.87013187139189035e-02_dp, 1.17745328823400195e-02_dp, 1.86748863374946832e-02_dp, &
        -4.74078217736153829e-02_dp, -2.34032293858325025e-02_dp, -1.30996908140344863e-02_dp, &
        -5.62920786571826683e-03_dp, 2.02703293887873531e-02_dp, 1.14750766313421061e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
        6.95209331756847515e-02_dp, 5.21805094581184320e-02_dp, 8.96374011060931467e-03_dp, &
        5.21805094581184320e-02_dp, 7.40200954703987557e-02_dp, 9.35493660975556668e-03_dp, &
        8.96374011060931467e-03_dp, 9.35493660975556668e-03_dp, 7.38387954316624268e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 stderr season',maxval(abs(reshape(fit%stderr_seasonal,[9])-[ &
        4.82524072867931836e-02_dp, 4.97892986738976764e-02_dp, 4.97282859454169709e-02_dp, &
        4.84530626191217104e-02_dp, 4.99963450956945402e-02_dp, 4.99350786486949458e-02_dp, &
        4.84686443964907065e-02_dp, 5.00124231695341301e-02_dp, 4.99511370201651470e-02_dp &
    ])),3.00000000000000008e-06_dp)
    call assert_close('colo1 forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
        9.77753761307583424e+00_dp, 9.84919763647920021e+00_dp, 9.93077489922233347e+00_dp, &
        9.98949798411862488e+00_dp, 7.32519052056668230e+00_dp, 7.33420589708277504e+00_dp, &
        7.33891991625733198e+00_dp, 7.40296183479738179e+00_dp, 7.30861246669043041e+00_dp, &
        7.28845749559218969e+00_dp, 7.26627497161262603e+00_dp, 7.27713708612539367e+00_dp &
    ])),3.00000000000000008e-06_dp)
    if (allocated(r)) deallocate(r)
    if (allocated(q)) deallocate(q)
    allocate(r(2,k),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,2)=1.0_dp
    q=0.0_dp
    wald=fit%wald_alpha_joint(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'joint alpha restriction failed'
    call assert_close('colo1 joint alpha',wald%statistic-(2.27764762823090734e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('colo1 joint alpha p',wald%pvalue-(3.47944653042686505e-50_dp),3.00000000000000008e-06_dp)
    q=[.02_dp,-.04_dp]
    wald=fit%wald_alpha_joint(r,q)
    call assert_close('colo1 nonzero alpha',wald%statistic-(2.95987761852580832e+02_dp),3.00000000000000008e-06_dp)
    call assert_close('colo1 nonzero alpha p',wald%pvalue-(5.33425973245301540e-65_dp),3.00000000000000008e-06_dp)
    deallocate(r,q)
    allocate(r(2,30),q(2))
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,14)=1.0_dp
    q=0.0_dp
    wald=fit%wald_short_run(r,q)
    if (wald%status/=0 .or. wald%df/=2) error stop 'short run restriction failed'
    call assert_close('colo1 wald short',wald%statistic-(1.05499131606095915e+01_dp),3.00000000000000008e-06_dp)
    call assert_close('colo1 wald short p',wald%pvalue-(5.11817893321742882e-03_dp),3.00000000000000008e-06_dp)
    q=[.01_dp,-.02_dp]
    wald=fit%wald_short_run(r,q)
    call assert_close('colo1 nonzero short',wald%statistic-(1.01594010263688723e+01_dp),3.00000000000000008e-06_dp)
    call assert_close('colo1 nonzero short p',wald%pvalue-(6.22177207565383951e-03_dp),3.00000000000000008e-06_dp)
    ! The test must reject nonconformable and singular restrictions.
    wald=fit%wald_alpha_joint(r)
    if (wald%status==0) error stop 'wrong-sized joint alpha accepted'
    r(2,:)=r(1,:)
    wald=fit%wald_short_run(r)
    if (wald%status==0) error stop 'singular short-run restriction accepted'
    fit=vecm_fit(y,1,1,seasons=1)
    if (fit%status==0) error stop 'invalid seasons accepted'
    fit=vecm_fit(y,1,1,first_season=1)
    if (fit%status==0) error stop 'first season without seasons accepted'
    selection=vecm_select_order(y,-1)
    if (selection%status==0) error stop 'negative order accepted'
    print *, 'VECM seasonality, lag-order and Wald reference tests passed'
contains
    subroutine assert_close(label,diff,tolerance)
        character(len=*),intent(in) :: label
        real(dp),intent(in) :: diff,tolerance
        if (abs(diff)>tolerance) then
            print *, trim(label), diff, tolerance
            error stop 'reference mismatch'
        end if
    end subroutine assert_close
end program test_vecm_seasonal
