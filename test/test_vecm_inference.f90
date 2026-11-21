! Generated numerical reference checks (statsmodels 0.14.6).
program test_vecm_inference
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: vecm_fit, vecm_results, vecm_wald_results
    implicit none
    integer, parameter :: dp=real64, n=240, k=3, steps=4
    real(dp) :: y(n,k), x(n,2), xi(n,2), xf(steps,2), xif(steps-1,2)
    real(dp) :: z,e1,e2,e3,t
    real(dp) :: restraint(1,1)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_wald_results) :: test
    real(dp), allocatable :: bounds(:,:,:)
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
    restraint(1,1)=1.0_dp
    fit=vecm_fit(y,1,1,deterministic='lo')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'lo failed'
    end if
    call assert_close('lo llf',fit%llf-(7.77169866695555811e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('lo alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            7.17699029834508416e-03_dp, 3.91952527300928610e-01_dp, 3.54438651895325960e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.33516674803073387e+00_dp, 3.15115122027385466e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.69943173657318464e-02_dp, 3.80911196503396915e-02_dp, 3.79415913230244720e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.80362642576621923e-02_dp, 3.50509302578579443e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.92561076019165506e-02_dp, 8.16058814611695799e-02_dp, 8.12855340661340492e-02_dp, &
            6.36502256512252035e-02_dp, 6.55373185314613443e-02_dp, 6.52800489708211945e-02_dp, &
            6.28939909586115203e-02_dp, 6.47586630997282336e-02_dp, 6.45044501844513757e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            1.94002506584786766e-01_dp, 1.02898662706396244e+01_dp, 9.34169178297586167e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.46173919221785864e-01_dp, 0.00000000000000000e+00_dp, 3.50216631891069330e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.13210732388044555e+00_dp, -4.90198590321619765e+00_dp, 1.24575148752290010e+00_dp, &
            1.09886324494987656e-01_dp, 1.08832080722182205e+01_dp, -3.38547087970390737e-01_dp, &
            1.07901950651194456e+00_dp, 1.08731108692947287e+00_dp, 3.03889914071091960e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.73556419079190505e-03_dp, 9.48726459171211900e-07_dp, 2.12855644775036046e-01_dp, &
            9.12499528331215615e-01_dp, 0.00000000000000000e+00_dp, 7.34950948581214014e-01_dp, &
            2.80579031976362803e-01_dp, 2.76899350452387782e-01_dp, 2.37444333809788688e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.12640188150168857e-02_dp, 5.31517641487378456e-02_dp, 9.67486585781808517e-03_dp, &
            5.31517641487378456e-02_dp, 7.55523106520196858e-02_dp, 9.70575359621068945e-03_dp, &
            9.67486585781808517e-03_dp, 9.70575359621068945e-03_dp, 7.49603072193484182e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo trend',maxval(abs(reshape(fit%trend,[3])-[ &
            1.67053325111663300e-04_dp, -3.70146559835764514e-04_dp, 3.30510624763881165e-05_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo stderr_trend',maxval(abs(reshape(fit%stderr_trend,[3])-[ &
            1.33712521549650767e-04_dp, 1.37676811461165150e-04_dp, 1.37136355220528037e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.81426422214062555e+00_dp, 9.89405369213106134e+00_dp, 9.95844548911244232e+00_dp, &
            1.00198701683860971e+01_dp, 7.35998131231007768e+00_dp, 7.36874051722554313e+00_dp, &
            7.36808477032093556e+00_dp, 7.39276292558124748e+00_dp, 7.36106624059796566e+00_dp, &
            7.38847489313593897e+00_dp, 7.41998628510456637e+00_dp, 7.45333235989655662e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('lo tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.77949746647453644e+01_dp, 8.99020709890405612e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('lo pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 3.68641629645084734e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('lo wald',test%statistic-(3.76369725611802319e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('lo wald p',test%pvalue-(8.46173919221785864e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='li')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'li failed'
    end if
    call assert_close('li llf',fit%llf-(6.67306716096709351e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('li alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            7.71043117510941418e-03_dp, 3.91902170930068350e-01_dp, 3.57306752580262843e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.33648607272500008e+00_dp, 3.07678635772832623e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.71083662162698460e-02_dp, 3.81232679267779970e-02_dp, 3.79295051748367307e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.80386289618521603e-02_dp, 3.48096622417805451e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.93297664471348946e-02_dp, 8.14994096804742690e-02_dp, 8.10851862741385904e-02_dp, &
            6.39158393868207025e-02_dp, 6.56639167433982485e-02_dp, 6.53301777461045147e-02_dp, &
            6.30682657939815594e-02_dp, 6.47931622892907733e-02_dp, 6.44638489298939993e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            2.07781477906425371e-01_dp, 1.02798682338245744e+01_dp, 9.42028510346367587e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.35399595480062818e-01_dp, 0.00000000000000000e+00_dp, 3.46178043432484372e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.23975422233658739e+00_dp, -4.82723125863230074e+00_dp, 1.29648618265210103e+00_dp, &
            1.08642141830727235e-01_dp, 1.08616211012254471e+01_dp, -3.37748492456803939e-01_dp, &
            1.14915818566124517e+00_dp, 1.14127622539619966e+00_dp, 3.07257848367533271e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.19632769170530118e-03_dp, 1.38444323738440289e-06_dp, 1.94808037375636012e-01_dp, &
            9.13486334213930995e-01_dp, 0.00000000000000000e+00_dp, 7.35552728163916925e-01_dp, &
            2.50490759322821166e-01_dp, 2.53754992479492847e-01_dp, 2.12218019514587297e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.18591164404825261e-02_dp, 5.35651269320027157e-02_dp, 9.93693906977536831e-03_dp, &
            5.35651269320027157e-02_dp, 7.58435141796172663e-02_dp, 9.88077062093533666e-03_dp, &
            9.93693906977536831e-03_dp, 9.88077062093533666e-03_dp, 7.50745191135366724e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li trend_coint',maxval(abs(reshape(fit%trend_coint,[1])-[ &
            -1.21203671828971644e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li stderr_trend_coint',maxval(abs(reshape(fit%stderr_trend_coint,[1])-[ &
            1.67808691160081813e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.77475739954637746e+00_dp, 9.80152167759085557e+00_dp, 9.80814420312344915e+00_dp, &
            9.81002652803747743e+00_dp, 7.33152165893343444e+00_dp, 7.30355457673639119e+00_dp, &
            7.26269150054448254e+00_dp, 7.24417651027437071e+00_dp, 7.34357348412240807e+00_dp, &
            7.34557890566696070e+00_dp, 7.34844630842851565e+00_dp, 7.35179940764076889e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('li tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.78210702846310163e+01_dp, 8.83888598618860377e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('li pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 3.76756352501262715e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('li wald',test%statistic-(4.31731425609783379e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('li wald p',test%pvalue-(8.35399595480062929e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='colo')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'colo failed'
    end if
    call assert_close('colo llf',fit%llf-(9.13037783577021855e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('colo alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            2.70352505872235990e-03_dp, 3.93906408346209713e-01_dp, 2.75335736443961844e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.32380561894514770e+00_dp, 6.19280345152089171e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.73656271321666650e-02_dp, 3.86022388795562721e-02_dp, 3.82948535677272370e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.74303495575474215e-02_dp, 4.26251157149745083e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.93296184709979257e-02_dp, 8.19550243760073793e-02_dp, 8.13024256808286827e-02_dp, &
            6.35627639251080123e-02_dp, 6.56663673328151815e-02_dp, 6.51434733923301063e-02_dp, &
            6.30578872479168467e-02_dp, 6.51447818117502214e-02_dp, 6.46260411984475175e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            7.23532633122861979e-02_dp, 1.02042373649685469e+01_dp, 7.18988873941012852e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            9.42320777734852122e-01_dp, 0.00000000000000000e+00_dp, 4.72147774983464608e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.11485408293199351e+00_dp, -4.87689652060961176e+00_dp, 1.22957818367383576e+00_dp, &
            7.44924861838952013e-02_dp, 1.08267938354521984e+01_dp, -4.05913134240963092e-01_dp, &
            1.03328263000710674e+00_dp, 9.98847652452212631e-01_dp, 2.96417258946326267e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.84035925568282188e-03_dp, 1.07767932866487115e-06_dp, 2.18855103743201163e-01_dp, &
            9.40618519713781742e-01_dp, 0.00000000000000000e+00_dp, 6.84806427152314434e-01_dp, &
            3.01471653586248500e-01_dp, 3.17868497919018722e-01_dp, 3.03498015940117938e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.11358769683863301e-02_dp, 5.34802155579409619e-02_dp, 9.49339683407316240e-03_dp, &
            5.34802155579409619e-02_dp, 7.59222598133340587e-02_dp, 1.03287133318310329e-02_dp, &
            9.49339683407316240e-03_dp, 1.03287133318310329e-02_dp, 7.47179529296631978e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo const',maxval(abs(reshape(fit%constant,[3])-[ &
            2.38003724312496473e-02_dp, -1.95519991211679060e-02_dp, 3.64334349126088433e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo se_const',maxval(abs(reshape(fit%stderr_constant,[3])-[ &
            3.54608179868591555e-02_dp, 3.66343902633122567e-02_dp, 3.63426747099763539e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo trend',maxval(abs(reshape(fit%trend,[3])-[ &
            2.14160180375313138e-05_dp, -8.45436727955348210e-04_dp, -2.23785069972933887e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo stderr_trend',maxval(abs(reshape(fit%stderr_trend,[3])-[ &
            2.66519498524053311e-04_dp, 2.75339935061019866e-04_dp, 2.73147433945688470e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.80209148591490731e+00_dp, 9.86554467906212551e+00_dp, 9.91202869983987611e+00_dp, &
            9.95466251709610184e+00_dp, 7.34787420616706299e+00_dp, 7.33946891324229256e+00_dp, &
            7.32139492812671033e+00_dp, 7.33043770830590269e+00_dp, 7.34112972828271104e+00_dp, &
            7.34429489263962942e+00_dp, 7.35015983611898083e+00_dp, 7.35682611995434321e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('colo tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.79105178708195965e+01_dp, 1.45285317063557340e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 1.46264525449166793e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('colo wald',test%statistic-(5.23499471193701951e-03_dp),1.99999999999999991e-06_dp)
    call assert_close('colo wald p',test%pvalue-(9.42320777734852122e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='coli')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'coli failed'
    end if
    call assert_close('coli llf',fit%llf-(8.91140262021087892e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('coli alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            2.78423055691194837e-03_dp, 3.93951525461383401e-01_dp, 2.70165535288240909e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.32384237533300175e+00_dp, 6.20643442994852634e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.73579917425019351e-02_dp, 3.85938637313806079e-02_dp, 3.83183477324326033e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.74315534955737014e-02_dp, 4.26261976803864323e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.93159556980413960e-02_dp, 8.19398753293215099e-02_dp, 8.13549184366360728e-02_dp, &
            6.35509811720246232e-02_dp, 6.56533660656672263e-02_dp, 6.51846762018645082e-02_dp, &
            6.30026830929953929e-02_dp, 6.50869292643507097e-02_dp, 6.46222831107668566e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            7.45283787228944727e-02_dp, 1.02076207814627811e+01_dp, 7.05055283632632035e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            9.40589960997406660e-01_dp, 0.00000000000000000e+00_dp, 4.80775832826660476e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.11325634441436883e+00_dp, -4.87911246928065445e+00_dp, 1.24143307553570192e+00_dp, &
            7.67062844169466157e-02_dp, 1.08303279607188365e+01_dp, -4.18816629641115767e-01_dp, &
            1.02957034538604497e+00_dp, 9.96267146904018519e-01_dp, 2.99127089235950061e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.85035224838370205e-03_dp, 1.06564286661559038e-06_dp, 2.14445806825863006e-01_dp, &
            9.38857205031787379e-01_dp, 0.00000000000000000e+00_dp, 6.75350150400738869e-01_dp, &
            3.03211741909050092e-01_dp, 3.19120361857985424e-01_dp, 2.77818921129102669e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.11393996919783278e-02_dp, 5.34827255604939239e-02_dp, 9.47238184767019119e-03_dp, &
            5.34827255604939239e-02_dp, 7.59241031820147572e-02_dp, 1.03165772090127016e-02_dp, &
            9.47238184767019119e-03_dp, 1.03165772090127016e-02_dp, 7.48439501865335727e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli const',maxval(abs(reshape(fit%constant,[3])-[ &
            2.71200168761033360e-02_dp, -1.81992008130499837e-02_dp, 1.65013488052699747e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli se_const',maxval(abs(reshape(fit%stderr_constant,[3])-[ &
            1.78631852751093868e-02_dp, 1.84541327346469698e-02_dp, 1.83223913560046671e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli trend_coint',maxval(abs(reshape(fit%trend_coint,[1])-[ &
            -2.19698043549662776e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli stderr_trend_coint',maxval(abs(reshape(fit%stderr_trend_coint,[1])-[ &
            1.75783257248205956e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.79889997274589319e+00_dp, 9.85949783728318785e+00_dp, 9.90344803965841969e+00_dp, &
            9.94367144558697724e+00_dp, 7.34563205550461351e+00_dp, 7.33619573483455056e+00_dp, &
            7.31803581711659046e+00_dp, 7.32721920480915134e+00_dp, 7.36019079930169795e+00_dp, &
            7.38648872749051044e+00_dp, 7.41645865010564620e+00_dp, 7.44752296063562191e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('coli tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.79105843635617461e+01_dp, 1.45601408703743918e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('coli pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 1.45388725421042864e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('coli wald',test%statistic-(5.55447923506318959e-03_dp),1.99999999999999991e-06_dp)
    call assert_close('coli wald p',test%pvalue-(9.40589960997406771e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='cilo')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'cilo failed'
    end if
    call assert_close('cilo llf',fit%llf-(8.40127346408985431e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('cilo alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            2.09700872543693495e-03_dp, 3.93507678486787194e-01_dp, 2.65751518612773116e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo beta',maxval(abs(reshape(fit%beta,[3])-[ &
            9.99999999999999889e-01_dp, -1.32358380854311286e+00_dp, 6.21683027484915274e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.73992855629543125e-02_dp, 3.86217540440798590e-02_dp, 3.83857692056423505e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.74225408558493836e-02_dp, 4.26180981235679823e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.92214608837482209e-02_dp, 8.18109686110036483e-02_dp, 8.13110910500816630e-02_dp, &
            6.36034612237368624e-02_dp, 6.56824642171396911e-02_dp, 6.52811342907782810e-02_dp, &
            6.29234466689039262e-02_dp, 6.49802220623011267e-02_dp, 6.45831829431688237e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            5.60708231152446737e-02_dp, 1.01887573008120818e+01_dp, 6.92317814940934251e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            9.55285387140695219e-01_dp, 0.00000000000000000e+00_dp, 4.88737764801184138e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.16602951583475090e+00_dp, -4.85101815533233172e+00_dp, 1.30355685415045963e+00_dp, &
            5.65574638113160097e-02_dp, 1.08107118473924295e+01_dp, -4.33148507612610201e-01_dp, &
            1.08933148260508594e+00_dp, 1.04053459123169145e+00_dp, 3.05126208872225746e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.54535112201936720e-03_dp, 1.22829301019145021e-06_dp, 1.92384719644342894e-01_dp, &
            9.54897719236336817e-01_dp, 0.00000000000000000e+00_dp, 6.64906884570106271e-01_dp, &
            2.76007734298227891e-01_dp, 2.98091601820378749e-01_dp, 2.27881563407361654e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.12743468816128684e-02_dp, 5.35905449098212569e-02_dp, 9.71858939466171273e-03_dp, &
            5.35905449098212569e-02_dp, 7.60099806569283082e-02_dp, 1.05062001464951617e-02_dp, &
            9.71858939466171273e-03_dp, 1.05062001464951617e-02_dp, 7.50839531412247074e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo const_coint',maxval(abs(reshape(fit%constant_coint,[1])-[ &
            -9.67497576761967570e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo se_const_coint',maxval(abs(reshape(fit%stderr_constant_coint,[1])-[ &
            8.13127146024889835e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo trend',maxval(abs(reshape(fit%trend,[3])-[ &
            1.71675098038804057e-04_dp, -7.35928401523169590e-04_dp, 1.99371039372724569e-05_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo stderr_trend',maxval(abs(reshape(fit%stderr_trend,[3])-[ &
            1.49888237720001926e-04_dp, 1.54787626666769862e-04_dp, 1.53841850536835562e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.81426487738141873e+00_dp, 9.89452937590372983e+00_dp, 9.95940440862059617e+00_dp, &
            1.00210021791027852e+01_dp, 7.35707410521657934e+00_dp, 7.36153779891716908e+00_dp, &
            7.35800964311467265e+00_dp, 7.38262390017453285e+00_dp, 7.36089838370671323e+00_dp, &
            7.38910340916708996e+00_dp, 7.42153480336453253e+00_dp, 7.45531552510464124e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('cilo tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.79104363590812099e+01_dp, 1.45873010494835298e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cilo pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 1.44639406744056176e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('cilo wald',test%statistic-(3.14393720482105624e-03_dp),1.99999999999999991e-06_dp)
    call assert_close('cilo wald p',test%pvalue-(9.55285387140695219e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='cili')
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'cili failed'
    end if
    call assert_close('cili llf',fit%llf-(7.31738783423020323e+00_dp),1.99999999999999991e-06_dp)
    call assert_close('cili alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            2.24352113836434131e-03_dp, 3.93602061564828076e-01_dp, 2.66411259079414736e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.32363923252513183e+00_dp, 6.21534905765936396e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.75538728035571326e-02_dp, 3.87054309915369626e-02_dp, 3.84143701603625737e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 4.74244627856006545e-02_dp, 4.26198253399765470e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.92954383514005157e-02_dp, 8.17269668326482679e-02_dp, 8.11123885089790747e-02_dp, &
            6.38688066714098307e-02_dp, 6.58272903586634012e-02_dp, 6.53322759548723708e-02_dp, &
            6.30990315212422714e-02_dp, 6.50339106955414720e-02_dp, 6.45448624246229979e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            5.97414053698300113e-02_dp, 1.01691688086586645e+01_dp, 6.93519789514362883e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            9.52361593892662839e-01_dp, 0.00000000000000000e+00_dp, 4.87983411110252119e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.27623841353833889e+00_dp, -4.77332023262863192e+00_dp, 1.35606226232211502e+00_dp, &
            5.13915043339888897e-02_dp, 1.07833523107928411e+01_dp, -4.34939821854530617e-01_dp, &
            1.16022718519070178e+00_dp, 1.09367624715634526e+00_dp, 3.08529024004338792e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.05199714644843567e-03_dp, 1.81213303163119122e-06_dp, 1.75079358684310460e-01_dp, &
            9.59013554388596923e-01_dp, 0.00000000000000000e+00_dp, 6.63606108668015393e-01_dp, &
            2.45956321481136442e-01_dp, 2.74096995403409371e-01_dp, 2.03353605937173221e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.18710738920082665e-02_dp, 5.40385910881465842e-02_dp, 9.98454697092735106e-03_dp, &
            5.40385910881465842e-02_dp, 7.63463866959345344e-02_dp, 1.07057489249259546e-02_dp, &
            9.98454697092735106e-03_dp, 1.07057489249259546e-02_dp, 7.52024701587446914e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili const_coint',maxval(abs(reshape(fit%constant_coint,[1])-[ &
            -9.89015774914604184e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili se_const_coint',maxval(abs(reshape(fit%stderr_constant_coint,[1])-[ &
            8.19075704222479578e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili trend_coint',maxval(abs(reshape(fit%trend_coint,[1])-[ &
            -2.20535092129927647e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili stderr_trend_coint',maxval(abs(reshape(fit%stderr_trend_coint,[1])-[ &
            1.75756978790012324e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili forecast',maxval(abs(reshape(fit%forecast(steps),[12])-[ &
            9.77472226994059668e+00_dp, 9.80193504010023986e+00_dp, 9.80902872967947026e+00_dp, &
            9.81108236447232684e+00_dp, 7.32732946113079908e+00_dp, 7.29321584050325278e+00_dp, &
            7.24768624020892993e+00_dp, 7.22771351900613190e+00_dp, 7.34327085191645601e+00_dp, &
            7.34597697420984730e+00_dp, 7.34974129706149881e+00_dp, 7.35356975968392668e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('cili tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.79104739363969010e+01_dp, 1.45832344644300793e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 1.44751410483367593e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('cili wald',test%statistic-(3.56903551556235401e-03_dp),1.99999999999999991e-06_dp)
    call assert_close('cili wald p',test%pvalue-(9.52361593892662950e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='n',exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'n_exog failed'
    end if
    call assert_close('n_exog llf',fit%llf-(1.17007921780858624e+01_dp),1.99999999999999991e-06_dp)
    call assert_close('n_exog alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            9.76329648697458509e-03_dp, 3.95424838101356868e-01_dp, 3.87495291914419504e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.35030740278248151e+00_dp, 1.03473225079894256e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.66507239251176453e-02_dp, 3.75611022431274824e-02_dp, 3.75956948698416074e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 3.75068028033467213e-02_dp, 2.96162161658804907e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.85516758949456606e-02_dp, 8.05028445191780934e-02_dp, 8.05769851775605811e-02_dp, &
            6.34592889822257478e-02_dp, 6.50355732838339418e-02_dp, 6.50954690583291917e-02_dp, &
            6.26251843888872006e-02_dp, 6.41807501164699812e-02_dp, 6.42398586249647713e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            2.66387548222029980e-01_dp, 1.05275088984830667e+01_dp, 1.03069059703763899e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            7.89940753964087028e-01_dp, 0.00000000000000000e+00_dp, 3.02685935613939527e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.33665154193317370e+00_dp, -4.77137214714363811e+00_dp, 1.35308235750305994e+00_dp, &
            2.00528098051236947e-01_dp, 1.11025265443700683e+01_dp, -2.63274096594854901e-01_dp, &
            1.22447330577361990e+00_dp, 1.31896069134058802e+00_dp, 3.04569765968274186e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            8.47941874297264420e-04_dp, 1.82975111173711014e-06_dp, 1.76029321197422206e-01_dp, &
            8.41067585182332156e-01_dp, 0.00000000000000000e+00_dp, 7.92339323536721984e-01_dp, &
            2.20773730387893607e-01_dp, 1.87182254280663596e-01_dp, 2.32141137350150295e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.05962283887785202e-02_dp, 5.23460995518685093e-02_dp, 9.28713956609901817e-03_dp, &
            5.23460995518685093e-02_dp, 7.41469073708955623e-02_dp, 9.03587130276713515e-03_dp, &
            9.28713956609901817e-03_dp, 9.03587130276713515e-03_dp, 7.42835443303770521e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog exog',maxval(abs(reshape(fit%exog_coefs,[6])-[ &
            2.00360937394739556e-02_dp, 2.84186187342475513e-02_dp, -1.59693105245517913e-02_dp, &
            4.72931532884534669e-02_dp, 4.43884154817919679e-02_dp, 3.18218687258503760e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog stderr_exog',maxval(abs(reshape(fit%stderr_exog,[6])-[ &
            2.45979673611386174e-02_dp, 2.52089636459172546e-02_dp, 2.52321803306569253e-02_dp, &
            2.38258245434647513e-02_dp, 2.44176413413373823e-02_dp, 2.44401292424296576e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog exog_coint',maxval(abs(reshape(fit%exog_coint_coefs,[2])-[ &
            5.38429638635260638e-02_dp, -7.00233912602061248e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog stderr_exog_coint',maxval(abs(reshape(fit%stderr_exog_coint,[2])-[ &
            4.50812525885378665e-02_dp, 4.56244229468635090e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
            9.77183611332777957e+00_dp, 9.79295384120130308e+00_dp, 9.80497426943215444e+00_dp, &
            9.84020662506927835e+00_dp, 7.33064873328318178e+00_dp, 7.30169020260065516e+00_dp, &
            7.27283451943112347e+00_dp, 7.29366598272507183e+00_dp, 7.33371214602231625e+00_dp, &
            7.31513113392082914e+00_dp, 7.29842243041560401e+00_dp, 7.29595933156696930e+00_dp &
        ])),1.99999999999999991e-06_dp)
    bounds=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xif)
    call assert_close('n_exog forecast lower',maxval(abs(reshape(bounds(:,:,1),[12])-[ &
            9.25107464753772035e+00_dp, 8.94542985624736708e+00_dp, 8.69636430159340179e+00_dp, &
            8.51286562003397229e+00_dp, 6.79695191734072424e+00_dp, 6.46384405551661168e+00_dp, &
            6.26515024819354238e+00_dp, 6.16011221537361919e+00_dp, 6.79952381163045594e+00_dp, &
            6.47633005380214044e+00_dp, 6.22099498551198860e+00_dp, 6.01916117767804426e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog forecast upper',maxval(abs(reshape(bounds(:,:,2),[12])-[ &
            1.02925975791178388e+01_dp, 1.06404778261552391e+01_dp, 1.09135842372709071e+01_dp, &
            1.11675476301045844e+01_dp, 7.86434554922563933e+00_dp, 8.13953634968469864e+00_dp, &
            8.28051879066870455e+00_dp, 8.42721975007652446e+00_dp, 7.86790048041417656e+00_dp, &
            8.15393221403951785e+00_dp, 8.37584987531921854e+00_dp, 8.57275748545589522e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (size(fit%forecast(steps),1)/=0) error stop 'missing exog future accepted'
    if (size(fit%forecast_interval(steps),1)/=0) error stop 'missing interval future exog accepted'
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('n_exog tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -3.60016664140190059e+01_dp, 3.49380300644553998e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('n_exog pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 7.26803820460767191e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('n_exog wald',test%statistic-(7.09623258477443536e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('n_exog wald p',test%pvalue-(7.89940753964087028e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='co',exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'co_exog failed'
    end if
    call assert_close('co_exog llf',fit%llf-(1.33465837083400629e+01_dp),1.99999999999999991e-06_dp)
    call assert_close('co_exog alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            8.97684396442915457e-03_dp, 3.94078777968021210e-01_dp, 3.35246392267898041e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.35748111623387091e+00_dp, 2.79653158993632932e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.63661870584671282e-02_dp, 3.73452646584847350e-02_dp, 3.74025851876272422e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 3.80838369105116481e-02_dp, 3.49183256463289557e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.86110673775849145e-02_dp, 8.07274931403168389e-02_dp, 8.08514002183752523e-02_dp, &
            6.31848662267953110e-02_dp, 6.48859763014727892e-02_dp, 6.49855685397268401e-02_dp, &
            6.26169443036612983e-02_dp, 6.43027643609221933e-02_dp, 6.44014614383749961e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            2.46845894236775054e-01_dp, 1.05523091500835751e+01_dp, 8.96318772047867363e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.05027490792235234e-01_dp, 0.00000000000000000e+00_dp, 3.70082536018249364e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.19313385767060032e+00_dp, -4.81235742160719493e+00_dp, 1.28259570875543227e+00_dp, &
            2.05688601522703574e-01_dp, 1.11271414379693159e+01_dp, -3.08796600568123414e-01_dp, &
            1.10692981511863620e+00_dp, 1.21635326525032461e+00_dp, 2.96429393216002168e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.40737690559755713e-03_dp, 1.49160281881499657e-06_dp, 1.99633754378533146e-01_dp, &
            8.37034162850797347e-01_dp, 0.00000000000000000e+00_dp, 7.57476255210902227e-01_dp, &
            2.68324274063433510e-01_dp, 2.23850378850089182e-01_dp, 3.03378355487216034e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.00376456594455216e-02_dp, 5.20301551196709691e-02_dp, 8.90819994589034381e-03_dp, &
            5.20301551196709691e-02_dp, 7.38596227651951015e-02_dp, 9.21119600382276117e-03_dp, &
            8.90819994589034381e-03_dp, 9.21119600382276117e-03_dp, 7.40865281996227476e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog const',maxval(abs(reshape(fit%constant,[3])-[ &
            2.35097756530736092e-02_dp, -1.06146323459589617e-02_dp, 1.46909886311217680e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog se_const',maxval(abs(reshape(fit%stderr_constant,[3])-[ &
            1.76383875028314138e-02_dp, 1.81132613211035416e-02_dp, 1.81410630178626062e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog exog',maxval(abs(reshape(fit%exog_coefs,[6])-[ &
            1.94768824326950404e-02_dp, 2.89136510680177462e-02_dp, -1.64579861618149893e-02_dp, &
            4.39704244752257417e-02_dp, 4.19178635353462670e-02_dp, 2.94042041717467312e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog stderr_exog',maxval(abs(reshape(fit%stderr_exog,[6])-[ &
            2.45078922642005155e-02_dp, 2.51677120110699315e-02_dp, 2.52063414486431610e-02_dp, &
            2.38513800843710363e-02_dp, 2.44935247208865302e-02_dp, 2.45311193613424322e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog exog_coint',maxval(abs(reshape(fit%exog_coint_coefs,[2])-[ &
            6.21444693032949871e-02_dp, -6.46846980139129252e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog stderr_exog_coint',maxval(abs(reshape(fit%stderr_exog_coint,[2])-[ &
            4.60341168157812064e-02_dp, 4.60398113597840913e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
            9.79376539456700179e+00_dp, 9.84592001363005842e+00_dp, 9.89168877200451924e+00_dp, &
            9.95981174291620874e+00_dp, 7.35461897416174804e+00_dp, 7.35559731299492370e+00_dp, &
            7.35438636369091459e+00_dp, 7.39812106782212275e+00_dp, 7.34975858638449253e+00_dp, &
            7.35363638299278222e+00_dp, 7.36092075754391928e+00_dp, 7.38154093382988208e+00_dp &
        ])),1.99999999999999991e-06_dp)
    bounds=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xif)
    call assert_close('co_exog forecast lower',maxval(abs(reshape(bounds(:,:,1),[12])-[ &
            9.27506824622403414e+00_dp, 9.00689159740686840e+00_dp, 8.79838136135009741e+00_dp, &
            8.65400359472507930e+00_dp, 6.82195707448757460e+00_dp, 6.52134409049268715e+00_dp, &
            6.35331525630433980e+00_dp, 6.27478209029589351e+00_dp, 6.81627911419550081e+00_dp, &
            6.51863729380152090e+00_dp, 6.29087394602209482e+00_dp, 6.11563299449013176e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog forecast upper',maxval(abs(reshape(bounds(:,:,2),[12])-[ &
            1.03124625429099694e+01_dp, 1.06849484298532484e+01_dp, 1.09849961826589411e+01_dp, &
            1.12656198911073382e+01_dp, 7.88728087383592147e+00_dp, 8.18985053549716113e+00_dp, &
            8.35545747107748937e+00_dp, 8.52146004534835200e+00_dp, 7.88323805857348425e+00_dp, &
            8.18863547218404442e+00_dp, 8.43096756906574463e+00_dp, 8.64744887316963151e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (size(fit%forecast(steps),1)/=0) error stop 'missing exog future accepted'
    if (size(fit%forecast_interval(steps),1)/=0) error stop 'missing interval future exog accepted'
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('co_exog tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -3.56445470403531743e+01_dp, 8.00877916730905803e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('co_exog pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 4.23202325689326697e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('co_exog wald',test%statistic-(6.09328955015531332e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('co_exog wald p',test%pvalue-(8.05027490792235012e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='ci',exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'ci_exog failed'
    end if
    call assert_close('ci_exog llf',fit%llf-(1.20850399164672808e+01_dp),1.99999999999999991e-06_dp)
    call assert_close('ci_exog alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            8.64664774125822877e-03_dp, 3.93841102676917243e-01_dp, 3.32908505894502216e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.35746909702439700e+00_dp, 2.79670845732844092e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.65115717933483450e-02_dp, 3.74204252644863219e-02_dp, 3.74731937836849868e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 3.80835471708271256e-02_dp, 3.49180599896756691e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.84678869359686226e-02_dp, 8.04211255370964329e-02_dp, 8.05345316161799329e-02_dp, &
            6.34340059942708756e-02_dp, 6.50130181732695156e-02_dp, 6.51046964658969080e-02_dp, &
            6.26335225708273408e-02_dp, 6.41926089536399846e-02_dp, 6.42831303438711477e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            2.36819378530109453e-01_dp, 1.05247628773126287e+01_dp, 8.88391066468007695e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.12796917244449801e-01_dp, 0.00000000000000000e+00_dp, 3.74330429133997278e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.34811931591040723e+00_dp, -4.72458040763405673e+00_dp, 1.39049020864557593e+00_dp, &
            1.88860277370081125e-01_dp, 1.10939880482790656e+01_dp, -3.19282166885868024e-01_dp, &
            1.22598589834960814e+00_dp, 1.30335390505357651e+00_dp, 3.05204380558441857e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            8.13619744759463970e-04_dp, 2.30590965610844023e-06_dp, 1.64380070522728516e-01_dp, &
            8.50202327307019168e-01_dp, 0.00000000000000000e+00_dp, 7.49512554336006165e-01_dp, &
            2.20203981736250665e-01_dp, 1.92453965678752059e-01_dp, 2.27288928347491037e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.06006407724410479e-02_dp, 5.24408367444879134e-02_dp, 9.30662751713202778e-03_dp, &
            5.24408367444879134e-02_dp, 7.41591974868464482e-02_dp, 9.50186128527184988e-03_dp, &
            9.30662751713202778e-03_dp, 9.50186128527184988e-03_dp, 7.43684965615527965e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog const_coint',maxval(abs(reshape(fit%constant_coint,[1])-[ &
            -7.16705394814852181e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog se_const_coint',maxval(abs(reshape(fit%stderr_constant_coint,[1])-[ &
            7.96417298589161687e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog exog',maxval(abs(reshape(fit%exog_coefs,[6])-[ &
            2.00190615464261625e-02_dp, 2.93113938330603202e-02_dp, -1.60741452499759789e-02_dp, &
            4.72770772708824699e-02_dp, 4.43281298440736937e-02_dp, 3.17441639177010945e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog stderr_exog',maxval(abs(reshape(fit%stderr_exog,[6])-[ &
            2.46030624757119266e-02_dp, 2.52154869108535823e-02_dp, 2.52510446014932409e-02_dp, &
            2.38264543783112542e-02_dp, 2.44195473267387435e-02_dp, 2.44539826209083343e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog exog_coint',maxval(abs(reshape(fit%exog_coint_coefs,[2])-[ &
            6.21712850839821612e-02_dp, -6.46906510184889622e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog stderr_exog_coint',maxval(abs(reshape(fit%stderr_exog_coint,[2])-[ &
            4.60337665908151783e-02_dp, 4.60394610914943089e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
            9.77200709021096436e+00_dp, 9.79345370089409961e+00_dp, 9.80569987258432363e+00_dp, &
            9.84092237225991973e+00_dp, 7.33877616911303932e+00_dp, 7.31784459049281111e+00_dp, &
            7.29267456688154248e+00_dp, 7.31234776997225921e+00_dp, 7.33436243911786434e+00_dp, &
            7.31638064877422956e+00_dp, 7.29969325583006423e+00_dp, 7.29670504012189181e+00_dp &
        ])),1.99999999999999991e-06_dp)
    bounds=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xif)
    call assert_close('ci_exog forecast lower',maxval(abs(reshape(bounds(:,:,1),[12])-[ &
            9.25122935043904349e+00_dp, 8.94586405543684471e+00_dp, 8.69698767725156507e+00_dp, &
            8.51350532036409824e+00_dp, 6.80503512392216781e+00_dp, 6.47905934771373282e+00_dp, &
            6.28281623179172666e+00_dp, 6.17581825930891970e+00_dp, 6.79986873747289877e+00_dp, &
            6.47681490482302280e+00_dp, 6.22123484896933743e+00_dp, 6.01885254099882872e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog forecast upper',maxval(abs(reshape(bounds(:,:,2),[12])-[ &
            1.02927848299828852e+01_dp, 1.06410433463513545e+01_dp, 1.09144120679170822e+01_dp, &
            1.11683394241557412e+01_dp, 7.87251721430391083e+00_dp, 8.15662983327188940e+00_dp, &
            8.30253290197135740e+00_dp, 8.44887728063559962e+00_dp, 7.86885614076282991e+00_dp, &
            8.15594639272543631e+00_dp, 8.37815166269079015e+00_dp, 8.57455753924495490e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (size(fit%forecast(steps),1)/=0) error stop 'missing exog future accepted'
    if (size(fit%forecast_interval(steps),1)/=0) error stop 'missing interval future exog accepted'
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('ci_exog tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -3.56445026230185178e+01_dp, 8.00934661935786885e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('ci_exog pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 4.23169472318167372e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('ci_exog wald',test%statistic-(5.60834180473872637e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('ci_exog wald p',test%pvalue-(8.12796917244449801e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='colo',exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'colo_exog failed'
    end if
    call assert_close('colo_exog llf',fit%llf-(1.37208121054833327e+01_dp),1.99999999999999991e-06_dp)
    call assert_close('colo_exog alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            5.33084678083760571e-03_dp, 3.97809091448402707e-01_dp, 3.13067436233185128e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.33667146873076592e+00_dp, 3.94305070452831280e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.69599272190792583e-02_dp, 3.80645191254887424e-02_dp, 3.79872351758712354e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 5.00558522144067472e-02_dp, 4.43795039225341956e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.86990492083986110e-02_dp, 8.10510650087123141e-02_dp, 8.08865037172921270e-02_dp, &
            6.31849951658456782e-02_dp, 6.50733547898518366e-02_dp, 6.49412336968086951e-02_dp, &
            6.27090111644016124e-02_dp, 6.45831454336753541e-02_dp, 6.44520196327324491e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            1.44233151468051157e-01_dp, 1.04509159865367121e+01_dp, 8.24138515961381657e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.85316363545773921e-01_dp, 0.00000000000000000e+00_dp, 4.09860857490229158e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.21506463565080525e+00_dp, -4.81838459614585357e+00_dp, 1.28403659976869444e+00_dp, &
            1.63478743735840176e-01_dp, 1.10619266200766120e+01_dp, -3.29559030286478760e-01_dp, &
            1.12204804900769206e+00_dp, 1.18814236514093952e+00_dp, 2.93095008917448752e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            1.30415153559049202e-03_dp, 1.44725195672101847e-06_dp, 1.99129149609212019e-01_dp, &
            8.70141508042969081e-01_dp, 0.00000000000000000e+00_dp, 7.41733183664702533e-01_dp, &
            2.61842010786278223e-01_dp, 2.34777325882686849e-01_dp, 3.37927069816368331e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.00363768261502428e-02_dp, 5.23376062317915253e-02_dp, 8.98225330686082749e-03_dp, &
            5.23376062317915253e-02_dp, 7.42851750997852722e-02_dp, 9.54337132735296953e-03_dp, &
            8.98225330686082749e-03_dp, 9.54337132735296953e-03_dp, 7.39838328674142509e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog const',maxval(abs(reshape(fit%constant,[3])-[ &
            1.73071871611860523e-02_dp, -2.12712534057490875e-02_dp, 3.61891602234665072e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog se_const',maxval(abs(reshape(fit%stderr_constant,[3])-[ &
            3.53722924003248562e-02_dp, 3.64294359294489861e-02_dp, 3.63554717561020424e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog trend',maxval(abs(reshape(fit%trend,[3])-[ &
            4.69465241902092655e-05_dp, -3.54806004198375579e-04_dp, -2.09446172469244981e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_trend',maxval(abs(reshape(fit%stderr_trend,[3])-[ &
            2.54550815153983573e-04_dp, 2.62158372618108697e-04_dp, 2.61626101754672009e-04_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog exog',maxval(abs(reshape(fit%exog_coefs,[6])-[ &
            1.98568524861618967e-02_dp, 3.08736847107879755e-02_dp, -1.81060464625484030e-02_dp, &
            4.40469897619016337e-02_dp, 4.18486402488190135e-02_dp, 2.89236232759158066e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_exog',maxval(abs(reshape(fit%stderr_exog,[6])-[ &
            2.46278982977160867e-02_dp, 2.53639326781487998e-02_dp, 2.53124352485152443e-02_dp, &
            2.38585384280226263e-02_dp, 2.45715795628208937e-02_dp, 2.45216908801162634e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog exog_coint',maxval(abs(reshape(fit%exog_coint_coefs,[2])-[ &
            5.51302590344186702e-02_dp, -5.71382291491854613e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog stderr_exog_coint',maxval(abs(reshape(fit%stderr_exog_coint,[2])-[ &
            4.74539392633850990e-02_dp, 4.78097339790650583e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
            9.79976260569664248e+00_dp, 9.85860877978134909e+00_dp, 9.91106234787473106e+00_dp, &
            9.98579310828566413e+00_dp, 7.35301416531475027e+00_dp, 7.35186293062773899e+00_dp, &
            7.35133046880005381e+00_dp, 7.39951516845116863e+00_dp, 7.32803081383499144e+00_dp, &
            7.30632883764612373e+00_dp, 7.28701129872184339e+00_dp, 7.28013638886772707e+00_dp &
        ])),1.99999999999999991e-06_dp)
    bounds=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xif)
    call assert_close('colo_exog forecast lower',maxval(abs(reshape(bounds(:,:,1),[12])-[ &
            9.28107015584965289e+00_dp, 9.01941773800385960e+00_dp, 8.81742562707057154e+00_dp, &
            8.67958590656090401e+00_dp, 6.81881996735498408e+00_dp, 6.51389574050534037e+00_dp, &
            6.34266423246449396e+00_dp, 6.26420243698846946e+00_dp, 6.79492121219824696e+00_dp, &
            6.47268250263484202e+00_dp, 6.21918014981575951e+00_dp, 6.01720614661460651e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog forecast upper',maxval(abs(reshape(bounds(:,:,2),[12])-[ &
            1.03184550555436321e+01_dp, 1.06977998215588386e+01_dp, 1.10046990686788906e+01_dp, &
            1.12920003100104243e+01_dp, 7.88720836327451646e+00_dp, 8.18983012075013761e+00_dp, &
            8.35999670513561277e+00_dp, 8.53482789991386781e+00_dp, 7.86114041547173592e+00_dp, &
            8.13997517265740456e+00_dp, 8.35484244762792727e+00_dp, 8.54306663112084763e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (size(fit%forecast(steps),1)/=0) error stop 'missing exog future accepted'
    if (size(fit%forecast_interval(steps),1)/=0) error stop 'missing interval future exog accepted'
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('colo_exog tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.67036002704605622e+01_dp, 8.88484628266920318e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('colo_exog pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 3.74280120842125807e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('colo_exog wald',test%statistic-(2.08032019824057890e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('colo_exog wald p',test%pvalue-(8.85316363545773810e-01_dp),1.99999999999999991e-06_dp)
    fit=vecm_fit(y,1,1,deterministic='cili',exog=x,exog_coint=xi)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'cili_exog failed'
    end if
    call assert_close('cili_exog llf',fit%llf-(1.21774001279774211e+01_dp),1.99999999999999991e-06_dp)
    call assert_close('cili_exog alpha',maxval(abs(reshape(fit%alpha,[3])-[ &
            5.02582220204937299e-03_dp, 3.97631390057216760e-01_dp, 3.04187342164219110e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog beta',maxval(abs(reshape(fit%beta,[3])-[ &
            1.00000000000000000e+00_dp, -1.33650707496055965e+00_dp, 3.96981490200299172e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[3])-[ &
            3.71074287610388895e-02_dp, 3.81427645194096707e-02_dp, 3.80938195545226579e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_beta',maxval(abs(reshape(fit%stderr_beta,[3])-[ &
            0.00000000000000000e+00_dp, 5.00495190060693679e-02_dp, 4.43738889018746724e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.85444897657985724e-02_dp, 8.07359625137810955e-02_dp, 8.06323617680001908e-02_dp, &
            6.34271003349457241e-02_dp, 6.51967822347460646e-02_dp, 6.51131214341346548e-02_dp, &
            6.26532308970757096e-02_dp, 6.44013210367328920e-02_dp, 6.43186809754647676e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog tvalues_alpha',maxval(abs(reshape(fit%tvalues_alpha,[3])-[ &
            1.35439785774816523e-01_dp, 1.04248183126546703e+01_dp, 7.98521507481926185e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog pvalues_alpha',maxval(abs(reshape(fit%pvalues_alpha,[3])-[ &
            8.92264169420409869e-01_dp, 0.00000000000000000e+00_dp, 4.24567917239550674e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog tvalues_gamma',maxval(abs(reshape(fit%tvalues_gamma,[9])-[ &
            3.36695657859723463e+00_dp, -4.73233264258536401e+00_dp, 1.40564054376969327e+00_dp, &
            1.49536716740793524e-01_dp, 1.10311840643783228e+01_dp, -3.54344901296004822e-01_dp, &
            1.23224347241517629e+00_dp, 1.26963853397655924e+00_dp, 3.05399707694632871e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog pvalues_gamma',maxval(abs(reshape(fit%pvalues_gamma,[9])-[ &
            7.60026542340419553e-04_dp, 2.21954285861691858e-06_dp, 1.59830890368910961e-01_dp, &
            8.81130139287104930e-01_dp, 0.00000000000000000e+00_dp, 7.23080421448512478e-01_dp, &
            2.17858148634088034e-01_dp, 2.04213416678001636e-01_dp, 2.25814281055436439e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog sigma_u',maxval(abs(reshape(fit%sigma_u,[9])-[ &
            7.06118350005884160e-02_dp, 5.27680176411974428e-02_dp, 9.33774081508511114e-03_dp, &
            5.27680176411974428e-02_dp, 7.46070909478209338e-02_dp, 9.81324228273348573e-03_dp, &
            9.33774081508511114e-03_dp, 9.81324228273348573e-03_dp, 7.44157414957568319e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog const_coint',maxval(abs(reshape(fit%constant_coint,[1])-[ &
            -8.81548907880042032e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog se_const_coint',maxval(abs(reshape(fit%stderr_constant_coint,[1])-[ &
            8.39282183200406040e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog trend_coint',maxval(abs(reshape(fit%trend_coint,[1])-[ &
            -1.00096020173088738e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_trend_coint',maxval(abs(reshape(fit%stderr_trend_coint,[1])-[ &
            1.93092694672875737e-03_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog exog',maxval(abs(reshape(fit%exog_coefs,[6])-[ &
            1.99064945813205892e-02_dp, 3.09312118901323360e-02_dp, -1.60648967597449982e-02_dp, &
            4.72258183909753104e-02_dp, 4.42021317757481449e-02_dp, 3.16917177742582837e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_exog',maxval(abs(reshape(fit%stderr_exog,[6])-[ &
            2.46141322429228905e-02_dp, 2.53008920676597200e-02_dp, 2.52684258505549882e-02_dp, &
            2.38281680151370863e-02_dp, 2.44929986225447607e-02_dp, 2.44615690978980047e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog exog_coint',maxval(abs(reshape(fit%exog_coint_coefs,[2])-[ &
            5.50826122724304840e-02_dp, -5.70291204401455615e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog stderr_exog_coint',maxval(abs(reshape(fit%stderr_exog_coint,[2])-[ &
            4.74479352564508086e-02_dp, 4.78036849559744723e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog forecast',maxval(abs(reshape(fit%forecast(steps,exog_future=xf,exog_coint_future=xif),[12])-[ &
            9.77182347029678766e+00_dp, 9.79335519398715881e+00_dp, 9.80573463476543417e+00_dp, &
            9.84094730085703695e+00_dp, 7.33224756335740935e+00_dp, 7.30489899823403199e+00_dp, &
            7.27678135897196476e+00_dp, 7.29716259266810496e+00_dp, 7.33377586206210630e+00_dp, &
            7.31590187978116013e+00_dp, 7.29964506516155076e+00_dp, 7.29696769481879315e+00_dp &
        ])),1.99999999999999991e-06_dp)
    bounds=fit%forecast_interval(steps,exog_future=xf,exog_coint_future=xif)
    call assert_close('cili_exog forecast lower',maxval(abs(reshape(bounds(:,:,1),[12])-[ &
            9.25100444567459768e+00_dp, 8.94565039448007759e+00_dp, 8.69684196443636104e+00_dp, &
            8.51336561629234723e+00_dp, 6.79689714764090347e+00_dp, 6.46225276677606786e+00_dp, &
            6.25905396025365590e+00_dp, 6.14822128545199575e+00_dp, 6.79911241037743341e+00_dp, &
            6.47593527685988413e+00_dp, 6.22059408806110525e+00_dp, 6.01842232595234883e+00_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog forecast upper',maxval(abs(reshape(bounds(:,:,2),[12])-[ &
            1.02926424949189776e+01_dp, 1.06410599934942400e+01_dp, 1.09146273050945073e+01_dp, &
            1.11685289854217267e+01_dp, 7.86759797907391523e+00_dp, 8.14754522969199613e+00_dp, &
            8.29450875769027363e+00_dp, 8.44610389988421417e+00_dp, 7.86843931374677918e+00_dp, &
            8.15586848270243614e+00_dp, 8.37869604226199627e+00_dp, 8.57551306368523747e+00_dp &
        ])),1.99999999999999991e-06_dp)
    if (size(fit%forecast(steps),1)/=0) error stop 'missing exog future accepted'
    if (size(fit%forecast_interval(steps),1)/=0) error stop 'missing interval future exog accepted'
    if (.not.ieee_is_nan(fit%tvalues_beta(1,1))) error stop 'normalized beta z should be undefined'
    call assert_close('cili_exog tvalues_beta',maxval(abs(reshape(fit%tvalues_beta(2:3,:),[2])-[ &
            -2.67036946908218056e+01_dp, 8.94628575552970817e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('cili_exog pvalues_beta',maxval(abs(reshape(fit%pvalues_beta(2:3,:),[2])-[ &
            0.00000000000000000e+00_dp, 3.70985671108527537e-01_dp &
        ])),1.99999999999999991e-06_dp)
    test=fit%wald_alpha(1,restraint)
    if (test%status/=0 .or. test%df/=1) error stop 'Wald alpha invalid'
    call assert_close('cili_exog wald',test%statistic-(1.83439355707281926e-02_dp),1.99999999999999991e-06_dp)
    call assert_close('cili_exog wald p',test%pvalue-(8.92264169420409980e-01_dp),1.99999999999999991e-06_dp)
    ! Multi-restriction Wald check (rank=2, one equation).
    fit=vecm_fit(y,1,2,deterministic='co')
    if (fit%status/=0) error stop 'rank2 inference failed'
    call assert_close('rank2 stderr_alpha',maxval(abs(reshape(fit%stderr_alpha,[6])-[ &
            3.84495191921518445e-02_dp, 3.95816116263657675e-02_dp, 3.91407792793586479e-02_dp, &
            4.90472711818320667e-02_dp, 5.04913996336417911e-02_dp, 4.99290616870649434e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('rank2 stderr_beta',maxval(abs(reshape(fit%stderr_beta,[6])-[ &
            0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, 1.63389579028131116e-01_dp, &
            0.00000000000000000e+00_dp, 0.00000000000000000e+00_dp, 1.19671752959415678e-01_dp &
        ])),1.99999999999999991e-06_dp)
    call assert_close('rank2 stderr_gamma',maxval(abs(reshape(fit%stderr_gamma,[9])-[ &
            7.91477082810778804e-02_dp, 8.14781020964748665e-02_dp, 8.05706558985805621e-02_dp, &
            6.32172558171015669e-02_dp, 6.50785996915111825e-02_dp, 6.43537996982022631e-02_dp, &
            6.32922284055875972e-02_dp, 6.51557797432368441e-02_dp, 6.44301201724133688e-02_dp &
        ])),1.99999999999999991e-06_dp)
    call verify_rank2(fit)
    fit=vecm_fit(y,1,1,deterministic='co',exog=x(1:n-1,:))
    if (fit%status==0) error stop 'invalid exog shape accepted'
    fit=vecm_fit(y,1,1,deterministic='n',exog_coint=xi)
    if (fit%status/=0) error stop 'restricted exog without deterministic failed'
    if (size(fit%forecast(steps,exog_coint_future=xif),1)/=steps) &
        error stop 'valid restricted exog forecast failed'
    fit=vecm_fit(y,1,1,deterministic='cololi')
    if (fit%status==0) error stop 'unknown deterministic string accepted'
    fit=vecm_fit(y,1,0,deterministic='li')
    if (fit%status==0) error stop 'restricted trend accepted for zero rank'
    print '(a)','test_vecm_inference PASSED'
contains
    subroutine verify_rank2(f)
        type(vecm_results), intent(in) :: f     !! rank-two VECM
        real(dp) :: r(2,2)
        type(vecm_wald_results) :: tst
        r=0.0_dp
        r(1,1)=1.0_dp
        r(2,2)=1.0_dp
        tst=f%wald_alpha(1,r)
        if (tst%status/=0.or.tst%df/=2) error stop 'joint Wald test failed'
        call assert_close('joint rank2 wald',tst%statistic-(2.77811154877753408e+00_dp),1.0e-6_dp)
        call assert_close('joint rank2 p',tst%pvalue-(2.49310598981421078e-01_dp),1.0e-6_dp)
        if (.not.ieee_is_finite(tst%pvalue)) error stop 'joint Wald p-value failed'
        if (tst%pvalue<0.0_dp.or.tst%pvalue>1.0_dp) error stop 'Wald p-value range'
        tst=f%wald_alpha(1,r(1:1,:),q=[0.0_dp])
        if (tst%status/=0) error stop 'Wald with q failed'
        if (tst%statistic<0.0_dp) error stop 'Wald must be nonnegative'
        tst=f%wald_alpha(1,r,q=[0.012_dp,-0.015_dp])
        if (tst%status/=0) error stop 'joint Wald with nonzero q failed'
        call assert_close('joint rank2 nonzero q',tst%statistic-(2.91656370624972761e+00_dp),1.0e-6_dp)
        tst=f%wald_alpha(1,r,q=[0.0_dp])
        if (tst%status==0) error stop 'invalid restriction constants accepted'
    end subroutine verify_rank2

    subroutine assert_close(name,error,tol)
        character(len=*), intent(in) :: name     !! check label
        real(dp), intent(in) :: error            !! numerical discrepancy
        real(dp), intent(in) :: tol              !! maximum absolute discrepancy
        if (.not.ieee_is_finite(error) .or. abs(error)>tol) then
            print *, trim(name),' difference=',error,' tolerance=',tol
            error stop 'VECM inference numerical mismatch'
        end if
    end subroutine assert_close
end program test_vecm_inference
