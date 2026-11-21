program test_stationarity
 use iso_fortran_env, only: real64
 use statsmodels
 implicit none
 integer, parameter :: dp=real64
 real(dp) :: y(120)
 type(stationarity_results) :: st
 type(lag_order_results) :: selection
 integer :: i
 y(1:3)=[ 0.0_dp, 0.094099914003764107_dp, 0.85735124427898435_dp ]
 y(4:6)=[ 0.7570299401330437_dp, 1.4379618554031581_dp, 3.9258763357458659_dp ]
 y(7:9)=[ 1.056702440783118_dp, 1.7894944391157308_dp, -0.35243879384852583_dp ]
 y(10:12)=[ 0.40228130514356419_dp, 0.028925073801280787_dp, 1.6711140009693404_dp ]
 y(13:15)=[ 0.50238820699658093_dp, 1.2109261232163087_dp, -0.11858804361973679_dp ]
 y(16:18)=[ -1.7802918374681849_dp, -0.15344115248918699_dp, 2.1512246284523897_dp ]
 y(19:21)=[ 2.3508689333069537_dp, 0.97835556622973197_dp, 1.4553588801299751_dp ]
 y(22:24)=[ 2.2703900285580811_dp, 3.2135060439215062_dp, 1.4606928190559554_dp ]
 y(25:27)=[ 2.2926950866891156_dp, 2.4770007378055992_dp, 2.233785359672102_dp ]
 y(28:30)=[ 2.163452794922001_dp, 1.4588217072580878_dp, 1.1247609968281234_dp ]
 y(31:33)=[ 2.9060708146648038_dp, 2.9324810015665568_dp, 2.2380046838203267_dp ]
 y(34:36)=[ -0.15898680800605502_dp, 0.048044141126380779_dp, 0.5733173571889677_dp ]
 y(37:39)=[ 0.14086124436276071_dp, -0.13581167836172536_dp, 1.88450557736208_dp ]
 y(40:42)=[ 2.0534883316572365_dp, 0.73238688286466735_dp, 0.33427926361410965_dp ]
 y(43:45)=[ 1.1609286685948337_dp, 3.1013640996686291_dp, 1.6744096132270148_dp ]
 y(46:48)=[ 3.9447578434178432_dp, 3.259529529361803_dp, 1.6546155305277612_dp ]
 y(49:51)=[ 2.9458595328662143_dp, 4.6746076379084318_dp, 4.0829604735385967_dp ]
 y(52:54)=[ 4.6285927857474389_dp, 4.0192644768430554_dp, 3.9905804309237038_dp ]
 y(55:57)=[ 5.6797647624061156_dp, 5.953645291701072_dp, 4.0495859866870214_dp ]
 y(58:60)=[ 6.9393787067128523_dp, 4.88243097709287_dp, 5.5475655830541228_dp ]
 y(61:63)=[ 5.6266219549008394_dp, 5.1215315341811856_dp, 5.1354122463668741_dp ]
 y(64:66)=[ 4.8074415699288569_dp, 5.6415246515808217_dp, 4.6224751260303991_dp ]
 y(67:69)=[ 3.5793352066083868_dp, 4.6328690740246659_dp, 6.5571162511705952_dp ]
 y(70:72)=[ 5.8676260880880324_dp, 7.3238923851980484_dp, 6.4361170852599345_dp ]
 y(73:75)=[ 7.5789124042286034_dp, 7.7007573273318144_dp, 7.3631805531663108_dp ]
 y(76:78)=[ 7.6050587211517939_dp, 6.0061259285396851_dp, 6.0117436460954288_dp ]
 y(79:81)=[ 4.376492801419583_dp, 3.2160177936861816_dp, 5.248446980520443_dp ]
 y(82:84)=[ 5.4300004098904004_dp, 6.7236367064239637_dp, 6.6551999113726943_dp ]
 y(85:87)=[ 5.7400728407180139_dp, 8.8883511238300379_dp, 9.2900891227873696_dp ]
 y(88:90)=[ 8.3555092984856216_dp, 7.675547809449685_dp, 8.9280145019382822_dp ]
 y(91:93)=[ 7.7349335006638746_dp, 8.8955247125650772_dp, 8.7519201754352629_dp ]
 y(94:96)=[ 6.7193260878583203_dp, 7.5948410325013853_dp, 8.5242853752615062_dp ]
 y(97:99)=[ 8.5410306678269254_dp, 8.9986714591493246_dp, 9.7139815405576186_dp ]
 y(100:102)=[ 8.3071060605694562_dp, 10.238189094972334_dp, 9.3345276522902338_dp ]
 y(103:105)=[ 9.4944954050748969_dp, 7.2065877705492243_dp, 8.4545379481987446_dp ]
 y(106:108)=[ 8.94459063087902_dp, 7.9631223396088497_dp, 8.6707187873207339_dp ]
 y(109:111)=[ 8.947797053243896_dp, 9.640136010881692_dp, 9.7998777021938235_dp ]
 y(112:114)=[ 8.655562013546291_dp, 8.608217679757443_dp, 6.8562836877788502_dp ]
 y(115:117)=[ 7.5552331924642084_dp, 7.4674235235884421_dp, 9.0292933515581257_dp ]
 y(118:120)=[ 10.270150113542609_dp, 10.343399610144893_dp, 7.9241449367043764_dp ]
 st=adfuller(y,0,'c')
 if (st%status/=0) error stop 'ADF_c0 status'
 call check(st%statistic,-2.2485760266400345_dp,2.0e-8_dp,'ADF_c0 statistic')
 call check(st%pvalue,0.18908960988311213_dp,2.0e-8_dp,'ADF_c0 pvalue')
 call check(st%critical_values(1),-3.4865346059036564_dp,2.0e-8_dp,'ADF_c0 critical')
 call check(st%critical_values(2),-2.8861509858476264_dp,2.0e-8_dp,'ADF_c0 critical')
 call check(st%critical_values(3),-2.5798960927900572_dp,2.0e-8_dp,'ADF_c0 critical')
 st=adfuller(y,2,'c')
 if (st%status/=0) error stop 'ADF_c2 status'
 call check(st%statistic,-1.3575133319717736_dp,2.0e-8_dp,'ADF_c2 statistic')
 call check(st%pvalue,0.6024669086884995_dp,2.0e-8_dp,'ADF_c2 pvalue')
 call check(st%critical_values(1),-3.4875172886646149_dp,2.0e-8_dp,'ADF_c2 critical')
 call check(st%critical_values(2),-2.8865777180380032_dp,2.0e-8_dp,'ADF_c2 critical')
 call check(st%critical_values(3),-2.5801239192052012_dp,2.0e-8_dp,'ADF_c2 critical')
 st=adfuller(y,0,'ct')
 if (st%status/=0) error stop 'ADF_ct0 status'
 call check(st%statistic,-5.6144211532317794_dp,2.0e-8_dp,'ADF_ct0 statistic')
 call check(st%pvalue,1.3633811499592631e-05_dp,2.0e-8_dp,'ADF_ct0 pvalue')
 call check(st%critical_values(1),-4.0369335656338663_dp,2.0e-8_dp,'ADF_ct0 critical')
 call check(st%critical_values(2),-3.4480491338265407_dp,2.0e-8_dp,'ADF_ct0 critical')
 call check(st%critical_values(3),-3.1490681814297643_dp,2.0e-8_dp,'ADF_ct0 critical')
 st=adfuller(y,2,'ct')
 if (st%status/=0) error stop 'ADF_ct2 status'
 call check(st%statistic,-3.9801144708875134_dp,2.0e-8_dp,'ADF_ct2 statistic')
 call check(st%pvalue,0.0093829045216873713_dp,2.0e-8_dp,'ADF_ct2 pvalue')
 call check(st%critical_values(1),-4.0383073894317789_dp,2.0e-8_dp,'ADF_ct2 critical')
 call check(st%critical_values(2),-3.4487032085591212_dp,2.0e-8_dp,'ADF_ct2 critical')
 call check(st%critical_values(3),-3.149449845280976_dp,2.0e-8_dp,'ADF_ct2 critical')
 st=adfuller(y,0,'n')
 if (st%status/=0) error stop 'ADF_n0 status'
 call check(st%statistic,-0.76672179726387235_dp,2.0e-8_dp,'ADF_n0 statistic')
 call check(st%pvalue,0.38450499085903367_dp,2.0e-8_dp,'ADF_n0 pvalue')
 call check(st%critical_values(1),-2.5847843612739214_dp,2.0e-8_dp,'ADF_n0 critical')
 call check(st%critical_values(2),-1.9434762390967262_dp,2.0e-8_dp,'ADF_n0 critical')
 call check(st%critical_values(3),-1.6147646689600208_dp,2.0e-8_dp,'ADF_n0 critical')
 st=adfuller(y,2,'n')
 if (st%status/=0) error stop 'ADF_n2 status'
 call check(st%statistic,0.061182165800305617_dp,2.0e-8_dp,'ADF_n2 statistic')
 call check(st%pvalue,0.70425766029567116_dp,2.0e-8_dp,'ADF_n2 pvalue')
 call check(st%critical_values(1),-2.585114358974359_dp,2.0e-8_dp,'ADF_n2 critical')
 call check(st%critical_values(2),-1.9435220495837635_dp,2.0e-8_dp,'ADF_n2 critical')
 call check(st%critical_values(3),-1.6147323393728696_dp,2.0e-8_dp,'ADF_n2 critical')
 st=kpss(y,'c',-1)
 if (st%status/=0) error stop 'KPSS_c-1 status'
 call check(st%statistic,1.7140417662156864_dp,2.0e-8_dp,'KPSS_c-1 statistic')
 call check(st%pvalue,0.01_dp,2.0e-8_dp,'KPSS_c-1 pvalue')
 if (st%usedlag/=6) error stop 'KPSS_c-1 usedlag'
 st=kpss(y,'c',4)
 if (st%status/=0) error stop 'KPSS_c4 status'
 call check(st%statistic,2.3351021763250377_dp,2.0e-8_dp,'KPSS_c4 statistic')
 call check(st%pvalue,0.01_dp,2.0e-8_dp,'KPSS_c4 pvalue')
 if (st%usedlag/=4) error stop 'KPSS_c4 usedlag'
 st=kpss(y,'ct',-1)
 if (st%status/=0) error stop 'KPSS_ct-1 status'
 call check(st%statistic,0.11051428506498456_dp,2.0e-8_dp,'KPSS_ct-1 statistic')
 call check(st%pvalue,0.10000000000000001_dp,2.0e-8_dp,'KPSS_ct-1 pvalue')
 if (st%usedlag/=5) error stop 'KPSS_ct-1 usedlag'
 st=kpss(y,'ct',4)
 if (st%status/=0) error stop 'KPSS_ct4 status'
 call check(st%statistic,0.12089766298586598_dp,2.0e-8_dp,'KPSS_ct4 statistic')
 call check(st%pvalue,0.096485809285433377_dp,2.0e-8_dp,'KPSS_ct4 pvalue')
 if (st%usedlag/=4) error stop 'KPSS_ct4 usedlag'
 selection=autoreg_select_order(y,5,'aic','c')
 if (selection%status/=0) error stop 'AR_caic status'
 if (selection%selected_lag/=4) then
 print *, 'AR_caic expected 4, got ',selection%selected_lag
 error stop 'AR_caic selected'
 end if
 selection=autoreg_select_order(y,5,'bic','c')
 if (selection%status/=0) error stop 'AR_cbic status'
 if (selection%selected_lag/=2) then
 print *, 'AR_cbic expected 2, got ',selection%selected_lag
 error stop 'AR_cbic selected'
 end if
 selection=autoreg_select_order(y,5,'hqic','c')
 if (selection%status/=0) error stop 'AR_chqic status'
 if (selection%selected_lag/=2) then
 print *, 'AR_chqic expected 2, got ',selection%selected_lag
 error stop 'AR_chqic selected'
 end if
 selection=autoreg_select_order(y,5,'aic','n')
 if (selection%status/=0) error stop 'AR_naic status'
 if (selection%selected_lag/=4) then
 print *, 'AR_naic expected 4, got ',selection%selected_lag
 error stop 'AR_naic selected'
 end if
 selection=autoreg_select_order(y,5,'bic','n')
 if (selection%status/=0) error stop 'AR_nbic status'
 if (selection%selected_lag/=2) then
 print *, 'AR_nbic expected 2, got ',selection%selected_lag
 error stop 'AR_nbic selected'
 end if
 selection=autoreg_select_order(y,5,'hqic','n')
 if (selection%status/=0) error stop 'AR_nhqic status'
 if (selection%selected_lag/=3) then
 print *, 'AR_nhqic expected 3, got ',selection%selected_lag
 error stop 'AR_nhqic selected'
 end if
 print *, 'test_stationarity: PASS'
contains
 subroutine check(a,b,tol,label)
 real(dp), intent(in) :: a,b,tol
 character(len=*), intent(in) :: label
 if (abs(a-b)>tol) then
 print *, label,a,b
 error stop 'reference mismatch'
 end if
 end subroutine
end program
