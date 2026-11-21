program test_arima
 use iso_fortran_env, only: real64
 use statsmodels
 implicit none
 integer, parameter :: dp=real64
 real(dp) :: y(200), integrated(200)
 real(dp), allocatable :: pred(:)
 type(arima_results) :: m
 type(regression_results) :: unused
 integer :: i
 y(1:3)=[ -0.18336461853580638_dp, -0.25570097704712424_dp, 1.153913544712053_dp ]
 y(4:6)=[ 1.2545066082487555_dp, 1.1864347175653915_dp, 1.5761337782931919_dp ]
 y(7:9)=[ 1.1411401135734294_dp, -0.68898151156369725_dp, 0.23073803658972164_dp ]
 y(10:12)=[ -0.06906455927132682_dp, -0.45464384435621319_dp, -0.22339119148282588_dp ]
 y(13:15)=[ -0.49890024225502116_dp, -0.65778757391030052_dp, -0.095256825667379086_dp ]
 y(16:18)=[ 0.6618136310138375_dp, 1.1133079178774068_dp, 0.84187188172377792_dp ]
 y(19:21)=[ 2.2456480951482209_dp, 1.9716435849125138_dp, 0.059252314345119225_dp ]
 y(22:24)=[ -0.50377763848015833_dp, 0.36050008850236021_dp, 0.53022911334757106_dp ]
 y(25:27)=[ 0.90529925632375874_dp, 1.0105353001016364_dp, 0.75147068754295432_dp ]
 y(28:30)=[ 0.58872696668733493_dp, 0.98962416546638043_dp, 0.27971967859259705_dp ]
 y(31:33)=[ 0.2978894563765182_dp, 0.18684265481372345_dp, 1.170196899328044_dp ]
 y(34:36)=[ 1.2515833037775739_dp, 0.33450229780091451_dp, -0.067967852895130465_dp ]
 y(37:39)=[ 1.0681955644451853_dp, 2.8562955861802135_dp, 3.303615072795461_dp ]
 y(40:42)=[ 2.0046494153473584_dp, 0.31215642557679901_dp, 0.20473498733657819_dp ]
 y(43:45)=[ 0.27158250517714611_dp, -0.32256774804815241_dp, -2.238861372465323_dp ]
 y(46:48)=[ -2.7385507718167963_dp, -1.7398206666335905_dp, -0.7372317765690648_dp ]
 y(49:51)=[ -0.47220414109498943_dp, 0.74982387024304864_dp, 0.92803365369721513_dp ]
 y(52:54)=[ -0.309665772709249_dp, 0.64968876627151184_dp, 1.2198094095727823_dp ]
 y(55:57)=[ 1.5386634638328023_dp, -0.024967889164938056_dp, 0.023420972936205098_dp ]
 y(58:60)=[ -0.73978213242182966_dp, -0.63810547510480597_dp, 0.31036136823042443_dp ]
 y(61:63)=[ 0.92633704707940956_dp, 0.97206172600393026_dp, 1.2643297221555987_dp ]
 y(64:66)=[ -0.30231282538580828_dp, -0.2498049690437707_dp, 0.24204595825235434_dp ]
 y(67:69)=[ 0.41475794366835406_dp, 0.8319119912284626_dp, 0.71873613400565084_dp ]
 y(70:72)=[ 1.1167307807400335_dp, 0.52094525848166762_dp, -0.030757517833829878_dp ]
 y(73:75)=[ -0.10335927138988138_dp, -1.6012095215380044_dp, -0.37848679224554349_dp ]
 y(76:78)=[ 0.85376311993665976_dp, 0.90509782305296949_dp, 1.3015414062282165_dp ]
 y(79:81)=[ 0.091327234906290966_dp, 0.65040951798626045_dp, -0.40273460978379444_dp ]
 y(82:84)=[ -0.999166282617866_dp, -0.55959561589712192_dp, 0.90589497658747464_dp ]
 y(85:87)=[ 0.016401296823875477_dp, -0.44771378157991087_dp, -0.7385168658554313_dp ]
 y(88:90)=[ -0.96172557041929418_dp, -0.40318266966262656_dp, 0.30500855572631019_dp ]
 y(91:93)=[ 0.69370984881038644_dp, 0.35511908535177494_dp, 0.23693940440130151_dp ]
 y(94:96)=[ 0.85917199188901572_dp, 1.2036654175046448_dp, 1.3929344615156274_dp ]
 y(97:99)=[ 0.27307726573091967_dp, 0.35039650352367752_dp, 0.97494213409183828_dp ]
 y(100:102)=[ 1.2146173977521437_dp, 0.56261562596169179_dp, 0.40335222205409649_dp ]
 y(103:105)=[ 0.3263089143308921_dp, 1.4109481735817206_dp, 0.64080286949946674_dp ]
 y(106:108)=[ -0.11990895074360286_dp, -0.99387413865257535_dp, -1.0101015933488995_dp ]
 y(109:111)=[ 0.28518926930681787_dp, -0.78288230189961383_dp, 0.49658559716145462_dp ]
 y(112:114)=[ 0.76674541343379365_dp, -0.42189600456572163_dp, -0.20826803169866065_dp ]
 y(115:117)=[ -1.4908432106669243_dp, -2.2722740620026771_dp, -0.73764993549378155_dp ]
 y(118:120)=[ 0.23330753472638133_dp, 1.1885896857024085_dp, 0.58389523973703072_dp ]
 y(121:123)=[ -1.0643995898103484_dp, -1.6933031070556259_dp, -0.95766149547118196_dp ]
 y(124:126)=[ -0.25548743107933891_dp, -0.43413222406351043_dp, -1.3809431854008791_dp ]
 y(127:129)=[ -0.48749462435175184_dp, 1.3959721619690841_dp, 1.0800132166923047_dp ]
 y(130:132)=[ 0.39255045651281617_dp, -0.055815242414047811_dp, -0.46858174868674651_dp ]
 y(133:135)=[ 0.069422594890934247_dp, -0.068593607283484737_dp, -1.0175955838563613_dp ]
 y(136:138)=[ 0.20529253733604558_dp, 0.88532309195568115_dp, 1.9113425441660599_dp ]
 y(139:141)=[ 1.9792754064880211_dp, 1.9527721357196361_dp, 0.9497648891940742_dp ]
 y(142:144)=[ 0.29055784887098507_dp, -0.58592881283195974_dp, -1.3418150267856435_dp ]
 y(145:147)=[ -0.92962234232616092_dp, -1.1076680171625581_dp, -1.0759385734745897_dp ]
 y(148:150)=[ -0.37128094348591612_dp, 0.097900139591672528_dp, 1.170658646161034_dp ]
 y(151:153)=[ 0.075432418057169659_dp, -0.21360404801743446_dp, 0.56992843919294056_dp ]
 y(154:156)=[ 0.1712875680754665_dp, -0.5230506845762426_dp, 0.10076801921206641_dp ]
 y(157:159)=[ 1.4667657654006325_dp, 1.8017123168861171_dp, 1.846979472705037_dp ]
 y(160:162)=[ -0.089669916792984083_dp, 0.69741396517387622_dp, 0.19694079042933127_dp ]
 y(163:165)=[ -0.60882855499767874_dp, -1.3136066537060065_dp, -0.56037806281282587_dp ]
 y(166:168)=[ 1.366253234523461_dp, 1.0166944536580962_dp, 0.89033387803436048_dp ]
 y(169:171)=[ 1.1648524821119333_dp, 0.69611992334083683_dp, 0.94882827767764932_dp ]
 y(172:174)=[ 1.0801282537245227_dp, 0.30973613236447317_dp, 0.61306155337600787_dp ]
 y(175:177)=[ 0.65754299695680829_dp, -0.33264176919632932_dp, 0.11762269987435686_dp ]
 y(178:180)=[ -0.36069506432138176_dp, -0.78112919843620565_dp, -0.80685148504675119_dp ]
 y(181:183)=[ 0.088459868422061327_dp, -0.21611451550092098_dp, 0.96535733522632117_dp ]
 y(184:186)=[ 1.3730532600896856_dp, 0.81144950027270302_dp, 0.61065870270745082_dp ]
 y(187:189)=[ 0.83629101983938259_dp, 0.76273637685103046_dp, 0.96838677112114879_dp ]
 y(190:192)=[ 1.1903856059138918_dp, 0.56619762590823064_dp, -0.34436331049276769_dp ]
 y(193:195)=[ 0.37475523330960958_dp, -0.48225499901988345_dp, -0.40929132708940008_dp ]
 y(196:198)=[ -1.0482947605958086_dp, 0.71374762571568984_dp, 0.48246223933069404_dp ]
 y(199:200)=[ -0.21055766374305954_dp, -0.18365402203124243_dp ]
 integrated(1)=y(1)
 do i=2,size(y)
   integrated(i)=integrated(i-1)+y(i)
 end do
 m=arima_css(y, 0, 0, 0, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'white fit'
 end if
 if (size(m%ar)/=0 .or. size(m%ma)/=0) error stop 'white shape'
 if (m%n_eff/=200) error stop 'white sample'
 call check(m%sigma2,0.84551356307676562_dp,2.0e-6_dp,'white sigma2')
 call check(m%intercept,0.25639926241266708_dp,3.0e-4_dp,'white intercept')
 pred=m%forecast(3)
 call check(pred(1),0.25639926241266708_dp,8.0e-4_dp,'white forecast1')
 call check(pred(2),0.25639926241266708_dp,8.0e-4_dp,'white forecast2')
 call check(pred(3),0.25639926241266708_dp,8.0e-4_dp,'white forecast3')
 m=arima_css(y, 1, 0, 0, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'ar1 fit'
 end if
 if (size(m%ar)/=1 .or. size(m%ma)/=0) error stop 'ar1 shape'
 if (m%n_eff/=199) error stop 'ar1 sample'
 call check(m%sigma2,0.51031177342355383_dp,2.0e-6_dp,'ar1 sigma2')
 call check(m%intercept,0.095300101640864832_dp,3.0e-4_dp,'ar1 intercept')
 call check(m%ar(1),0.63148625272268666_dp,3.0e-4_dp,'ar1 ar1')
 pred=m%forecast(3)
 call check(pred(1),-0.020674888529094188_dp,8.0e-4_dp,'ar1 forecast1')
 call check(pred(2),0.082244193758167883_dp,8.0e-4_dp,'ar1 forecast2')
 call check(pred(3),0.14723617936540884_dp,8.0e-4_dp,'ar1 forecast3')
 m=arima_css(y, 0, 0, 1, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'ma1 fit'
 end if
 if (size(m%ar)/=0 .or. size(m%ma)/=1) error stop 'ma1 shape'
 if (m%n_eff/=199) error stop 'ma1 sample'
 call check(m%sigma2,0.5188637140149357_dp,2.0e-6_dp,'ma1 sigma2')
 call check(m%intercept,0.26200994471153444_dp,3.0e-4_dp,'ma1 intercept')
 call check(m%ma(1),0.63562000974144262_dp,3.0e-4_dp,'ma1 ma1')
 pred=m%forecast(3)
 call check(pred(1),0.016951704490112046_dp,8.0e-4_dp,'ma1 forecast1')
 call check(pred(2),0.26200994471153444_dp,8.0e-4_dp,'ma1 forecast2')
 call check(pred(3),0.26200994471153444_dp,8.0e-4_dp,'ma1 forecast3')
 m=arima_css(y, 1, 0, 1, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'arma11 fit'
 end if
 if (size(m%ar)/=1 .or. size(m%ma)/=1) error stop 'arma11 shape'
 if (m%n_eff/=199) error stop 'arma11 sample'
 call check(m%sigma2,0.47523063745143507_dp,2.0e-6_dp,'arma11 sigma2')
 call check(m%intercept,0.14915962505551597_dp,3.0e-4_dp,'arma11 intercept')
 call check(m%ar(1),0.42727828816990943_dp,3.0e-4_dp,'arma11 ar1')
 call check(m%ma(1),0.37364996182054561_dp,3.0e-4_dp,'arma11 ma1')
 pred=m%forecast(3)
 call check(pred(1),0.03316772250812533_dp,8.0e-4_dp,'arma11 forecast1')
 call check(pred(2),0.16333147275128235_dp,8.0e-4_dp,'arma11 forecast2')
 call check(pred(3),0.2189476171369541_dp,8.0e-4_dp,'arma11 forecast3')
 m=arima_css(integrated, 1, 1, 1, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'i11 fit'
 end if
 if (size(m%ar)/=1 .or. size(m%ma)/=1) error stop 'i11 shape'
 if (m%n_eff/=198) error stop 'i11 sample'
 call check(m%sigma2,0.4783311160954381_dp,2.0e-6_dp,'i11 sigma2')
 call check(m%intercept,0.14828082341842821_dp,3.0e-4_dp,'i11 intercept')
 call check(m%ar(1),0.43066058995001272_dp,3.0e-4_dp,'i11 ar1')
 call check(m%ma(1),0.36684257167082324_dp,3.0e-4_dp,'i11 ma1')
 pred=m%forecast(3)
 call check(pred(1),51.312862042984314_dp,8.0e-4_dp,'i11 forecast1')
 call check(pred(2),51.475358783180511_dp,8.0e-4_dp,'i11 forecast2')
 call check(pred(3),51.69362054859679_dp,8.0e-4_dp,'i11 forecast3')
 m=arima_css(integrated, 0, 1, 0, include_intercept=.false.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'i10 fit'
 end if
 if (size(m%ar)/=0 .or. size(m%ma)/=0) error stop 'i10 shape'
 if (m%n_eff/=199) error stop 'i10 sample'
 call check(m%sigma2,0.91566435369434307_dp,2.0e-6_dp,'i10 sigma2')
 pred=m%forecast(3)
 call check(pred(1),51.279852482533428_dp,8.0e-4_dp,'i10 forecast1')
 call check(pred(2),51.279852482533428_dp,8.0e-4_dp,'i10 forecast2')
 call check(pred(3),51.279852482533428_dp,8.0e-4_dp,'i10 forecast3')
 m=arima_css(integrated, 0, 2, 0, include_intercept=.false.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'i20 fit'
 end if
 if (size(m%ar)/=0 .or. size(m%ma)/=0) error stop 'i20 shape'
 if (m%n_eff/=198) error stop 'i20 sample'
 call check(m%sigma2,0.62871177610453699_dp,2.0e-6_dp,'i20 sigma2')
 pred=m%forecast(3)
 call check(pred(1),51.096198460502187_dp,8.0e-4_dp,'i20 forecast1')
 call check(pred(2),50.912544438470945_dp,8.0e-4_dp,'i20 forecast2')
 call check(pred(3),50.728890416439704_dp,8.0e-4_dp,'i20 forecast3')
 m=arima_css(y, 2, 0, 0, include_intercept=.true.)
 if (m%status/=0) then
   print *, trim(m%message)
   error stop 'arma20 fit'
 end if
 if (size(m%ar)/=2 .or. size(m%ma)/=0) error stop 'arma20 shape'
 if (m%n_eff/=198) error stop 'arma20 sample'
 call check(m%sigma2,0.47353423980875142_dp,2.0e-6_dp,'arma20 sigma2')
 call check(m%intercept,0.12325991345751798_dp,3.0e-4_dp,'arma20 intercept')
 call check(m%ar(1),0.80505871768195492_dp,3.0e-4_dp,'arma20 ar1')
 call check(m%ar(2),-0.27606322155457103_dp,3.0e-4_dp,'arma20 ar2')
 pred=m%forecast(3)
 call check(pred(1),0.033534868959825562_dp,8.0e-4_dp,'arma20 forecast1')
 call check(pred(2),0.20095757303334649_dp,8.0e-4_dp,'arma20 forecast2')
 call check(pred(3),0.27578481555276191_dp,8.0e-4_dp,'arma20 forecast3')
 m=arima_css(y,-1,0,0)
 if (m%status==0) error stop 'negative p accepted'
 m=arima_css(y,0,3,0)
 if (m%status==0) error stop 'unsupported d accepted'
 m=arima_css(y,0,0,1,max_iter=0)
 if (m%status==0) error stop 'zero max_iter accepted'
 print *, 'test_arima: PASS'
contains
 subroutine check(a,b,tol,label)
   real(dp), intent(in) :: a,b,tol
   character(len=*), intent(in) :: label
   if (abs(a-b)>tol) then
     print *, label, a, b
     error stop 'reference mismatch'
   end if
 end subroutine check
end program
