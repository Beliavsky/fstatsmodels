! Frozen statsmodels 0.14.6 references: tools/reference_duration.py
program test_duration
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_duration, only : survfunc_right, survfunc_results, survdiff, survdiff_results, &
        phreg_fit, phreg_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: time(n), no_ties(n), x(n,2), entry(n), offset(n), t, u, v, te, tc
    real(dp), allocatable :: prediction(:), surv(:,:), hr(:)
    integer :: event(n), group(n), i
    type(survfunc_results) :: km, km_entry
    type(survdiff_results) :: lr
    type(phreg_results) :: fit, fit_no_ties

    do i=1,n
        t=real(i,dp)
        x(i,1)=0.7_dp*sin(0.137_dp*t)+0.35_dp*cos(0.21_dp*t)
        x(i,2)=cos(0.087_dp*t)+0.2_dp*sin(0.27_dp*t)
        group(i)=mod(i,2)
        offset(i)=0.1_dp*sin(0.13_dp*t)
        u=modulo(0.6180339887498949_dp*t+0.171_dp,1.0_dp)
        v=modulo(0.4142135623730951_dp*t+0.293_dp,1.0_dp)
        te=-log(u)/exp(0.65_dp*x(i,1)-0.4_dp*x(i,2)+0.15_dp*real(group(i),dp))
        tc=-log(v)/0.48_dp
        event(i)=0
        if (te<=tc) event(i)=1
        time(i)=0.2_dp+real(nint(10.0_dp*min(te,tc)),dp)*0.1_dp
        entry(i)=time(i)*(0.15_dp+0.55_dp*(0.5_dp+0.5_dp*sin(0.19_dp*t)))
    end do
    if (sum(event)/=167) error stop 'Duration fixture event count changed'
    km=survfunc_right(time,event)
    if (km%status/=0) then
        print *, km%message
        error stop 'Kaplan-Meier failed'
    end if
    if (size(km%surv_times)/=26) error stop 'Kaplan-Meier event time count'
    call check_vector('KM S',km%surv_prob(:8), &
        [0.9416666666666667_dp,0.8560606060606061_dp,0.7479266347687401_dp, &
         0.6717048121171487_dp,0.6169733089076033_dp,0.5542302605441183_dp, &
         0.4932649318842652_dp,0.4700524645014763_dp],1.0e-12_dp)
    call check_vector('KM SE',km%surv_prob_se(:3), &
        [0.01512869177473104_dp,0.02285309143240626_dp,0.02871099359000217_dp],1.0e-11_dp)
    prediction=km%predict([0.0_dp,0.2_dp,0.35_dp,20.0_dp])
    call check_vector('KM prediction',prediction, &
        [1.0_dp,km%surv_prob(1),km%surv_prob(2),km%surv_prob(size(km%surv_prob))],1.0e-12_dp)
    km_entry=survfunc_right(time,event,entry=entry)
    if (km_entry%status/=0) error stop 'Kaplan-Meier delayed entry failed'
    call check_vector('KM entry',km_entry%surv_prob(:3), &
        [0.8426966292134832_dp,0.6961406936980948_dp,0.5456237869525609_dp],1.0e-12_dp)
    lr=survdiff(time,event,group)
    if (lr%status/=0) then
        print *, lr%message
        error stop 'Log-rank failed'
    end if
    call check('Logrank chisq',lr%chisq,2.352515396123592_dp,5.0e-10_dp)
    call check('Logrank p',lr%pvalue,0.1250810325395878_dp,5.0e-10_dp)
    lr=survdiff(time,event,group,entry=entry)
    call check('Logrank entry',lr%chisq,2.637254113872094_dp,5.0e-10_dp)

    fit=phreg_fit(time,event,x,ties='breslow')
    call valid_fit('Cox Breslow',fit)
    call check_vector('Breslow params',fit%params,[0.4159856475395339_dp,-0.3450900225353058_dp],2.0e-6_dp)
    call check_vector('Breslow bse',fit%bse,[0.1440392876029545_dp,0.1093271352247769_dp],2.0e-6_dp)
    call check('Breslow llf',fit%llf,-751.4503788130731_dp,2.0e-8_dp)
    call check('Breslow baseline first event',fit%baseline_cumulative_hazard(1),0.05581933453217414_dp,2.0e-6_dp)
    hr=fit%predict_hr(x(1:2,:))
    call check_vector('Cox HR',hr,exp(matmul(x(1:2,:),fit%params)),1.0e-12_dp)
    surv=fit%predict_survival(x(1:2,:),[0.0_dp,0.2_dp,0.5_dp])
    if (any(.not. ieee_is_finite(surv))) error stop 'Cox survival nonfinite'
    if (any(surv<0.0_dp) .or. any(surv>1.0_dp)) error stop 'Cox survival out of range'
    call check('Cox S at t=0',surv(1,1),1.0_dp,1.0e-12_dp)
    call check('Cox baseline hazard',-log(surv(1,2))/hr(1),fit%baseline_cumulative_hazard(1),1.0e-12_dp)

    fit=phreg_fit(time,event,x,ties='efron')
    call valid_fit('Cox Efron',fit)
    call check_vector('Efron params',fit%params,[0.4371365461971325_dp,-0.359507781960177_dp],2.0e-6_dp)
    call check_vector('Efron bse',fit%bse,[0.1439631602396134_dp,0.1092481280647647_dp],2.0e-6_dp)
    call check('Efron llf',fit%llf,-742.6418746761483_dp,2.0e-8_dp)

    fit=phreg_fit(time,event,x,ties='efron',entry=entry,strata=group,offset=offset)
    call valid_fit('Cox Efron stratified delayed entry',fit)
    call check_vector('Efron strata params',fit%params, &
        [0.2304636271295934_dp,-0.3167439624328144_dp],2.0e-6_dp)
    call check_vector('Efron strata bse',fit%bse, &
        [0.1489364068279053_dp,0.1189197485800991_dp],2.0e-6_dp)
    call check('Efron strata llf',fit%llf,-566.7901594864657_dp,2.0e-8_dp)
    surv=fit%predict_survival(x(1:2,:),[0.0_dp,0.4_dp,2.0_dp],strata=group(1:2),offset=offset(1:2))
    if (any(.not. ieee_is_finite(surv))) error stop 'Stratified Cox survival nonfinite'
    if (any(surv<0.0_dp) .or. any(surv>1.0_dp)) error stop 'Stratified Cox survival out of range'

    ! When all event times are distinct, Breslow and Efron must agree.
    do i=1,n
        no_ties(i)=time(i)+1.0e-7_dp*real(i,dp)
    end do
    fit_no_ties=phreg_fit(no_ties,event,x,ties='breslow')
    call valid_fit('Cox no ties Breslow',fit_no_ties)
    fit=phreg_fit(no_ties,event,x,ties='efron')
    call valid_fit('Cox no ties Efron',fit)
    call check_vector('No-tie method agreement params',fit%params,fit_no_ties%params,1.0e-10_dp)
    call check_vector('No-tie method agreement bse',fit%bse,fit_no_ties%bse,1.0e-10_dp)
    call check('No-tie method agreement llf',fit%llf,fit_no_ties%llf,1.0e-10_dp)
    km=survfunc_right(time,0*event)
    if (km%status/=0 .or. size(km%surv_times)/=0) error stop 'All censored KM failure'
    prediction=km%predict([0.2_dp,3.0_dp])
    call check_vector('All-censored KM',prediction,[1.0_dp,1.0_dp],1.0e-12_dp)

    fit=phreg_fit(time,event,x,ties='not_a_tie_method')
    if (fit%status==0) error stop 'Unknown Cox tie method accepted'
    fit=phreg_fit(time,event,reshape([(1.0_dp,i=1,n)],[n,1]))
    if (fit%status==0) error stop 'Cox constant predictor accepted'
    km=survfunc_right(time,event(1:n-1))
    if (km%status==0) error stop 'Kaplan-Meier bad input accepted'
    lr=survdiff(time,event,group+1,entry=time)
    if (lr%status==0) error stop 'Log-rank impossible entry accepted'
    print *, 'test_duration: PASS'
contains
    subroutine valid_fit(label,res)
        character(len=*), intent(in) :: label !! label
        type(phreg_results), intent(in) :: res !! fitted Cox model
        if (res%status/=0 .or. .not. res%converged) then
            print *, label, res%message, res%iterations, res%gradient_inf_norm
            error stop 'Cox fit did not converge'
        end if
        if (any(.not. ieee_is_finite(res%bse))) error stop 'Nonfinite Cox SE'
    end subroutine valid_fit
    subroutine check(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label !! statistic
        real(dp), intent(in) :: actual !! observed
        real(dp), intent(in) :: expected !! frozen Python value
        real(dp), intent(in) :: tolerance !! relative tolerance
        if (.not. ieee_is_finite(actual)) error stop 'Nonfinite duration reference'
        if (abs(actual-expected)>tolerance*max(1.0_dp,abs(expected))) then
            print *, label, actual, expected, abs(actual-expected)
            error stop 'Duration numerical reference mismatch'
        end if
    end subroutine check
    subroutine check_vector(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label !! statistic
        real(dp), intent(in) :: actual(:) !! Fortran vector
        real(dp), intent(in) :: expected(:) !! Python vector
        real(dp), intent(in) :: tolerance !! relative tolerance
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Duration vector shape mismatch'
        do j=1,size(expected)
            call check(label,actual(j),expected(j),tolerance)
        end do
    end subroutine check_vector
end program test_duration
