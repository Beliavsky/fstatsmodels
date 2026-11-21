! Generated reference constants from Python statsmodels by tools/make_test_fixtures.py.
! Compared against statsmodels 0.14.6, with deterministic input data.
program test_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : ols, wls, regression_results, add_constant
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: names(6) = [character(len=12) :: &
        'nonrobust','HC0','HC1','HC2','HC3','HAC']
    type(regression_results) :: fit
    real(dp) :: x(18,2), y(18), w(18), idx
    real(dp), allocatable :: conf(:,:), pred(:), design(:,:)
    integer :: i, j
    real(dp), parameter :: expected_ols_params(3,6) = reshape([ &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp, &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp, &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp, &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp, &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp, &
       1.22790858708237804e+00_dp, 5.50786313568200736e-01_dp, -7.21981979562201004e-01_dp ], [3,6])
    real(dp), parameter :: expected_ols_bse(3,6) = reshape([ &
       6.28129939468897169e-02_dp, 3.36332582543073522e-02_dp, 3.55404387122867857e-02_dp, &
       4.88660332394769345e-02_dp, 3.35670734669782853e-02_dp, 2.52733048199919597e-02_dp, &
       5.35300574021175257e-02_dp, 3.67708866545942981e-02_dp, 2.76855183052272767e-02_dp, &
       5.44936395538435578e-02_dp, 3.73810239883115222e-02_dp, 2.80947602657382785e-02_dp, &
       6.08773812915868323e-02_dp, 4.16926434811156210e-02_dp, 3.13007356047299221e-02_dp, &
       3.08999358732702095e-02_dp, 1.64775667050003176e-02_dp, 2.29333175966490374e-02_dp ], [3,6])
    real(dp), parameter :: expected_ols_pvalues(3,6) = reshape([ &
       4.39091436323570729e-12_dp, 5.58806767416044883e-11_dp, 2.51667948488888266e-12_dp, &
       2.45539762570903430e-139_dp, 1.66181981705160901e-60_dp, 1.72859606307168598e-179_dp, &
       1.91163558106984938e-116_dp, 1.00919022721455854e-50_dp, 6.48366192389660041e-150_dp, &
       1.96863848533659702e-112_dp, 3.87723895570950471e-49_dp, 1.22743996662516300e-145_dp, &
       1.78935682448874916e-90_dp, 7.61786127725877838e-40_dp, 1.01698030422476132e-117_dp, &
       0.00000000000000000e+00_dp, 5.66346359146948882e-245_dp, 1.54200308658132973e-217_dp ], [3,6])
    real(dp), parameter :: expected_ols_tvalues(3,6) = reshape([ &
       1.95486396989866762e+01_dp, 1.63762401312297037e+01_dp, -2.03143800617352142e+01_dp, &
       2.51280594245247499e+01_dp, 1.64085294510419111e+01_dp, -2.85669794553774032e+01_dp, &
       2.29386749552374809e+01_dp, 1.49788695263725256e+01_dp, -2.60779650791614124e+01_dp, &
       2.25330625213446751e+01_dp, 1.47343827108755292e+01_dp, -2.56981007395411787e+01_dp, &
       2.01701939378932060e+01_dp, 1.32106354402228146e+01_dp, -2.30659748281794599e+01_dp, &
       3.97382244454614693e+01_dp, 3.34264350695092602e+01_dp, -3.14817939672058316e+01_dp ], [3,6])
    real(dp), parameter :: expected_ols_rsquared(6) = [ &
       9.78989370297877137e-01_dp, 9.78989370297877137e-01_dp, 9.78989370297877137e-01_dp, &
       9.78989370297877137e-01_dp, 9.78989370297877137e-01_dp, 9.78989370297877137e-01_dp ]
    real(dp), parameter :: expected_ols_rsquared_adj(6) = [ &
       9.76187953004260756e-01_dp, 9.76187953004260756e-01_dp, 9.76187953004260756e-01_dp, &
       9.76187953004260756e-01_dp, 9.76187953004260756e-01_dp, 9.76187953004260756e-01_dp ]
    real(dp), parameter :: expected_ols_fvalue(6) = [ &
       3.49462171354732391e+02_dp, 4.97509405084109915e+02_dp, 4.14591170903424995e+02_dp, &
       4.05058108132759173e+02_dp, 3.28536079415986876e+02_dp, 9.42274206107757209e+02_dp ]
    real(dp), parameter :: expected_ols_f_pvalue(6) = [ &
       2.61995007222542953e-13_dp, 1.94184015741830484e-14_dp, 7.45439610641259385e-14_dp, &
       8.84750922209347896e-14_dp, 4.12159350809920145e-13_dp, 1.70140103987266183e-16_dp ]
    real(dp), parameter :: expected_ols_ssr(6) = [ &
       1.38837341341405324e-01_dp, 1.38837341341405324e-01_dp, 1.38837341341405324e-01_dp, &
       1.38837341341405324e-01_dp, 1.38837341341405324e-01_dp, 1.38837341341405324e-01_dp ]
    real(dp), parameter :: expected_ols_scale(6) = [ &
       9.25582275609368801e-03_dp, 9.25582275609368801e-03_dp, 9.25582275609368801e-03_dp, &
       9.25582275609368801e-03_dp, 9.25582275609368801e-03_dp, 9.25582275609368801e-03_dp ]
    real(dp), parameter :: expected_ols_llf(6) = [ &
       1.82425223586696852e+01_dp, 1.82425223586696852e+01_dp, 1.82425223586696852e+01_dp, &
       1.82425223586696852e+01_dp, 1.82425223586696852e+01_dp, 1.82425223586696852e+01_dp ]
    real(dp), parameter :: expected_ols_aic(6) = [ &
       -3.04850447173393704e+01_dp, -3.04850447173393704e+01_dp, -3.04850447173393704e+01_dp, &
       -3.04850447173393704e+01_dp, -3.04850447173393704e+01_dp, -3.04850447173393704e+01_dp ]
    real(dp), parameter :: expected_ols_bic(6) = [ &
       -2.78139294436508777e+01_dp, -2.78139294436508777e+01_dp, -2.78139294436508777e+01_dp, &
       -2.78139294436508777e+01_dp, -2.78139294436508777e+01_dp, -2.78139294436508777e+01_dp ]
    real(dp), parameter :: expected_wls_params(3,6) = reshape([ &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp, &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp, &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp, &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp, &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp, &
       1.22346692664198708e+00_dp, 5.51461664656043737e-01_dp, -7.23612256001149867e-01_dp ], [3,6])
    real(dp), parameter :: expected_wls_bse(3,6) = reshape([ &
       6.58269189376240321e-02_dp, 3.49988590542557668e-02_dp, 3.64142737806651823e-02_dp, &
       4.93238295949791419e-02_dp, 3.46384494637032442e-02_dp, 2.66173071387272239e-02_dp, &
       5.40315481834219569e-02_dp, 3.79445202565459813e-02_dp, 2.91577990798483760e-02_dp, &
       5.50654791214228792e-02_dp, 3.88042850765347377e-02_dp, 2.98071913818676766e-02_dp, &
       6.16573391927076608e-02_dp, 4.35718250365310714e-02_dp, 3.34707264872095220e-02_dp, &
       3.32084290830203174e-02_dp, 1.81071513148324224e-02_dp, 2.49689903141092281e-02_dp ], [3,6])
    real(dp), parameter :: expected_wls_pvalues(3,6) = reshape([ &
       9.10313770827268158e-12_dp, 9.67280066068420289e-11_dp, 3.46358677732603142e-12_dp, &
       7.96038754416663279e-136_dp, 4.56664108461604187e-57_dp, 9.56603891764106398e-163_dp, &
       1.61440617263403686e-113_dp, 7.44675258341433695e-48_dp, 5.86029553243125189e-136_dp, &
       2.28042924483364326e-109_dp, 7.78978478446495818e-46_dp, 3.47814352119786959e-130_dp, &
       1.26655526239643501e-87_dp, 1.03144293194268811e-36_dp, 1.18366107900327725e-103_dp, &
       3.91934477753169748e-297_dp, 1.01414840816167990e-203_dp, 1.16089022204128700e-184_dp ], [3,6])
    real(dp), parameter :: expected_wls_tvalues(3,6) = reshape([ &
       1.85861186637234859e+01_dp, 1.57565612010711380e+01_dp, -1.98716651706333067e+01_dp, &
       2.48047837462833272e+01_dp, 1.59205066391296324e+01_dp, -2.71857799975685772e+01_dp, &
       2.26435659864614642e+01_dp, 1.45333676886034304e+01_dp, -2.48171082467350885e+01_dp, &
       2.22184015496199514e+01_dp, 1.42113599971853883e+01_dp, -2.42764320438905230e+01_dp, &
       1.98430055961073499e+01_dp, 1.26563820586742128e+01_dp, -2.16192575406951661e+01_dp, &
       3.68420596946440213e+01_dp, 3.04554623235691118e+01_dp, -2.89804372102406660e+01_dp ], [3,6])
    real(dp), parameter :: expected_wls_rsquared(6) = [ &
       9.78859803021448815e-01_dp, 9.78859803021448815e-01_dp, 9.78859803021448815e-01_dp, &
       9.78859803021448815e-01_dp, 9.78859803021448815e-01_dp, 9.78859803021448815e-01_dp ]
    real(dp), parameter :: expected_wls_rsquared_adj(6) = [ &
       9.76041110090975272e-01_dp, 9.76041110090975272e-01_dp, 9.76041110090975272e-01_dp, &
       9.76041110090975272e-01_dp, 9.76041110090975272e-01_dp, 9.76041110090975272e-01_dp ]
    real(dp), parameter :: expected_wls_fvalue(6) = [ &
       3.47274366937522245e+02_dp, 4.58713560425156913e+02_dp, 3.82261300354297475e+02_dp, &
       3.69331868211509345e+02_dp, 2.96219190162016844e+02_dp, 7.52522783861012272e+02_dp ]
    real(dp), parameter :: expected_wls_f_pvalue(6) = [ &
       2.74358059320191100e-13_dp, 3.53649228545936213e-14_dp, 1.35509302174352908e-13_dp, &
       1.74522851292948655e-13_dp, 8.79868411928030616e-13_dp, 9.05231978777149395e-16_dp ]
    real(dp), parameter :: expected_wls_ssr(6) = [ &
       1.26839444755256853e-01_dp, 1.26839444755256853e-01_dp, 1.26839444755256853e-01_dp, &
       1.26839444755256853e-01_dp, 1.26839444755256853e-01_dp, 1.26839444755256853e-01_dp ]
    real(dp), parameter :: expected_wls_scale(6) = [ &
       8.45596298368378983e-03_dp, 8.45596298368378983e-03_dp, 8.45596298368378983e-03_dp, &
       8.45596298368378983e-03_dp, 8.45596298368378983e-03_dp, 8.45596298368378983e-03_dp ]
    real(dp), parameter :: expected_wls_llf(6) = [ &
       1.74996206833226644e+01_dp, 1.74996206833226644e+01_dp, 1.74996206833226644e+01_dp, &
       1.74996206833226644e+01_dp, 1.74996206833226644e+01_dp, 1.74996206833226644e+01_dp ]
    real(dp), parameter :: expected_wls_aic(6) = [ &
       -2.89992413666453288e+01_dp, -2.89992413666453288e+01_dp, -2.89992413666453288e+01_dp, &
       -2.89992413666453288e+01_dp, -2.89992413666453288e+01_dp, -2.89992413666453288e+01_dp ]
    real(dp), parameter :: expected_wls_bic(6) = [ &
       -2.63281260929568361e+01_dp, -2.63281260929568361e+01_dp, -2.63281260929568361e+01_dp, &
       -2.63281260929568361e+01_dp, -2.63281260929568361e+01_dp, -2.63281260929568361e+01_dp ]
    real(dp), parameter :: expected_ols_ci(3,2) = reshape([ &
       1.09402585967903088e+00_dp, 4.79098720546362766e-01_dp, -7.97734631504499747e-01_dp, &
       1.36179131448572521e+00_dp, 6.22473906590038761e-01_dp, -6.46229327619902261e-01_dp ], [3,2])
    real(dp), parameter :: expected_wls_ci(3,2) = reshape([ &
       1.08316017018678812e+00_dp, 4.76863362429739646e-01_dp, -8.01227443302837905e-01_dp, &
       1.36377368309718605e+00_dp, 6.26059966882347885e-01_dp, -6.45997068699461829e-01_dp ], [3,2])

    do i=1,18
        idx=real(i,dp)
        x(i,1)=idx*0.13_dp
        x(i,2)=real(mod(i*7,11),dp)*0.21_dp
        y(i)=1.2_dp+0.55_dp*x(i,1)-0.7_dp*x(i,2) + &
            0.12_dp*sin(idx*1.8_dp)+0.032_dp*cos(idx*2.1_dp)
        w(i)=0.5_dp+0.13_dp*real(mod(i,7),dp)
    end do
    design=add_constant(x)
    call ensure(size(design,2)==3,'add_constant adds a column')
    call ensure(size(add_constant(design),2)==3,'add_constant does not duplicate constant')
    do j=1,6
        if (names(j)=='HAC') then
            fit=ols(y,x,add_intercept=.true.,cov_type=trim(names(j)),hac_lags=2)
        else
            fit=ols(y,x,add_intercept=.true.,cov_type=trim(names(j)))
        end if
        call ensure(fit%status==0,'OLS status '//trim(names(j)))
        call ensure(fit%rank==3 .and. fit%df_resid==15 .and. fit%df_model==2,'OLS degrees of freedom')
        call array_close(fit%params,expected_ols_params(:,j),1.0e-10_dp,'OLS params '//trim(names(j)))
        call array_close(fit%bse,expected_ols_bse(:,j),1.0e-8_dp,'OLS SE '//trim(names(j)))
        call array_close(fit%pvalues,expected_ols_pvalues(:,j),1.0e-8_dp,'OLS pvalues '//trim(names(j)))
        call array_close(fit%tvalues,expected_ols_tvalues(:,j),1.0e-8_dp,'OLS t/z '//trim(names(j)))
        call close(fit%rsquared,expected_ols_rsquared(j),1.0e-10_dp,'OLS R2')
        call close(fit%rsquared_adj,expected_ols_rsquared_adj(j),1.0e-10_dp,'OLS adj R2')
        call close(fit%fvalue,expected_ols_fvalue(j),1.0e-8_dp,'OLS F')
        call close(fit%f_pvalue,expected_ols_f_pvalue(j),1.0e-8_dp,'OLS F p-value')
        call close(fit%ssr,expected_ols_ssr(j),1.0e-10_dp,'OLS SSR')
        call close(fit%scale,expected_ols_scale(j),1.0e-10_dp,'OLS scale')
        call close(fit%llf,expected_ols_llf(j),1.0e-10_dp,'OLS llf')
        call close(fit%aic,expected_ols_aic(j),1.0e-10_dp,'OLS AIC')
        call close(fit%bic,expected_ols_bic(j),1.0e-10_dp,'OLS BIC')
        if (j==1) then
            conf=fit%conf_int()
            call array_close(reshape(conf,[size(conf)]),reshape(expected_ols_ci,[6]),1.0e-8_dp,'OLS CI')
            pred=fit%predict(x(1:2,:))
            call close(pred(1),dot_product(design(1,:),fit%params),1.0e-10_dp,'predict')
        end if
    end do
    do j=1,6
        if (names(j)=='HAC') then
            fit=wls(y,x,w,add_intercept=.true.,cov_type=trim(names(j)),hac_lags=2)
        else
            fit=wls(y,x,w,add_intercept=.true.,cov_type=trim(names(j)))
        end if
        call ensure(fit%status==0,'WLS status '//trim(names(j)))
        call array_close(fit%params,expected_wls_params(:,j),1.0e-10_dp,'WLS params '//trim(names(j)))
        call array_close(fit%bse,expected_wls_bse(:,j),1.0e-8_dp,'WLS SE '//trim(names(j)))
        call array_close(fit%pvalues,expected_wls_pvalues(:,j),1.0e-8_dp,'WLS pvalues '//trim(names(j)))
        call array_close(fit%tvalues,expected_wls_tvalues(:,j),1.0e-8_dp,'WLS t/z '//trim(names(j)))
        call close(fit%rsquared,expected_wls_rsquared(j),1.0e-10_dp,'WLS R2')
        call close(fit%rsquared_adj,expected_wls_rsquared_adj(j),1.0e-10_dp,'WLS adj R2')
        call close(fit%fvalue,expected_wls_fvalue(j),1.0e-8_dp,'WLS F')
        call close(fit%f_pvalue,expected_wls_f_pvalue(j),1.0e-8_dp,'WLS F p-value')
        call close(fit%ssr,expected_wls_ssr(j),1.0e-10_dp,'WLS SSR')
        call close(fit%scale,expected_wls_scale(j),1.0e-10_dp,'WLS scale')
        call close(fit%llf,expected_wls_llf(j),1.0e-10_dp,'WLS llf')
        call close(fit%aic,expected_wls_aic(j),1.0e-10_dp,'WLS AIC')
        call close(fit%bic,expected_wls_bic(j),1.0e-10_dp,'WLS BIC')
        if (j==1) then
            conf=fit%conf_int()
            call array_close(reshape(conf,[size(conf)]),reshape(expected_wls_ci,[6]),1.0e-8_dp,'WLS CI')
        end if
    end do
    fit=wls(y,x,-w,add_intercept=.true.)
    call ensure(fit%status/=0,'invalid weights status')
    fit=ols(y,design)
    call ensure(fit%status==0 .and. fit%k_constant==1,'explicit intercept recognized')
    fit=ols(y,x)
    call ensure(fit%status==0 .and. fit%k_constant==0,'no intercept by default')
    print '(a)', 'test_regression: PASS'
contains
    subroutine close(a,b,tol,label)
        real(dp), intent(in) :: a,b,tol
        character(len=*), intent(in) :: label
        if (.not. ieee_is_finite(a)) then
            print *,trim(label),' non-finite value:',a
            error stop 'nonfinite'
        end if
        if (abs(a-b)>tol*(1.0_dp+abs(b))) then
            print *,trim(label),' actual:',a,' expected:',b
            error stop 'mismatch'
        end if
    end subroutine close
    subroutine array_close(a,b,tol,label)
        real(dp), intent(in) :: a(:),b(:),tol
        character(len=*), intent(in) :: label
        integer :: z
        if (size(a)/=size(b)) error stop 'different array sizes'
        do z=1,size(a)
            call close(a(z),b(z),tol,label)
        end do
    end subroutine array_close
    subroutine ensure(valid,label)
        logical, intent(in) :: valid
        character(len=*), intent(in) :: label
        if (.not. valid) then
            print *,trim(label)
            error stop 'assertion failed'
        end if
    end subroutine ensure
end program test_regression
