program test_glm_influence
    use, intrinsic :: iso_fortran_env, only : dp => real64, error_unit, output_unit
    use statsmodels, only : glm_influence, glm_influence_results
    implicit none
    integer :: unit, ios, ncase, c, n, k, family_code, obs_code, has_offset, has_exposure, i
    integer :: count_checked
    real(dp) :: scale, power, max_scaled_error
    real(dp) :: small_x(6,2), small_y(6), small_exposure(6), small_params(2)
    real(dp), allocatable :: y(:), b(:), offset(:), exposure(:), x(:,:), yhat(:), w(:), h(:), student(:)
    real(dp), allocatable :: cook(:), cookp(:), dp_ref(:,:), dfbeta_ref(:,:), lin(:), lin_scaled(:)
    real(dp), allocatable :: fitted(:), fitted_scaled(:), bse(:), cov(:,:)
    logical :: observed
    character(len=32) :: metric
    character(len=24) :: family
    character(len=512) :: filename
    type(glm_influence_results) :: got, bad

    filename='test/fixtures/glm_influence_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),action='read',status='old',iostat=ios)
    if (ios/=0) then
        write(error_unit,*) 'Cannot open GLM influence fixture: ', trim(filename)
        error stop 1
    end if
    read(unit,*) ncase
    max_scaled_error=0.0_dp
    count_checked=0
    do c=1,ncase
        read(unit,*) n,k,family_code,obs_code,scale,power,has_offset,has_exposure
        select case(family_code)
        case(1)
            family='gaussian'
        case(2)
            family='binomial'
        case(3)
            family='poisson'
        case(4)
            family='gamma'
        case(5)
            family='inverse_gaussian'
        case(6)
            family='tweedie'
        case default
            error stop 'Invalid family code'
        end select
        observed=obs_code==1
        allocate(y(n),b(k),offset(n),exposure(n),x(n,k),yhat(n),w(n),h(n),student(n), &
            cook(n),cookp(n),dp_ref(n,k),dfbeta_ref(n,k),lin(n),lin_scaled(n), &
            fitted(n),fitted_scaled(n),bse(k),cov(k,k))
        read(unit,*) y
        read(unit,*) b
        read(unit,*) offset
        read(unit,*) exposure
        do i=1,n
            read(unit,*) x(i,:)
        end do
        read(unit,*) yhat
        read(unit,*) w
        read(unit,*) h
        read(unit,*) student
        read(unit,*) cook
        read(unit,*) cookp
        do i=1,n
            read(unit,*) dp_ref(i,:)
        end do
        do i=1,n
            read(unit,*) dfbeta_ref(i,:)
        end do
        read(unit,*) lin
        read(unit,*) lin_scaled
        read(unit,*) fitted
        read(unit,*) fitted_scaled
        read(unit,*) bse
        do i=1,k
            read(unit,*) cov(i,:)
        end do
        if (has_exposure==1) then
            if (mod(c,2)==0) then
                got=glm_influence(y,x,b,family,scale=scale,observed=observed,offset=offset, &
                    exposure=exposure,variance_power=power,cov_params=cov)
            else
                got=glm_influence(y,x,b,family,scale=scale,observed=observed,offset=offset, &
                    exposure=exposure,variance_power=power)
            end if
        else
            if (mod(c,2)==0) then
                got=glm_influence(y,x,b,family,scale=scale,observed=observed,offset=offset, &
                    variance_power=power,cov_params=cov)
            else
                got=glm_influence(y,x,b,family,scale=scale,observed=observed,offset=offset, &
                    variance_power=power)
            end if
        end if
        if (got%status/=0) then
            write(error_unit,'(a,i0,2a)') 'GLM influence case ',c,': ',trim(got%message)
            error stop 2
        end if
        metric='fitted_mean'
        call compare(got%fitted_mean,yhat)
        metric='weights'
        call compare(got%weights,w)
        metric='hat_matrix_diag'
        call compare(got%hat_matrix_diag,h)
        metric='resid_studentized'
        call compare(got%resid_studentized,student)
        metric='cooks_distance'
        call compare(got%cooks_distance,cook)
        metric='cooks_pvalue'
        call compare(got%cooks_pvalue,cookp)
        call compare(reshape(got%d_params,[n*k]),reshape(dp_ref,[n*k]))
        call compare(reshape(got%dfbetas,[n*k]),reshape(dfbeta_ref,[n*k]))
        metric='d_linpred'
        call compare(got%d_linpred,lin)
        metric='d_linpred_scaled'
        call compare(got%d_linpred_scaled,lin_scaled)
        metric='d_fittedvalues'
        call compare(got%d_fittedvalues,fitted)
        metric='d_fittedvalues_scaled'
        call compare(got%d_fittedvalues_scaled,fitted_scaled)
        metric='bse'
        call compare(got%bse,bse)
        call compare(reshape(got%cov_params,[k*k]),reshape(cov,[k*k]))
        deallocate(y,b,offset,exposure,x,yhat,w,h,student,cook,cookp,dp_ref,dfbeta_ref, &
            lin,lin_scaled,fitted,fitted_scaled,bse,cov)
    end do
    close(unit)
    ! Bad dimensions, family, dispersion, exposures, rank and curvature.
    bad=glm_influence([1.0_dp,2.0_dp],reshape([1.0_dp,1.0_dp],[2,1]), &
        [0.0_dp],'poisson')
    if (bad%status==0) error stop 'Expected invalid shape status'
    small_x(:,1)=1.0_dp
    small_x(:,2)=[-0.7_dp,-0.3_dp,0.0_dp,0.25_dp,0.5_dp,0.8_dp]
    small_y=[0.2_dp,0.4_dp,0.1_dp,1.3_dp,0.5_dp,0.7_dp]
    small_params=[0.0_dp,0.0_dp]
    bad=glm_influence(small_y,small_x,small_params,'unknown')
    if (bad%status==0) error stop 'Expected invalid family status'
    bad=glm_influence(small_y,small_x,small_params,'poisson',scale=-1.0_dp)
    if (bad%status==0) error stop 'Expected invalid dispersion status'
    small_exposure=1.0_dp
    small_exposure(3)=-1.0_dp
    bad=glm_influence(small_y,small_x,small_params,'poisson',exposure=small_exposure)
    if (bad%status==0) error stop 'Expected invalid exposure status'
    small_x(:,2)=1.0_dp
    bad=glm_influence(small_y,small_x,small_params,'poisson')
    if (bad%status==0) error stop 'Expected singular information status'
    small_x(:,2)=[-0.7_dp,-0.3_dp,0.0_dp,0.25_dp,0.5_dp,0.8_dp]
    small_y=0.1_dp
    bad=glm_influence(small_y,small_x,small_params,'inverse_gaussian',observed=.true.)
    if (bad%status==0) error stop 'Expected nonpositive observed curvature status'
    bad=glm_influence(small_y,small_x,small_params,'inverse_gaussian',observed=.false.)
    if (bad%status/=0) error stop 'Expected positive expected information status'
    write(output_unit,'(a,i0,a,i0,a,es12.4)') 'PASS GLM influence: ',ncase,' cases, ', &
        count_checked,' numerical comparisons, maximum scaled error ',max_scaled_error
contains
    subroutine compare(actual,reference)
        real(dp), intent(in) :: actual(:)    !! Fortran-computed values
        real(dp), intent(in) :: reference(:) !! Python statsmodels reference
        real(dp) :: error
        integer :: j
        if (size(actual)/=size(reference)) error stop 'Bad array shape'
        do j=1,size(actual)
            error=abs(actual(j)-reference(j))/(1.0_dp+abs(reference(j)))
            if (.not.(error<=3.0e-7_dp)) then
                write(error_unit,'(a,a,i0,a,i0,a,i0,3es20.10)') trim(metric),' mismatch case ',c, &
                    ' family ',family_code,' array index ',j,actual(j),reference(j),error
                error stop 3
            end if
            max_scaled_error=max(max_scaled_error,error)
            count_checked=count_checked+1
        end do
    end subroutine compare
end program test_glm_influence
