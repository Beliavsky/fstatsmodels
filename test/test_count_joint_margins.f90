! SPDX-License-Identifier: MIT
! Frozen independent NumPy/SciPy v0.43 joint marginal-effect references.
! See tools/reference_joint_margins.py for their construction and formulas.
program test_count_joint_margins
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_results,hurdle_results,count_marginal_effects
    implicit none
    integer, parameter :: dp=real64, n=4, k=3, s=2
    real(dp), parameter :: step=1.0e-6_dp
    real(dp) :: x(n,k),z(n,k),offset(n),exposure(n)
    real(dp) :: xplus(n,k),xminus(n,k),zplus(n,k),zminus(n,k)
    real(dp), allocatable :: pplus(:),pminus(:)
    type(zero_inflated_results) :: zi
    type(hurdle_results) :: h
    type(count_marginal_effects) :: eff,alt,partial,eff90
    integer :: model_id,j,count_idx,gate_idx

    x(:,1)=1.0_dp
    x(:,2)=[0.2_dp,-0.4_dp,0.7_dp,0.0_dp]
    x(:,3)=[-0.3_dp,0.6_dp,0.1_dp,-0.5_dp]
    z(:,1)=x(:,1)
    z(:,2)=x(:,3)
    z(:,3)=x(:,2)
    offset=[0.1_dp,-0.2_dp,0.05_dp,0.3_dp]
    exposure=[1.2_dp,0.8_dp,1.05_dp,1.3_dp]
    do model_id=1,6
        select case (model_id)
        case (1,2)
            zi%n_exog=k
            zi%n_infl=k
            zi%default_inflation=.false.
            zi%status=0
            if (model_id==1) then
                zi%model='zip'
                zi%alpha=0.0_dp
                zi%params=[-0.8_dp,-0.45_dp,0.65_dp,0.4_dp,0.55_dp,-0.35_dp]
            else
                zi%model='zinb2'
                zi%alpha=0.65_dp
                zi%params=[-0.8_dp,-0.45_dp,0.65_dp,0.4_dp,0.55_dp,-0.35_dp,0.65_dp]
            end if
            call make_cov(size(zi%params),zi%cov_params)
            partial=zi%marginal_effects(x,new_exog_infl=z,offset=offset,exposure=exposure)
            eff=zi%joint_marginal_effects(x,new_exog_infl=z,count_columns=[2,3], &
                gate_columns=[3,2],offset=offset,exposure=exposure)
            alt=zi%marginal_effects(x,new_exog_infl=z,offset=offset,exposure=exposure, &
                joint_count_columns=[2,3],joint_gate_columns=[3,2])
            eff90=zi%joint_marginal_effects(x,new_exog_infl=z,count_columns=[2,3], &
                gate_columns=[3,2],offset=offset,exposure=exposure,confidence_level=0.90_dp)
        case (3:6)
            h%n_exog=k
            h%n_zero=k
            h%default_zero_design=.false.
            h%status=0
            h%alpha=0.0_dp
            h%alpha_zero=0.0_dp
            h%zero_dist='poisson'
            h%model='hpoisson'
            if (model_id==4 .or. model_id==6) then
                h%model='hnb2'
                h%alpha=0.65_dp
            end if
            if (model_id>=5) then
                h%zero_dist='negbin'
                h%alpha_zero=0.9_dp
            end if
            h%params=[-0.8_dp,-0.45_dp,0.65_dp]
            if (h%zero_dist=='negbin') h%params=[h%params,h%alpha_zero]
            h%params=[h%params,0.4_dp,0.55_dp,-0.35_dp]
            if (h%model=='hnb2') h%params=[h%params,h%alpha]
            call make_cov(size(h%params),h%cov_params)
            partial=h%marginal_effects(x,new_exog_zero=z,offset=offset,exposure=exposure)
            eff=h%joint_marginal_effects(x,new_exog_zero=z,count_columns=[2,3], &
                gate_columns=[3,2],offset=offset,exposure=exposure)
            alt=h%marginal_effects(x,new_exog_zero=z,offset=offset,exposure=exposure, &
                joint_count_columns=[2,3],joint_gate_columns=[3,2])
            eff90=h%joint_marginal_effects(x,new_exog_zero=z,count_columns=[2,3], &
                gate_columns=[3,2],offset=offset,exposure=exposure,confidence_level=0.90_dp)
        end select
        if (allocated(partial%ame_joint)) error stop 'Unrequested joint effects must be unallocated'
        if (.not. allocated(eff%ame_joint)) error stop 'Joint effects not allocated'
        if (any(eff%joint_count_columns/=[2,3]) .or. any(eff%joint_gate_columns/=[3,2])) &
            error stop 'Shared-variable mapping was not preserved'
        call check('wrapper and optional API',eff%ame_joint,alt%ame_joint,1.0e-14_dp)
        call check('mapped count contributions',eff%dmean_dx_joint_count(:,1), &
            eff%dmean_dx_count(:,2),1.0e-14_dp)
        call check('mapped gate contributions',eff%dmean_dx_joint_gate(:,2), &
            eff%dmean_dx_gate(:,2),1.0e-14_dp)
        call check('AMEs from pointwise joint effects',eff%ame_joint, &
            sum(eff%dmean_dx_joint,dim=1)/real(n,dp),1.0e-14_dp)
        if (.not. all(ieee_is_finite(eff%ame_se_joint))) error stop 'Nonfinite joint AME SE'
        if (any(eff%ame_se_joint<=0.0_dp)) error stop 'Nonpositive joint AME SE'
        if (any(eff%ame_ci_lower_joint>=eff%ame_ci_upper_joint)) error stop 'Invalid joint AME CI'
        if (any(eff90%ame_ci_lower_joint<eff%ame_ci_lower_joint) .or. &
            any(eff90%ame_ci_upper_joint>eff%ame_ci_upper_joint)) &
            error stop 'Joint 90% interval wider than 95% interval'
        do j=1,s
            count_idx=eff%joint_count_columns(j)
            gate_idx=eff%joint_gate_columns(j)
            xplus=x
            xminus=x
            zplus=z
            zminus=z
            xplus(:,count_idx)=xplus(:,count_idx)+step
            xminus(:,count_idx)=xminus(:,count_idx)-step
            zplus(:,gate_idx)=zplus(:,gate_idx)+step
            zminus(:,gate_idx)=zminus(:,gate_idx)-step
            if (model_id<=2) then
                pplus=zi%predict(xplus,new_exog_infl=zplus,offset=offset,exposure=exposure)
                pminus=zi%predict(xminus,new_exog_infl=zminus,offset=offset,exposure=exposure)
            else
                pplus=h%predict(xplus,new_exog_zero=zplus,offset=offset,exposure=exposure)
                pminus=h%predict(xminus,new_exog_zero=zminus,offset=offset,exposure=exposure)
            end if
            call check('simultaneous finite difference of predicted E[Y]', &
                (pplus-pminus)/(2.0_dp*step),eff%dmean_dx_joint(:,j),4.0e-7_dp)
        end do
        select case (model_id)
        case (1)
            call frozen(eff,[0.47944737932753_dp,-0.28432523243333_dp], &
                [0.15116402591803_dp,0.1483669035903_dp], &
                [0.42970050641569_dp,-0.25564894854498_dp], &
                [0.1304019849515_dp,0.12695584060593_dp])
            if (abs(eff%ame_se_joint(1)- &
                sqrt(eff%ame_se_count(2)**2+eff%ame_se_gate(3)**2))<1.0e-4_dp) &
                error stop 'ZIP cross-component covariance was dropped'
        case (2)
            call frozen(eff,[0.47944737932753_dp,-0.28432523243333_dp], &
                [0.15427529401599_dp,0.15041441936563_dp], &
                [0.42970050641569_dp,-0.25564894854498_dp], &
                [0.13338604492565_dp,0.12867403760621_dp])
        case (3)
            call frozen(eff,[1.2363584967908_dp,-0.82163761857885_dp], &
                [0.19998604149181_dp,0.18968123269192_dp], &
                [1.07462172112748_dp,-0.71359073712713_dp], &
                [0.17357928738976_dp,0.16088691148651_dp])
        case (4)
            call frozen(eff,[1.41900017730899_dp,-0.94441905864849_dp], &
                [0.21660578949963_dp,0.21120301331548_dp], &
                [1.21906768622763_dp,-0.81082597262901_dp], &
                [0.18585067237414_dp,0.17644796454983_dp])
        case (5)
            call frozen(eff,[0.94786900738559_dp,-0.62794723468796_dp], &
                [0.13282134368939_dp,0.13153438737244_dp], &
                [0.82629400577433_dp,-0.5471639496076_dp], &
                [0.11627053484648_dp,0.11204858898573_dp])
        case (6)
            call frozen(eff,[1.085031289277_dp,-0.71988714184643_dp], &
                [0.14654424797604_dp,0.14580236557142_dp], &
                [0.93527808770584_dp,-0.62032114539136_dp], &
                [0.12679898651926_dp,0.12239393508447_dp])
        end select
    end do
    print *, 'Joint count/gate marginal effects and full-covariance inference: OK (six families)'
contains
    subroutine make_cov(m,cov)
        integer, intent(in) :: m          !! parameter count
        real(dp), allocatable, intent(out) :: cov(:,:) !! strictly positive definite covariance
        real(dp) :: a(m,m)
        integer :: i,j
        do i=1,m
            do j=1,m
                a(i,j)=0.015_dp*sin(real(i*(j+1),dp))
            end do
            a(i,i)=a(i,i)+0.09_dp
        end do
        cov=matmul(transpose(a),a)
    end subroutine make_cov
    subroutine frozen(eff,row_effect,row_se,ame,ame_se)
        type(count_marginal_effects), intent(in) :: eff !! Fortran joint effect object
        real(dp), intent(in) :: row_effect(:)      !! independently computed row-1 effects
        real(dp), intent(in) :: row_se(:)          !! independently computed row-1 SEs
        real(dp), intent(in) :: ame(:)             !! independently computed mean total effects
        real(dp), intent(in) :: ame_se(:)          !! independently computed delta-method AME SE
        call check('Python reference pointwise joint effect',eff%dmean_dx_joint(1,:),row_effect,2.0e-9_dp)
        call check('Python reference pointwise joint SE',eff%se_dmean_dx_joint(1,:),row_se,2.0e-7_dp)
        call check('Python reference joint AME',eff%ame_joint,ame,2.0e-9_dp)
        call check('Python reference joint AME SE',eff%ame_se_joint,ame_se,2.0e-7_dp)
    end subroutine frozen
    subroutine check(label,actual,expected,tol)
        character(len=*), intent(in) :: label !! test name
        real(dp), intent(in) :: actual(:)   !! computed vector
        real(dp), intent(in) :: expected(:) !! independent reference
        real(dp), intent(in) :: tol         !! absolute tolerance
        if (size(actual)/=size(expected)) error stop 'Joint reference shape mismatch'
        if (.not. all(ieee_is_finite(actual))) error stop 'Nonfinite joint effect'
        if (maxval(abs(actual-expected))>tol) then
            print *, trim(label),' actual=',actual,' reference=',expected
            error stop 'Joint marginal effect reference mismatch'
        end if
    end subroutine check
end program test_count_joint_margins
