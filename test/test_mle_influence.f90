program test_mle_influence
    use, intrinsic :: iso_fortran_env, only : dp => real64, error_unit
    use statsmodels, only : mle_influence, mle_influence_results
    implicit none
    integer :: un, ios, ncase, c, n, k, override, i, checked
    character(len=500) :: path
    real(dp) :: errmax
    real(dp), allocatable :: params(:), info(:,:), cov(:,:), bse(:), scores(:,:), &
        dm(:,:), ds(:,:), resid(:), p_se(:), lev(:), dp_ref(:,:), dfb_ref(:,:), &
        one_ref(:,:), cook(:), cookp(:), joint(:), component(:,:), student(:), &
        fitted(:), fitted_scaled(:)
    type(mle_influence_results) :: got,bad
    path='test/fixtures/mle_influence_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=un,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open MLEInfluence fixture'
    read(un,*) ncase
    checked=0
    errmax=0.0_dp
    do c=1,ncase
        read(un,*) n,k,override
        allocate(params(k),info(k,k),cov(k,k),bse(k),scores(n,k),dm(n,k),ds(n,k), &
            resid(n),p_se(n),lev(n),dp_ref(n,k),dfb_ref(n,k),one_ref(n,k), &
            cook(n),cookp(n),joint(n),component(n,k),student(n),fitted(n),fitted_scaled(n))
        read(un,*) params
        do i=1,k
            read(un,*) info(i,:)
        end do
        do i=1,k
            read(un,*) cov(i,:)
        end do
        read(un,*) bse
        do i=1,n
            read(un,*) scores(i,:)
        end do
        do i=1,n
            read(un,*) dm(i,:)
        end do
        do i=1,n
            read(un,*) ds(i,:)
        end do
        read(un,*) resid
        read(un,*) p_se
        read(un,*) lev
        do i=1,n
            read(un,*) dp_ref(i,:)
        end do
        do i=1,n
            read(un,*) dfb_ref(i,:)
        end do
        do i=1,n
            read(un,*) one_ref(i,:)
        end do
        read(un,*) cook
        read(un,*) cookp
        read(un,*) joint
        do i=1,n
            read(un,*) component(i,:)
        end do
        read(un,*) student
        read(un,*) fitted
        read(un,*) fitted_scaled
        if (mod(c,2)==0) then
            got=mle_influence(scores,info,params,cov_params=cov,deriv_mean=dm, &
                deriv_score_endog=ds,resid=resid,prediction_se=p_se,bse=bse)
        else
            got=mle_influence(scores,info,params,cov_params=cov,leverage=lev, &
                deriv_mean=dm,resid=resid,prediction_se=p_se,bse=bse)
        end if
        if (got%status/=0) then
            write(error_unit,*) 'MLEInfluence case ',c,': ',trim(got%message)
            error stop 'New MLEInfluence reference case failed'
        end if
        call compare('leverage',got%hat_matrix_diag,lev)
        call compare_mat('d_params',got%d_params,dp_ref)
        call compare_mat('dfbetas',got%dfbetas,dfb_ref)
        call compare_mat('params_one',got%params_one,one_ref)
        call compare('Cook',got%cooks_distance,cook)
        call compare('Cook pvalue',got%cooks_pvalue,cookp)
        call compare('score joint',got%score_joint,joint)
        call compare_mat('score components',got%score_components,component)
        call compare('studentized',got%resid_studentized,student)
        call compare('d_fitted',got%d_fittedvalues,fitted)
        call compare('d_fitted_scaled',got%d_fittedvalues_scaled,fitted_scaled)
        if (c==1) then
            bad=mle_influence(scores,info(1:k-1,1:k-1),params)
            if (bad%status==0) error stop 'Information shape validation missing'
            bad=mle_influence(scores,0.0_dp*info,params)
            if (bad%status==0) error stop 'Information definiteness validation missing'
            bad=mle_influence(scores,info,params,leverage=[2.0_dp,lev(2:n)])
            if (bad%status==0) error stop 'Leverage validation missing'
            bad=mle_influence(scores,info,params,cov_params=0.0_dp*cov)
            if (bad%status==0) error stop 'Covariance definiteness validation missing'
            bad=mle_influence(scores,info,params,resid=resid)
            if (bad%status==0) error stop 'Residual leverage requirement missing'
            bad=mle_influence(scores,info,params)
            if (bad%status/=0 .or. allocated(bad%hat_matrix_diag)) &
                error stop 'Unknown leverage mode failed'
            if (maxval(abs(bad%score_joint-joint))>1.0e-10_dp) &
                error stop 'Unknown leverage score residual differs'
        end if
        deallocate(params,info,cov,bse,scores,dm,ds,resid,p_se,lev,dp_ref,dfb_ref, &
            one_ref,cook,cookp,joint,component,student,fitted,fitted_scaled)
    end do
    close(un)
    print '(a,i0,a,i0,a,es14.6)', 'MLEInfluence checks passed: ',ncase,' datasets, ',checked, &
        ' comparisons; maximum scaled error ',errmax
contains
    subroutine compare(tag,actual,expected)
        character(len=*), intent(in) :: tag
        real(dp), intent(in) :: actual(:),expected(:)
        real(dp) :: err
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        if (err>2.0e-8_dp) then
            write(error_unit,*) 'Mismatch in ',tag,' dataset ',c,' scaled err=',err
            error stop 'Python MLEInfluence mismatch'
        end if
        errmax=max(errmax,err)
        checked=checked+size(actual)
    end subroutine compare
    subroutine compare_mat(tag,actual,expected)
        character(len=*), intent(in) :: tag
        real(dp), intent(in) :: actual(:,:),expected(:,:)
        real(dp) :: err
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        if (err>2.0e-8_dp) then
            write(error_unit,*) 'Mismatch in ',tag,' dataset ',c,' scaled err=',err
            error stop 'Python MLEInfluence mismatch'
        end if
        errmax=max(errmax,err)
        checked=checked+size(actual)
    end subroutine compare_mat
end program test_mle_influence
