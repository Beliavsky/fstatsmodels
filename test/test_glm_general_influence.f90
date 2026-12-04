program test_glm_general_influence
    use statsmodels, only: glm_influence, glm_influence_results, glm_results, glm_power_results, &
        glm_negative_binomial_results, glm_binomial, glm_poisson, glm_gaussian, glm_gamma, &
        glm_inverse_gaussian, glm_tweedie, glm_negative_binomial
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    implicit none
    type(glm_influence_results) :: got, from_fit, zero_obs
    type(glm_results) :: g
    type(glm_power_results) :: p
    type(glm_negative_binomial_results) :: nb
    real(dp), allocatable :: y(:), b(:), off(:), fw(:), vw(:), nt(:), x(:,:), vec(:), mat(:,:), &
        cov(:,:), bse(:), groups(:,:)
    real(dp) :: scale, power, lp, alpha, df, maxerr, fiterr
    integer :: u, nc, c, mode, obs, n, k, i, checked, fitted, stat
    character(len=24) :: fam, link
    character(len=40) :: metric
    character(len=12) :: cov_type
    logical :: observed
    open(newunit=u,file='test/fixtures/glm_general_influence_reference.dat',status='old')
    read(u,*) nc
    checked=0; fitted=0; maxerr=0.0_dp; fiterr=0.0_dp
    do c=1,nc
        read(u,*) fam,link,mode,obs,n,k,scale,power,lp,alpha,df
        observed=obs==1
        cov_type="nonrobust"
        if (mode==1) cov_type="HC0"
        allocate(y(n),b(k),off(n),fw(n),vw(n),nt(n),x(n,k),vec(n),mat(n,k),cov(k,k),bse(k),groups(n,2))
        read(u,*) y
        read(u,*) b
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
        read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,k
            read(u,*) cov(i,:)
        end do
        if (fam=='binomial') then
            got=glm_influence(y,x,b,fam,scale=scale,observed=observed,offset=off,link=link, &
                freq_weights=fw,var_weights=vw,n_trials=nt,cov_params=cov)
        else
            got=glm_influence(y,x,b,fam,scale=scale,observed=observed,offset=off,link=link, &
                variance_power=power,link_power=lp,nb_alpha=alpha,freq_weights=fw,var_weights=vw,cov_params=cov)
        end if
        if (got%status/=0) then
            print *,c,trim(fam),' ',trim(link),' ',trim(got%message)
            error stop 'standalone influence failure'
        end if
        metric='df_resid'; call compare([got%df_resid],[df])
        read(u,*) vec; metric='fitted'; call compare(got%fitted_mean,vec)
        read(u,*) vec; metric='weights'; call compare(got%weights,vec)
        read(u,*) vec; metric='hat'; call compare(got%hat_matrix_diag,vec)
        read(u,*) vec; metric='student'; call compare(got%resid_studentized,vec)
        read(u,*) vec; metric='cook'; call compare(got%cooks_distance,vec)
        read(u,*) vec; metric='cook p'; call compare(got%cooks_pvalue,vec)
        do i=1,n
            read(u,*) mat(i,:)
        end do
        metric='d_params'; call compare(reshape(got%d_params,[n*k]),reshape(mat,[n*k]))
        do i=1,n
            read(u,*) mat(i,:)
        end do
        metric='dfbetas'; call compare(reshape(got%dfbetas,[n*k]),reshape(mat,[n*k]))
        do i=1,n
            read(u,*) mat(i,:)
        end do
        metric='params_one'; call compare(reshape(got%params_one,[n*k]),reshape(mat,[n*k]))
        read(u,*) vec; metric='d_linpred'; call compare(got%d_linpred,vec)
        read(u,*) vec; metric='d_linpred_scaled'; call compare(got%d_linpred_scaled,vec)
        read(u,*) vec; metric='d_fittedvalues'; call compare(got%d_fittedvalues,vec)
        read(u,*) vec; metric='d_fittedvalues_scaled'; call compare(got%d_fittedvalues_scaled,vec)
        read(u,*) bse; metric='bse'; call compare(got%bse,bse)
        metric='cov'; call compare(reshape(got%cov_params,[k*k]),reshape(cov,[k*k]))
        ! Compare the ordinary result method using the same reference start.
        select case(fam)
        case('binomial')
            if (mode==0) then
                g=glm_binomial(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            else
                groups(:,1)=anint(y*nt); groups(:,2)=nt-groups(:,1)
                g=glm_binomial(groups,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            end if
            from_fit=g%get_influence(observed); stat=g%status
        case('poisson')
            g=glm_poisson(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            from_fit=g%get_influence(observed); stat=g%status
        case('gaussian')
            p=glm_gaussian(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            from_fit=p%get_influence(observed); stat=p%status
        case('gamma')
            p=glm_gamma(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            from_fit=p%get_influence(observed); stat=p%status
        case('inverse_gaussian')
            p=glm_inverse_gaussian(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            from_fit=p%get_influence(observed); stat=p%status
        case('tweedie')
            if (link=='power') then
                p=glm_tweedie(y,x,power,link=link,link_power=lp,offset=off,freq_weights=fw,var_weights=vw,start_params=b, &
                    cov_type=cov_type)
            else
                p=glm_tweedie(y,x,power,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            end if
            from_fit=p%get_influence(observed); stat=p%status
        case('negative_binomial')
            if (link=='power') then
                nb=glm_negative_binomial(y,x,alpha=alpha,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            else
                nb=glm_negative_binomial(y,x,alpha=alpha,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=b,cov_type=cov_type)
            end if
            from_fit=nb%get_influence(observed); stat=nb%status
        end select
        if (stat/=0.or.from_fit%status/=0) then
            print *,c,trim(fam),' ',trim(link),stat,' ',trim(from_fit%message)
            error stop 'fitted influence failure'
        end if
        metric='fit hat'; call compare_fit(from_fit%hat_matrix_diag,got%hat_matrix_diag)
        metric='fit student'; call compare_fit(from_fit%resid_studentized,got%resid_studentized)
        metric='fit cook'; call compare_fit(from_fit%cooks_distance,got%cooks_distance)
        metric='fit d_params'; call compare_fit(reshape(from_fit%d_params,[n*k]),reshape(got%d_params,[n*k]))
        metric='fit dfbetas'; call compare_fit(reshape(from_fit%dfbetas,[n*k]),reshape(got%dfbetas,[n*k]))
        metric='fit d_fitted'; call compare_fit(from_fit%d_fittedvalues_scaled,got%d_fittedvalues_scaled)
        fitted=fitted+1
        if (mode==2) then
            ! The upstream observed Hessian divides by zero on zero-frequency rows.
            ! In the continuous-weight limit the leverage and deletion change are zero.
            if (fam=='binomial') then
                zero_obs=glm_influence(y,x,b,fam,scale=scale,offset=off,link=link, &
                    freq_weights=fw,var_weights=vw,n_trials=nt)
            else
                zero_obs=glm_influence(y,x,b,fam,scale=scale,offset=off,link=link, &
                    variance_power=power,link_power=lp,nb_alpha=alpha,freq_weights=fw,var_weights=vw)
            end if
            if (zero_obs%status/=0) error stop 'zero frequency observed influence'
            if (any(pack(abs(zero_obs%hat_matrix_diag),fw==0.0_dp)>1.0e-13_dp)) error stop 'zero leverage'
            if (any(pack(abs(zero_obs%cooks_distance),fw==0.0_dp)>1.0e-13_dp)) error stop 'zero Cook distance'
        end if
        deallocate(y,b,off,fw,vw,nt,x,vec,mat,cov,bse,groups)
    end do
    close(u)
    print '(a,i0,a,i0,a,i0,a,es12.4,a,es12.4)', 'PASS generalized GLM influence: ',nc, &
        ' standalone, ',fitted,' fitted cases, ',checked,' numerical comparisons; max errors ',maxerr,', ',fiterr
contains
    subroutine compare(a,b)
        real(dp), intent(in) :: a(:),b(:)
        real(dp) :: e
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (.not.(e<5.0e-8_dp)) then
            print *,c,trim(fam),' ',trim(link),' ',trim(metric),e
            error stop 'reference mismatch'
        end if
        maxerr=max(maxerr,e); checked=checked+size(a)
    end subroutine
    subroutine compare_fit(a,b)
        real(dp), intent(in) :: a(:),b(:)
        real(dp) :: e
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (.not.(e<2.0e-5_dp)) then
            print *,c,trim(fam),' ',trim(link),' ',trim(metric),e
            error stop 'fitted reference mismatch'
        end if
        fiterr=max(fiterr,e); checked=checked+size(a)
    end subroutine
end program
