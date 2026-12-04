! SPDX-License-Identifier: MIT
! Linear-contrast inference for GLMs, independent of the response family.
module statsmodels_glm_wald
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only: symmetric_eigen_jacobi, linalg_status_success
    use scifort_incomplete_beta, only: betainc
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_normal, only: normal_isf
    use scifort_student_t, only: t_sf, t_isf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: glm_contrast_results, glm_wald_results, glm_t_test, glm_wald_test
    type :: glm_contrast_results
        integer :: status=1
        character(len=160) :: message='Not tested'
        character(len=12) :: distribution=''
        real(dp) :: df_denom=-1.0_dp, alpha=0.05_dp
        real(dp), allocatable :: effect(:), sd(:), statistic(:), pvalue(:), conf_int(:,:)
        logical, allocatable :: defined(:)
    end type
    type :: glm_wald_results
        integer :: status=1, df_num=0, n_restrictions=0
        character(len=160) :: message='Not tested'
        character(len=12) :: distribution=''
        real(dp) :: statistic=0.0_dp, pvalue=0.0_dp, df_denom=-1.0_dp
    end type
    public :: glm_wald_term_results, glm_wald_term_row, glm_wald_constraint, glm_wald_test_terms
    type :: glm_wald_constraint
        character(:), allocatable :: name
        real(dp), allocatable :: r(:,:), q(:)
    end type
    type :: glm_wald_term_row
        character(:), allocatable :: name
        type(glm_wald_results) :: test
    end type
    type :: glm_wald_term_results
        integer :: status=1
        character(len=160) :: message='Not tested'
        character(len=12) :: distribution=''
        type(glm_wald_term_row), allocatable :: rows(:)
    end type
    type :: contrast_workspace
        real(dp), allocatable :: effect(:), diff(:), scale(:), cov(:,:), bound(:,:), diff_tol(:)
        logical :: valid=.false.
    end type
    interface glm_t_test
        module procedure t_test_vector, t_test_matrix
    end interface
contains
    function prepare(params,cov,r,q,basis) result(w)
        real(dp), intent(in) :: params(:),cov(:,:),r(:,:)
        real(dp), intent(in), optional :: q(:),basis(:,:)
        type(contrast_workspace) :: w
        real(dp), allocatable :: a(:,:),proj(:,:),target(:),sym(:,:)
        integer :: m,k,d,i
        m=size(r,1); k=size(params); d=k
        if(m<1.or.k<1.or.size(r,2)/=k) return
        if(present(basis)) then
            if(size(basis,1)/=k.or..not.all(ieee_is_finite(basis))) return
            d=size(basis,2)
        end if
        if(size(cov,1)/=d.or.size(cov,2)/=d) return
        if(.not.all(ieee_is_finite(params)).or..not.all(ieee_is_finite(cov)).or. &
            .not.all(ieee_is_finite(r))) return
        allocate(target(m),source=0.0_dp)
        if(present(q)) then
            if(size(q)/=m.or..not.all(ieee_is_finite(q))) return
            target=q
        end if
        ! Normalize each restriction before computing its variance. This avoids
        ! squaring its original scale and makes rank decisions unit-independent.
        w%scale=maxval(abs(r),dim=2)
        where(w%scale==0.0_dp) w%scale=1.0_dp
        a=r/spread(w%scale,2,k)
        target=target/w%scale
        w%effect=matmul(a,params); w%diff=w%effect-target
        w%diff_tol=128.0_dp*epsilon(1.0_dp)*(matmul(abs(a),abs(params))+abs(target))
        if(present(basis)) then
            proj=matmul(a,basis)
            where(abs(proj)<=32.0_dp*epsilon(1.0_dp)*matmul(abs(a),abs(basis))) proj=0.0_dp
        else
            proj=a
        end if
        sym=0.5_dp*cov+0.5_dp*transpose(cov)
        w%cov=matmul(proj,matmul(sym,transpose(proj)))
        w%cov=0.5_dp*w%cov+0.5_dp*transpose(w%cov)
        w%bound=matmul(abs(proj),matmul(abs(sym),transpose(abs(proj))))
        if(.not.all(ieee_is_finite(w%effect)).or..not.all(ieee_is_finite(w%diff)).or. &
            .not.all(ieee_is_finite(w%cov)).or..not.all(ieee_is_finite(w%bound)).or. &
            .not.all(ieee_is_finite(w%diff_tol))) return
        ! Near-zero variances arising solely from cancellation are deterministic.
        do i=1,m
            if(abs(w%cov(i,i))<=64.0_dp*epsilon(1.0_dp)*w%bound(i,i)) w%cov(i,i)=0.0_dp
        end do
        w%valid=.true.
    end function

    function t_test_vector(params,cov,r,q,use_t,df,alpha,basis) result(out)
        real(dp), intent(in) :: params(:),cov(:,:),r(:)
        real(dp), intent(in), optional :: q,df,alpha,basis(:,:)
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        real(dp) :: target(1)
        target=0.0_dp
        if(present(q)) target=q
        out=t_test_matrix(params,cov,reshape(r,[1,size(r)]),target,use_t,df,alpha,basis)
    end function

    function t_test_matrix(params,cov,r,q,use_t,df,alpha,basis) result(out)
        real(dp), intent(in) :: params(:),cov(:,:),r(:,:)
        real(dp), intent(in), optional :: q(:),df,alpha,basis(:,:)
        logical, intent(in), optional :: use_t
        type(glm_contrast_results) :: out
        type(contrast_workspace) :: w
        real(dp) :: crit,nan,sd,stat
        logical :: student
        integer :: m,i
        out%message='Invalid contrast, covariance, or reference distribution'
        student=.false.
        if(present(use_t)) student=use_t
        if(present(alpha)) out%alpha=alpha
        if(.not.ieee_is_finite(out%alpha)) return
        if(out%alpha<=0.0_dp.or.out%alpha>=1.0_dp.or.0.5_dp*out%alpha<=0.0_dp) return
        if(student) then
            if(.not.present(df)) return
            if(.not.ieee_is_finite(df).or.df<=0.0_dp) return
            out%df_denom=df; out%distribution='t'
            crit=t_isf(0.5_dp*out%alpha,df)
        else
            out%distribution='normal'; crit=normal_isf(0.5_dp*out%alpha)
        end if
        if(.not.ieee_is_finite(crit)) return
        w=prepare(params,cov,r,q,basis)
        if(.not.w%valid) return
        m=size(r,1); nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%effect=w%effect*w%scale
        if(.not.all(ieee_is_finite(out%effect))) return
        allocate(out%sd(m),out%statistic(m),out%pvalue(m),out%conf_int(m,2),source=nan)
        allocate(out%defined(m),source=.false.)
        do i=1,m
            if(w%cov(i,i)<0.0_dp) cycle
            sd=sqrt(w%cov(i,i)); out%sd(i)=sd*w%scale(i)
            if(.not.ieee_is_finite(out%sd(i))) cycle
            out%conf_int(i,:)=[out%effect(i)-crit*out%sd(i),out%effect(i)+crit*out%sd(i)]
            if(sd<=0.0_dp.or.out%sd(i)<=0.0_dp) cycle
            stat=w%diff(i)/sd
            out%statistic(i)=stat
            if(student) then
                out%pvalue(i)=2.0_dp*t_sf(abs(stat),df)
            else
                out%pvalue(i)=erfc(abs(stat)/sqrt(2.0_dp))
            end if
            out%defined(i)=ieee_is_finite(stat).and.ieee_is_finite(out%pvalue(i))
        end do
        out%status=0; out%message='OK'
        if(.not.all(out%defined)) out%message='OK; some contrasts have undefined inference'
    end function

    function glm_wald_test(params,cov,r,q,use_f,df,basis) result(out)
        real(dp), intent(in) :: params(:),cov(:,:),r(:,:)
        real(dp), intent(in), optional :: q(:),df,basis(:,:)
        logical, intent(in), optional :: use_f
        type(glm_wald_results) :: out
        type(contrast_workspace) :: w
        real(dp), allocatable :: c(:,:),e(:),v(:,:),sd(:),z(:),p(:)
        integer, allocatable :: ids(:)
        real(dp) :: tol,stat
        integer :: m,j,i,info,d
        logical :: ftest
        out%message='Invalid restriction, covariance, or reference degrees of freedom'
        ftest=.false.
        if(present(use_f)) ftest=use_f
        if(ftest) then
            if(.not.present(df)) return
            if(.not.ieee_is_finite(df).or.df<=0.0_dp) return
        end if
        w=prepare(params,cov,r,q,basis)
        if(.not.w%valid) return
        m=size(r,1); out%n_restrictions=m
        do i=1,m
            if(w%cov(i,i)<0.0_dp) then
                out%message='Restriction covariance has negative variance'; return
            else if(w%cov(i,i)==0.0_dp) then
                if(abs(w%diff(i))>w%diff_tol(i)) then
                    out%message='Nonzero discrepancy in a zero-variance restriction'; return
                end if
                if(any(abs(w%cov(i,:))>64.0_dp*epsilon(1.0_dp)*w%bound(i,:))) then
                    out%message='Restriction covariance is not positive semidefinite'; return
                end if
            end if
        end do
        ids=pack([(i,i=1,m)],[(w%cov(i,i)>0.0_dp,i=1,m)])
        d=size(ids)
        out%message='No stochastic restrictions to test'
        if(d==0) return
        allocate(c(d,d),e(d),v(d,d),sd(d),z(d))
        sd=[(sqrt(w%cov(ids(i),ids(i))),i=1,d)]
        z=w%diff(ids)/sd
        do j=1,d
            do i=1,d
                c(i,j)=w%cov(ids(i),ids(j))/sd(i)/sd(j)
            end do
        end do
        if(.not.all(ieee_is_finite(c)).or..not.all(ieee_is_finite(z))) return
        call symmetric_eigen_jacobi(c,e,v,info)
        if(info/=linalg_status_success) then
            out%message='Restriction covariance eigendecomposition failed'; return
        end if
        tol=1.0e-12_dp*max(1.0_dp,maxval(abs(e)))
        if(minval(e)<-tol) then
            out%message='Restriction covariance is not positive semidefinite'; return
        end if
        p=matmul(transpose(v),z)
        stat=0.0_dp
        do i=1,d
            if(e(i)>tol) then
                stat=stat+(p(i)/sqrt(e(i)))**2
                out%df_num=out%df_num+1
            else if(abs(p(i))>1.0e-8_dp*(1.0_dp+maxval(abs(z)))) then
                out%message='Discrepancy outside the estimable restriction space'; return
            end if
        end do
        if(out%df_num==0.or..not.ieee_is_finite(stat)) return
        if(ftest) then
            out%distribution='F'; out%df_denom=df
            out%statistic=stat/real(out%df_num,dp)
            out%pvalue=betainc(0.5_dp*df,0.5_dp*real(out%df_num,dp),1.0_dp/(1.0_dp+stat/df))
        else
            out%distribution='chi2'; out%statistic=stat
            out%pvalue=gammaincc(0.5_dp*real(out%df_num,dp),0.5_dp*stat)
        end if
        if(.not.ieee_is_finite(out%pvalue)) return
        out%status=0; out%message='OK'
    end function
    function glm_wald_test_terms(params,cov,term_names,skip_single,combine_terms,extra_constraints,use_f,df,basis) &
        result(out)
        real(dp), intent(in) :: params(:),cov(:,:)
        character(*), intent(in), optional :: term_names(:),combine_terms(:)
        logical, intent(in), optional :: skip_single,use_f
        type(glm_wald_constraint), intent(in), optional :: extra_constraints(:)
        real(dp), intent(in), optional :: df,basis(:,:)
        type(glm_wald_term_results) :: out
        character(:), allocatable :: labels(:)
        character(len=32) :: buf
        integer, allocatable :: group(:),first(:),counts(:)
        logical, allocatable :: mask(:)
        integer :: k,d,ng,i,j,nrow,ncomb,nextra,nchars,pos
        logical :: skip,ftest
        k=size(params); d=k
        out%message='Invalid coefficient or covariance dimensions'
        if(k<1) return
        if(present(basis)) then
            if(size(basis,1)/=k.or..not.all(ieee_is_finite(basis))) return
            d=size(basis,2)
        end if
        if(size(cov,1)/=d.or.size(cov,2)/=d) return
        if(.not.all(ieee_is_finite(params)).or..not.all(ieee_is_finite(cov))) return
        ftest=.false.; skip=.false.
        if(present(use_f)) ftest=use_f
        if(present(skip_single)) skip=skip_single
        if(ftest) then
            out%message='Invalid F reference degrees of freedom'
            if(.not.present(df)) return
            if(.not.ieee_is_finite(df).or.df<=0.0_dp) return
            out%distribution='F'
        else
            out%distribution='chi2'
        end if
        nchars=32
        if(present(term_names)) then
            out%message='One nonempty term name is required per coefficient'
            if(size(term_names)/=k) return
            if(any(len_trim(term_names)==0)) return
            nchars=max(1,len(term_names))
        end if
        allocate(character(len=nchars)::labels(k))
        do i=1,k
            if(present(term_names)) then
                labels(i)=trim(term_names(i))
            else
                write(buf,'(a,i0)') 'x',i
                labels(i)=trim(buf)
            end if
        end do
        allocate(group(k),first(k),counts(k),mask(k))
        counts=0; ng=0
        do i=1,k
            do j=1,ng
                if(labels(i)==labels(first(j))) exit
            end do
            if(j>ng) then
                ng=ng+1; first(ng)=i
            end if
            group(i)=j; counts(j)=counts(j)+1
        end do
        ncomb=0; nextra=0
        if(present(combine_terms)) then
            ncomb=size(combine_terms)
            do i=1,ncomb
                if(len_trim(combine_terms(i))==0) then
                    out%message='Empty combine_terms pattern'; return
                end if
                if(.not.any(index(labels,trim(combine_terms(i)))>0)) then
                    out%message='No term matches pattern: '//trim(combine_terms(i)); return
                end if
            end do
        end if
        if(present(extra_constraints)) then
            nextra=size(extra_constraints)
            out%message='Invalid named extra constraint'
            do i=1,nextra
                if(.not.allocated(extra_constraints(i)%name).or..not.allocated(extra_constraints(i)%r)) return
                if(len_trim(extra_constraints(i)%name)==0) return
                if(size(extra_constraints(i)%r,1)<1.or.size(extra_constraints(i)%r,2)/=k) return
                if(.not.all(ieee_is_finite(extra_constraints(i)%r))) return
                if(allocated(extra_constraints(i)%q)) then
                    if(size(extra_constraints(i)%q)/=size(extra_constraints(i)%r,1)) return
                    if(.not.all(ieee_is_finite(extra_constraints(i)%q))) return
                end if
            end do
        end if
        nrow=ng+ncomb+nextra
        if(skip) nrow=count(counts(:ng)>1)+ncomb+nextra
        allocate(out%rows(nrow)); pos=0
        do j=1,ng
            if(skip.and.counts(j)==1) cycle
            mask=group==j
            call add_selection(trim(labels(first(j))))
        end do
        do i=1,ncomb
            mask=index(labels,trim(combine_terms(i)))>0
            call add_selection(trim(combine_terms(i)))
        end do
        do i=1,nextra
            pos=pos+1
            out%rows(pos)%name=trim(extra_constraints(i)%name)
            if(allocated(extra_constraints(i)%q)) then
                out%rows(pos)%test=glm_wald_test(params,cov,extra_constraints(i)%r, &
                    q=extra_constraints(i)%q,use_f=ftest,df=df,basis=basis)
            else
                out%rows(pos)%test=glm_wald_test(params,cov,extra_constraints(i)%r,use_f=ftest,df=df,basis=basis)
            end if
        end do
        out%status=0; out%message='OK'
        do i=1,nrow
            if(out%rows(i)%test%status/=0) then
                out%rows(i)%test%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
                out%rows(i)%test%pvalue=ieee_value(0.0_dp,ieee_quiet_nan)
                out%message='OK; some term hypotheses have undefined inference'
            end if
        end do
    contains
        subroutine add_selection(name)
            character(*), intent(in) :: name
            real(dp), allocatable :: r(:,:)
            integer :: ii,jj
            allocate(r(count(mask),k),source=0.0_dp)
            jj=0
            do ii=1,k
                if(.not.mask(ii)) cycle
                jj=jj+1; r(jj,ii)=1.0_dp
            end do
            pos=pos+1; out%rows(pos)%name=name
            out%rows(pos)%test=glm_wald_test(params,cov,r,use_f=ftest,df=df,basis=basis)
        end subroutine
    end function glm_wald_test_terms
end module statsmodels_glm_wald
