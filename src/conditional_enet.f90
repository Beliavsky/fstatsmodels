! SPDX-License-Identifier: MIT
! Shared convex elastic-net solver for the grouped conditional likelihoods.
module statsmodels_conditional_enet
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    public :: conditional_enet_result, fit_conditional_enet

    type :: conditional_enet_result
        real(dp), allocatable :: params(:), penalized_params(:), alpha(:), cov_params(:,:)
        integer, allocatable :: selected(:)
        real(dp) :: llf=0.0_dp, penalized_llf=0.0_dp, penalty=0.0_dp, objective=0.0_dp
        real(dp) :: l1_wt=1.0_dp, kkt_inf_norm=huge(1.0_dp), score_norm=huge(1.0_dp)
        integer :: iterations=0, inner_sweeps=0, refit_iterations=0, status=1
        logical :: converged=.false., refitted=.false.
        character(len=160) :: message='Not estimated'
    end type conditional_enet_result

    abstract interface
        subroutine likelihood(beta,ll,score,info,ok)
            import dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: score(:)
            real(dp), intent(out) :: info(:,:)
            logical, intent(out) :: ok
        end subroutine likelihood
    end interface
contains
    function fit_conditional_enet(evaluate,d,nobs,alpha,l1_wt,alpha_vector,start_params, &
                                  refit,max_iter,max_cd_iter,tol,keep_l1_free) result(res)
        procedure(likelihood) :: evaluate
        integer, intent(in) :: d
        integer, intent(in) :: nobs
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_cd_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: keep_l1_free ! Retain zero coefficients without L1 penalty in refits
        type(conditional_enet_result) :: res
        real(dp) :: a(d),b(d),l1(d),l2(d),score(d),info(d,d),ll,err,tolerance,dn
        real(dp), allocatable :: inv(:,:)
        logical :: free(d),ok,do_refit
        integer :: maxit,maxcd,m,i,j,nsweep,istat

        if (d<1 .or. nobs<1) return
        a=0.0_dp
        b=0.0_dp
        if (present(alpha) .and. present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            return
        end if
        if (present(alpha)) a=alpha
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=d) then
                res%message='alpha_vector length mismatch'
                return
            end if
            a=alpha_vector
        end if
        if (present(start_params)) then
            if (size(start_params)/=d) then
                res%message='start_params length mismatch'
                return
            end if
            b=start_params
        end if
        if (present(l1_wt)) res%l1_wt=l1_wt
        maxit=100
        maxcd=3000
        tolerance=1.0e-9_dp
        do_refit=.false.
        if (present(max_iter)) maxit=max_iter
        if (present(max_cd_iter)) maxcd=max_cd_iter
        if (present(tol)) tolerance=tol
        if (present(refit)) do_refit=refit
        if (.not.all(ieee_is_finite(a)) .or. any(a<0.0_dp) .or. .not.all(ieee_is_finite(b)) .or. &
            .not.ieee_is_finite(res%l1_wt) .or. res%l1_wt<0.0_dp .or. res%l1_wt>1.0_dp .or. &
            .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. maxit<1 .or. maxcd<1) then
            res%message='Invalid elastic-net penalty, start, or iteration controls'
            return
        end if
        res%alpha=a
        l1=a*res%l1_wt
        l2=a*(1.0_dp-res%l1_wt)
        dn=real(nobs,dp)
        free=.true.
        call solve(b,l1,l2,free,ll,score,info,err,res%iterations,res%inner_sweeps,istat)
        res%status=istat
        if (istat==3) then
            res%message='Invalid likelihood or proximal line search failed'
            return
        end if
        res%params=b
        res%penalized_params=b
        free=abs(b)>0.0_dp
        if (present(keep_l1_free)) then
            if (keep_l1_free) free=free.or.l1==0.0_dp
        end if
        res%selected=pack([(i,i=1,d)],free)
        res%llf=ll
        res%penalized_llf=ll
        res%penalty=sum(l1*abs(b)+0.5_dp*l2*b*b)
        res%objective=-ll/dn+res%penalty
        res%kkt_inf_norm=err
        res%score_norm=maxval(abs(score))
        res%converged=istat==0
        res%message='Iteration limit reached; inspect kkt_inf_norm'
        if (istat/=0) return
        res%message='Converged'
        if (.not.do_refit) return
        ! Refit the selected coefficients, holding every other coefficient fixed at zero.
        free=.false.
        free(res%selected)=.true.
        l1=0.0_dp
        l2=0.0_dp
        call solve(b,l1,l2,free,ll,score,info,err,res%refit_iterations,nsweep,istat)
        if (istat/=0) then
            res%status=4
            res%message='Selected-model refit failed; retaining penalized fit'
            return
        end if
        m=size(res%selected)
        allocate(inv(m,m))
        ok=.true.
        if (m>0) call positive_inverse(info(res%selected,res%selected),inv,ok)
        if (.not.ok) then
            res%status=4
            res%message='Selected-model information singular; retaining penalized fit'
            return
        end if
        allocate(res%cov_params(d,d))
        res%cov_params=0.0_dp
        do j=1,m
            do i=1,m
                res%cov_params(res%selected(i),res%selected(j))=inv(i,j)
            end do
        end do
        res%params=b
        res%llf=ll
        res%score_norm=maxval(abs(score),mask=free)
        if (m==0) res%score_norm=0.0_dp
        res%refitted=.true.
    contains
        subroutine solve(b,l1,l2,free,ll,score,info,err,iterations,sweeps,status)
            real(dp), intent(inout) :: b(:)
            real(dp), intent(in) :: l1(:)
            real(dp), intent(in) :: l2(:)
            logical, intent(in) :: free(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: score(:)
            real(dp), intent(out) :: info(:,:)
            real(dp), intent(out) :: err
            integer, intent(out) :: iterations
            integer, intent(out) :: sweeps
            integer, intent(out) :: status
            real(dp) :: g(d),h(d,d),z(d),qg(d),direction(d),trial(d),ts(d),th(d,d)
            real(dp) :: obj,tobj,tll,scale,denom,v,newval,change,inner_tol,slope,tau,slack
            integer :: it,cd,j,ls
            logical :: ok,accepted
            status=3
            iterations=0
            sweeps=0
            err=huge(1.0_dp)
            where (.not.free) b=0.0_dp
            call evaluate(b,ll,score,info,ok)
            if (.not.ok) return
            obj=objective(ll,b,l1,l2,dn)
            if (.not.ieee_is_finite(obj)) return
            do it=1,maxit
                g=-score/dn+l2*b
                err=kkt(b,g,l1,free)
                if (err<=tolerance) exit
                h=0.5_dp*(info+transpose(info))/dn
                scale=max(1.0_dp,maxval(abs(h)),maxval(l2))
                do j=1,d
                    h(j,j)=max(0.0_dp,h(j,j))+l2(j)+1.0e-12_dp*scale
                end do
                z=b
                qg=g
                inner_tol=max(0.1_dp*tolerance,min(0.01_dp*err,1.0e-5_dp))
                do cd=1,maxcd
                    do j=1,d
                        if (.not.free(j)) cycle
                        denom=h(j,j)
                        v=z(j)-qg(j)/denom
                        newval=sign(max(abs(v)-l1(j)/denom,0.0_dp),v)
                        change=newval-z(j)
                        z(j)=newval
                        qg=qg+change*h(:,j)
                    end do
                    sweeps=sweeps+1
                    if (kkt(z,qg,l1,free)<=inner_tol) exit
                end do
                direction=z-b
                slope=dot_product(g,direction)+sum(l1*(abs(z)-abs(b)))
                if (.not.all(ieee_is_finite(direction)) .or. .not.ieee_is_finite(slope)) return
                if (slope>=0.0_dp) then
                    denom=max(scale,maxval(sum(abs(h),dim=1)))
                    z=b-g/denom
                    z=sign(max(abs(z)-l1/denom,0.0_dp),z)
                    where (.not.free) z=0.0_dp
                    direction=z-b
                    slope=dot_product(g,direction)+sum(l1*(abs(z)-abs(b)))
                end if
                tau=1.0_dp
                accepted=.false.
                do ls=1,50
                    trial=b+tau*direction
                    if (ls==1) trial=z
                    call evaluate(trial,tll,ts,th,ok)
                    if (ok) then
                        tobj=objective(tll,trial,l1,l2,dn)
                        slack=32.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj))
                        if (ieee_is_finite(tobj) .and. tobj<=obj+1.0e-4_dp*tau*min(slope,0.0_dp)+slack) then
                            accepted=.true.
                            exit
                        end if
                    end if
                    tau=0.5_dp*tau
                end do
                if (.not.accepted) return
                b=trial
                ll=tll
                score=ts
                info=th
                obj=tobj
                iterations=it
            end do
            err=kkt(b,-score/dn+l2*b,l1,free)
            status=2
            if (err<=tolerance) status=0
        end subroutine solve
    end function fit_conditional_enet

    pure real(dp) function objective(ll,b,l1,l2,dn)
        real(dp), intent(in) :: ll
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: l1(:)
        real(dp), intent(in) :: l2(:)
        real(dp), intent(in) :: dn
        objective=-ll/dn+sum(l1*abs(b)+0.5_dp*l2*b*b)
    end function objective

    pure real(dp) function kkt(b,g,l1,free) result(err)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: g(:)
        real(dp), intent(in) :: l1(:)
        logical, intent(in) :: free(:)
        integer :: j
        err=0.0_dp
        do j=1,size(b)
            if (.not.free(j)) cycle
            if (b(j)>0.0_dp) then
                err=max(err,abs(g(j)+l1(j)))
            else if (b(j)<0.0_dp) then
                err=max(err,abs(g(j)-l1(j)))
            else
                err=max(err,max(0.0_dp,abs(g(j))-l1(j)))
            end if
        end do
    end function kkt

    subroutine positive_inverse(a,inv,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: inv(:,:)
        logical, intent(out) :: ok
        real(dp) :: l(size(a,1),size(a,2)),v(size(a,1)),z(size(a,1)),t,scale
        integer :: n,i,j,k
        n=size(a,1)
        ok=.false.
        l=0.0_dp
        scale=maxval(abs(a))
        if (scale<=0.0_dp .or. .not.ieee_is_finite(scale)) return
        do j=1,n
            t=a(j,j)-dot_product(l(j,:j-1),l(j,:j-1))
            if (t<=1.0e-12_dp*scale .or. .not.ieee_is_finite(t)) return
            l(j,j)=sqrt(t)
            do i=j+1,n
                l(i,j)=(a(i,j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
        end do
        do k=1,n
            do i=1,n
                t=0.0_dp
                if (i==k) t=1.0_dp
                v(i)=(t-dot_product(l(i,:i-1),v(:i-1)))/l(i,i)
            end do
            do i=n,1,-1
                z(i)=(v(i)-dot_product(l(i+1:n,i),z(i+1:n)))/l(i,i)
            end do
            inv(:,k)=z
        end do
        inv=0.5_dp*(inv+transpose(inv))
        ok=all(ieee_is_finite(inv))
    end subroutine positive_inverse
end module statsmodels_conditional_enet
