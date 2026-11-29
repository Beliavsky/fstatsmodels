! SPDX-License-Identifier: MIT
program test_infotheo
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use statsmodels, only : shannonentropy, shannoninfo, renyientropy, tsallisentropy, &
        condentropy, mutualinfo, corrent, covent, crossentropy, kl_divergence, information_divergence, &
        gencrossentropy, logbasechange, natstobits, bitstonats, discretize, empirical_joint, empirical_joint_results
    implicit none
    integer, parameter :: dp = real64
    integer :: u,ne,nd,nj,nb,nemp,ic,n,nx,ny,k,m,weighted,i,checks
    real(dp) :: base,a,ref(7),maxerr,nan,inf,pair(2),tinyref
    real(dp), allocatable :: p(:),q(:),w(:,:),px(:),py(:),weight(:),expected(:,:)
    integer, allocatable :: bins(:),bref(:),x(:),y(:),xl(:),yl(:)
    type(empirical_joint_results) :: joint
    character(len=512) :: path
    path = 'test/fixtures/infotheo_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ne,nd,nj,nb,nemp
    checks=0
    maxerr=0.0_dp
    do ic=1,ne
        read(u,*) n
        read(u,*) base,a,ref(:3)
        allocate(p(n))
        read(u,*) p
        call check(shannonentropy(p,base),ref(1),'Shannon')
        call check(renyientropy(p,a,base),ref(2),'Renyi')
        call check(tsallisentropy(p,a,base),ref(3),'Tsallis')
        call check(renyientropy(p,a,base,'T'),ref(3),'Tsallis measure')
        ! Near-degenerate entropies retain very small positive values.
        if (maxval(p)==1.0_dp .and. count(p>0.0_dp)>1) then
            if (ref(2)>0.0_dp) call relative_check(renyientropy(p,a,base),ref(2),'rare Renyi')
            if (ref(3)>0.0_dp) call relative_check(tsallisentropy(p,a,base),ref(3),'rare Tsallis')
        end if
        deallocate(p)
    end do
    do ic=1,nd
        read(u,*) n
        read(u,*) base,a,ref(:4)
        allocate(p(n),q(n))
        read(u,*) p
        read(u,*) q
        call check(crossentropy(p,q,base),ref(1),'cross entropy')
        call check(kl_divergence(p,q,base),ref(2),'KL')
        call check(information_divergence(p,q,a,base,'T'),ref(3),'Tsallis divergence')
        call check(information_divergence(p,q,a,base,'CR'),ref(4),'Cressie-Read')
        if (all(p>0.0_dp) .and. all(q>0.0_dp) .and. maxval(abs(p-q))<1.0e-10_dp .and. any(p/=q)) then
            if (ref(2)>0.0_dp .and. ieee_is_finite(ref(2))) call relative_check(kl_divergence(p,q,base),ref(2),'small KL')
            if (ref(3)>0.0_dp .and. ieee_is_finite(ref(3))) &
                call relative_check(information_divergence(p,q,a,base,'T'),ref(3),'small Tsallis divergence')
            if (ref(4)>0.0_dp .and. ieee_is_finite(ref(4))) &
                call relative_check(information_divergence(p,q,a,base,'CR'),ref(4),'small CR divergence')
        end if
        deallocate(p,q)
    end do
    do ic=1,nj
        read(u,*) ny,nx
        read(u,*) base,a,ref
        allocate(w(ny,nx),px(nx),py(ny))
        read(u,*) w
        px=sum(w,dim=1)
        py=sum(w,dim=2)
        call check(condentropy(w,base),ref(1),'conditional X given Y')
        call check(condentropy(px,py,w,base),ref(1),'conditional with marginals')
        call check(condentropy(transpose(w),base),ref(2),'conditional Y given X')
        call check(mutualinfo(w,base),ref(3),'mutual information')
        call check(mutualinfo(px,py,w,base),ref(3),'mutual information with marginals')
        call check(mutualinfo(transpose(w),base),ref(3),'mutual information symmetric')
        call check(corrent(w,base),ref(4),'entropy correlation')
        call check(corrent(px,py,w,base),ref(4),'entropy correlation with marginals')
        call check(covent(w,base),ref(5),'variation of information')
        call check(covent(px,py,w,base),ref(5),'variation with marginals')
        call check(gencrossentropy(px,py,w,a,base,'T'),ref(6),'generalized mutual T')
        call check(gencrossentropy(px,py,w,a,base,'CR'),ref(7),'generalized mutual CR')
        call check(shannonentropy(w,base),shannonentropy(reshape(w,[size(w)]),base),'matrix entropy')
        call check(condentropy(px,py,logbase=base),shannonentropy(px,base),'independent conditional')
        call check(mutualinfo(px,py,logbase=base),0.0_dp,'independent mutual')
        if (maxval(w)==1.0_dp .and. count(w>0.0_dp)>1) then
            if (ref(3)>0.0_dp) call relative_check(mutualinfo(w,base),ref(3),'underflow mutual')
            if (ref(6)>0.0_dp .and. ieee_is_finite(ref(6))) &
                call relative_check(gencrossentropy(px,py,w,a,base,'T'),ref(6),'underflow generalized T')
            if (ref(7)>0.0_dp .and. ieee_is_finite(ref(7))) &
                call relative_check(gencrossentropy(px,py,w,a,base,'CR'),ref(7),'underflow generalized CR')
        end if
        deallocate(w,px,py)
    end do
    do ic=1,nb
        read(u,*) n,k,m
        allocate(p(n),bref(n))
        read(u,*) p
        read(u,*) bref
        if (m==0) then
            bins=discretize(p,'ef',k)
        else
            bins=discretize(p,'ew',k)
        end if
        if (size(bins)/=n) error stop 'discretize size'
        if (any(bins/=bref)) then
            print *,ic,n,k,m
            print *,bins
            print *,bref
            error stop 'discretization reference'
        end if
        checks=checks+n
        deallocate(p,bref,bins)
    end do
    do ic=1,nemp
        read(u,*) n,weighted,nx,ny
        allocate(x(n),y(n),weight(n),xl(nx),yl(ny),expected(ny,nx))
        read(u,*) x
        read(u,*) y
        read(u,*) weight
        read(u,*) xl
        read(u,*) yl
        read(u,*) expected
        if (weighted==1) then
            joint=empirical_joint(x,y,weight)
        else
            joint=empirical_joint(x,y)
        end if
        if (joint%status/=0) error stop 'empirical table failed'
        if (any(joint%xlabels/=xl) .or. any(joint%ylabels/=yl)) error stop 'empirical labels'
        do i=1,nx
            call check(joint%px(i),sum(expected(:,i)),'empirical X margin')
            do k=1,ny
                call check(joint%probabilities(k,i),expected(k,i),'empirical joint')
            end do
        end do
        do k=1,ny
            call check(joint%py(k),sum(expected(k,:)),'empirical Y margin')
        end do
        deallocate(x,y,weight,xl,yl,expected)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    call check(shannoninfo(0.0_dp),inf,'zero self-information')
    call check(shannoninfo(0.25_dp),2.0_dp,'self-information')
    call check(logbasechange(exp(1.0_dp),2.0_dp),1/log(2.0_dp),'base change')
    call check(natstobits(bitstonats(3.0_dp)),3.0_dp,'unit roundtrip')
    call check(shannonentropy([0.6_dp,0.4_dp],1.0_dp),nan,'invalid log base')
    call check(shannonentropy([nan,1.0_dp]),nan,'NaN probability')
    call check(shannonentropy([-0.1_dp,1.0_dp]),nan,'negative probability')
    call check(renyientropy([0.1_dp,0.1_dp]),nan,'nonunit mass')
    call check(renyientropy([0.5_dp,0.5_dp],-1.0_dp),nan,'negative order')
    call check(renyientropy([0.5_dp,0.5_dp],measure='X'),nan,'unknown measure')
    call check(kl_divergence([1.0_dp],[0.5_dp,0.5_dp]),nan,'mismatched lengths')
    call check(mutualinfo([0.5_dp,0.5_dp],[0.5_dp,0.5_dp],reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp],[2,2])), &
        nan,'inconsistent marginals')
    call check(corrent([1.0_dp],[1.0_dp]),nan,'undefined normalized MI')
    call check(gencrossentropy([1.0_dp],[1.0_dp],measure='X'),nan,'unknown generalized measure')
    if (size(discretize([1.0_dp,nan]))/=0) error stop 'invalid data accepted'
    if (size(discretize([1.0_dp],nbins=0))/=0) error stop 'invalid bins accepted'
    if (size(discretize([1.0_dp],method='xyz'))/=0) error stop 'invalid binning method accepted'
    bins=discretize([-huge(1.0_dp),0.0_dp,huge(1.0_dp)],'ew',3)
    if (any(bins/=[1,2,3])) error stop 'overflow-safe equal-width'
    bins=discretize([3.0_dp,1.0_dp,2.0_dp,4.0_dp])
    if (any(bins/=[2,1,1,2])) error stop 'default equal-frequency'
    joint=empirical_joint([1,2],[2,1],max_cells=3_int64)
    if (joint%status==0) error stop 'cell limit'
    joint=empirical_joint([1,2],[2,1],[0.0_dp,0.0_dp])
    if (joint%status==0) error stop 'zero total weight'
    joint=empirical_joint([1,2],[2,1],[huge(1.0_dp),huge(1.0_dp)])
    if (joint%status/=0) error stop 'large weights'
    call check(mutualinfo(joint%probabilities),1.0_dp,'scaled weights')
    print '(a,i0,a,i0,a,es13.5)', 'PASS: ',ne+nd+nj+nb+nemp,' reference cases; ',checks, &
        ' scalar checks; max scaled discrepancy ',maxerr
contains
    subroutine check(got,want,label)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: label
        real(dp) :: err
        checks=checks+1
        if (ieee_is_nan(want)) then
            if (ieee_is_nan(got)) return
        else if (.not. ieee_is_finite(want)) then
            if (.not. ieee_is_nan(got) .and. got==want) return
        else if (ieee_is_finite(got)) then
            err=abs(got-want)/max(1.0_dp,abs(want))
            maxerr=max(maxerr,err)
            if (err<=2.0e-10_dp) return
        end if
        print *, 'case ',ic,' base/order ',base,a,' ',label,' got/want ',got,want
        error stop 'reference comparison failed'
    end subroutine check
    subroutine relative_check(got,want,label)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: label
        checks=checks+1
        if (ieee_is_finite(got)) then
            if (abs(got-want)<=1.0e-7_dp*abs(want)+8.0_dp*nearest(0.0_dp,1.0_dp)) return
        end if
        print *, 'case ',ic,' base/order ',base,a,' ',label,' got/want ',got,want
        error stop 'small-value relative comparison failed'
    end subroutine relative_check
end program test_infotheo
