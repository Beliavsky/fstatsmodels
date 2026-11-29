! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.sandbox.stats.contrast_tools (0.14.6).
! Categorical contrasts, full-rank encodings and complete two-factor cell-mean models.
module statsmodels_contrast_tools
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : pinv
    use statsmodels_regression, only : ols, regression_results, hypothesis_results
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: max_entries = 20000000_int64
    public :: contrast_allpairs, contrast_all_one, contrast_diff_mean, contrast_labels
    public :: dummy_1d, dummy_product, dummy_nested, dummy_limits, groupmean_d
    public :: contrast_product, factorial_contrasts, dummy_transform, dummy_transform_fit
    public :: two_way_fit, two_way_results

    interface groupmean_d
        module procedure groupmean_vector, groupmean_matrix, groupmean_rank3
    end interface

    type :: dummy_transform
        ! X*C=Z; b=C*a; R_a=R_b*C, for equivalent full-rank designs X,Z.
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
        real(dp), allocatable :: transf_matrix(:,:), invtransf_matrix(:,:)
    contains
        procedure :: dot_left => transform_left
        procedure :: dot_right => transform_right
        procedure :: inv_dot_left => transform_inv_left
        procedure :: inv_dot_right => transform_inv_right
    end type dummy_transform

    type :: two_way_results
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
        integer, allocatable :: levels1(:), levels2(:), counts(:)
        ! Cell ordering: second factor varies fastest. fit uses drop-first coding.
        real(dp), allocatable :: params(:), cov_params(:,:), cell_design(:,:)
        type(regression_results) :: fit
    contains
        procedure :: t_test => cell_t_test
        procedure :: f_test => cell_f_test
        procedure :: r_nointer => two_way_nointer
        procedure :: ttest_interaction => two_way_ttest_interaction
        procedure :: ftest_interaction => two_way_ftest_interaction
        procedure :: ttest_conditional_effect => two_way_conditional
        procedure :: ftest_marginal => two_way_marginal
    end type two_way_results

contains

    pure logical function allowed(n,m) result(ok)
        integer(int64), intent(in) :: n
        integer(int64), intent(in) :: m
        ok = .false.
        if (n < 0 .or. m < 0) return
        if (n > max_entries .or. m > max_entries) return
        ok = n*m <= max_entries
    end function allowed

    function identity(n) result(a)
        integer, intent(in) :: n
        real(dp), allocatable :: a(:,:)
        integer :: i
        allocate(a(n,n),source=0.0_dp)
        do i=1,n
            a(i,i)=1.0_dp
        end do
    end function identity

    function contrast_allpairs(nm) result(c)
        integer, intent(in) :: nm
        real(dp), allocatable :: c(:,:)
        integer(int64) :: nr
        integer :: i,j,k
        if (nm<1) then
            allocate(c(0,0)); return
        end if
        nr=int(nm,int64)*int(nm-1,int64)/2
        if (.not. allowed(nr,int(nm,int64))) then
            allocate(c(0,0)); return
        end if
        allocate(c(int(nr),nm),source=0.0_dp)
        k=0
        do i=1,nm-1
            do j=i+1,nm
                k=k+1
                c(k,i)=1.0_dp
                c(k,j)=-1.0_dp
            end do
        end do
    end function contrast_allpairs

    function contrast_all_one(nm,reference) result(c)
        integer, intent(in) :: nm
        integer, intent(in), optional :: reference ! 1-based, default first
        real(dp), allocatable :: c(:,:)
        integer :: ref,i,k
        ref=1
        if (present(reference)) ref=reference
        if (nm<1.or.ref<1.or.ref>nm.or..not.allowed(int(nm,int64)-1,int(nm,int64))) then
            allocate(c(0,0)); return
        end if
        allocate(c(nm-1,nm),source=0.0_dp)
        k=0
        do i=1,nm
            if (i==ref) cycle
            k=k+1
            c(k,ref)=1.0_dp
            c(k,i)=-1.0_dp
        end do
    end function contrast_all_one

    function contrast_diff_mean(nm) result(c)
        integer, intent(in) :: nm
        real(dp), allocatable :: c(:,:)
        if (nm<1.or..not.allowed(int(nm,int64),int(nm,int64))) then
            allocate(c(0,0)); return
        end if
        c=identity(nm)-1.0_dp/real(nm,dp)
    end function contrast_diff_mean

    function contrast_labels(contrasts,names,reverse) result(labels)
        real(dp), intent(in) :: contrasts(:,:)
        character(len=*), intent(in) :: names(:)
        logical, intent(in), optional :: reverse
        character(len=:), allocatable :: labels(:)
        character(len=:), allocatable :: s,term
        character(len=32) :: number
        integer :: i,j,k,width,n
        real(dp) :: v
        logical :: rev
        n=size(names); rev=.false.
        if (present(reverse)) rev=reverse
        if (size(contrasts,2)/=n.or..not.all(ieee_is_finite(contrasts)).or. &
            .not.allowed(int(size(contrasts,1),int64),max(1_int64,int(n,int64)*(len(names)+35_int64)))) then
            allocate(character(len=1)::labels(0)); return
        end if
        width=max(1,n*(len(names)+35))
        allocate(character(len=width)::labels(size(contrasts,1)))
        do i=1,size(contrasts,1)
            s=''
            do k=1,n
                j=merge(n+1-k,k,rev)
                v=contrasts(i,j)
                if (v==0.0_dp) cycle
                term=''
                if (v<0.0_dp) then
                    term='-'
                else if (len(s)>0) then
                    term='+'
                end if
                if (abs(v)/=1.0_dp) then
                    write(number,'(g0.12)') abs(v)
                    term=term//trim(adjustl(number))//'*'
                end if
                s=s//term//trim(names(j))
            end do
            if (len(s)==0) s='0'
            labels(i)=s
        end do
    end function contrast_labels

    ! Compact arbitrary integer labels into sorted observed levels (no unused columns).
    subroutine encode_groups(x,g,levels)
        integer, intent(in) :: x(:)
        integer, allocatable, intent(out) :: g(:)
        integer, allocatable, intent(out) :: levels(:)
        integer, allocatable :: order(:),work(:),vals(:)
        integer :: n,i,k
        n=size(x)
        allocate(g(n),work(n),vals(n))
        order=[(i,i=1,n)]
        call sort_indices(x,order,work,1,n)
        k=0
        do i=1,n
            if (i==1) then
                k=1; vals(k)=x(order(i))
            else if (x(order(i))/=vals(k)) then
                k=k+1; vals(k)=x(order(i))
            end if
            g(order(i))=k
        end do
        levels=vals(:k)
    end subroutine encode_groups

    recursive subroutine sort_indices(x,idx,work,lo,hi)
        integer, intent(in) :: x(:)
        integer, intent(inout) :: idx(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (hi<=lo) return
        mid=lo+(hi-lo)/2
        call sort_indices(x,idx,work,lo,mid)
        call sort_indices(x,idx,work,mid+1,hi)
        i=lo; j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=idx(j); j=j+1
            else if (j>hi) then
                work(k)=idx(i); i=i+1
            else if (x(idx(i))<=x(idx(j))) then
                work(k)=idx(i); i=i+1
            else
                work(k)=idx(j); j=j+1
            end if
        end do
        idx(lo:hi)=work(lo:hi)
    end subroutine sort_indices

    function dummy_1d(x,levels) result(d)
        integer, intent(in) :: x(:)
        integer, allocatable, intent(out), optional :: levels(:)
        real(dp), allocatable :: d(:,:)
        integer, allocatable :: g(:),v(:)
        integer :: i
        call encode_groups(x,g,v)
        if (present(levels)) levels=v
        if (.not.allowed(int(size(x),int64),int(size(v),int64))) then
            allocate(d(0,0)); return
        end if
        allocate(d(size(x),size(v)),source=0.0_dp)
        do i=1,size(x)
            d(i,g(i))=1.0_dp
        end do
    end function dummy_1d

    pure logical function onehot(d) result(ok)
        real(dp), intent(in) :: d(:,:)
        ok=.false.
        if (size(d,1)<1.or.size(d,2)<1) return
        if (.not.all(d==0.0_dp.or.d==1.0_dp)) return
        ok=all(sum(d,dim=2)==1.0_dp)
    end function onehot

    function dummy_product(d1,d2,method) result(d)
        real(dp), intent(in) :: d1(:,:)
        real(dp), intent(in) :: d2(:,:)
        character(len=*), intent(in), optional :: method
        real(dp), allocatable :: d(:,:)
        character(len=16) :: mode
        integer(int64) :: k64
        integer :: n,n1,n2,a1,b1,a2,b2,i,j,k
        n=size(d1,1); n1=size(d1,2); n2=size(d2,2)
        mode='full'
        if (present(method)) mode=method
        k64=int(n1,int64)*int(n2,int64)
        if (n/=size(d2,1).or..not.onehot(d1).or..not.onehot(d2).or. &
            .not.allowed(int(n,int64),k64)) then
            allocate(d(0,0)); return
        end if
        a1=1; b1=n1; a2=1; b2=n2; k=0
        select case(mode)
        case('full')
        case('drop-first')
            a1=2; a2=2
        case('drop-last')
            b1=n1-1; b2=n2-1
        case default
            allocate(d(0,0)); return
        end select
        allocate(d(n,int(k64)))
        if (mode/='full') then
            d(:,1)=1.0_dp
            d(:,2:1+b1-a1+1)=d1(:,a1:b1)
            k=1+b1-a1+1
            d(:,k+1:k+b2-a2+1)=d2(:,a2:b2)
            k=k+b2-a2+1
        end if
        do i=a1,b1
            do j=a2,b2
                k=k+1
                d(:,k)=d1(:,i)*d2(:,j)
            end do
        end do
    end function dummy_product

    subroutine dummy_limits(d,first,last,status)
        real(dp), intent(in) :: d(:,:)
        integer, allocatable, intent(out) :: first(:)
        integer, allocatable, intent(out) :: last(:)
        integer, intent(out) :: status
        integer :: i,j,k,n
        status=1
        allocate(first(0),last(0))
        if (.not.onehot(d)) return
        n=size(d,1); k=size(d,2)
        i=1
        do j=1,k
            if (i>n) return
            if (d(i,j)/=1.0_dp) return
            do while(i<=n)
                if (d(i,j)/=1.0_dp) exit
                i=i+1
            end do
        end do
        if (i/=n+1) return
        deallocate(first,last)
        allocate(first(k),last(k))
        i=1
        do j=1,k
            first(j)=i
            i=i+count(d(:,j)==1.0_dp)
            last(j)=i-1
        end do
        status=0
    end subroutine dummy_limits

    function dummy_nested(d1,d2,method) result(d)
        ! Each child column must belong to exactly one parent, all levels observed.
        ! Drop one child per parent, not one child globally. Rows need not be sorted.
        real(dp), intent(in) :: d1(:,:)
        real(dp), intent(in) :: d2(:,:)
        character(len=*), intent(in), optional :: method
        real(dp), allocatable :: d(:,:)
        integer, allocatable :: parent(:),first(:),last(:)
        integer :: n,n1,n2,i,j,p,a,b,k
        character(len=16) :: mode
        n=size(d1,1); n1=size(d1,2); n2=size(d2,2)
        mode='full'
        if (present(method)) mode=method
        if (size(d2,1)/=n.or..not.onehot(d1).or..not.onehot(d2).or. &
            .not.allowed(int(n,int64),int(n2,int64))) then
            allocate(d(0,0)); return
        end if
        allocate(parent(n2),first(n1),last(n1))
        parent=0; first=0; last=0
        do i=1,n
            p=maxloc(d1(i,:),dim=1); j=maxloc(d2(i,:),dim=1)
            if (parent(j)/=0.and.parent(j)/=p) then
                allocate(d(0,0)); return
            end if
            parent(j)=p
        end do
        if (any(parent==0)) then
            allocate(d(0,0)); return
        end if
        do j=1,n2
            p=parent(j)
            if (first(p)==0) first(p)=j
            last(p)=j
        end do
        if (any(first==0)) then
            allocate(d(0,0)); return
        end if
        select case(mode)
        case('full')
            d=d2; return
        case('drop-first')
            a=2; b=n1
        case('drop-last')
            a=1; b=n1-1
            first=last
        case default
            allocate(d(0,0)); return
        end select
        allocate(d(n,n2))
        d(:,1)=1.0_dp; k=1
        do p=a,b
            k=k+1; d(:,k)=d1(:,p)
        end do
        do j=1,n2
            if (first(parent(j))==j) cycle
            k=k+1; d(:,k)=d2(:,j)
        end do
    end function dummy_nested

    function normalized_groups(d,n) result(w)
        real(dp), intent(in) :: d(:,:)
        integer, intent(in) :: n
        real(dp), allocatable :: w(:,:)
        real(dp) :: mx,nan
        integer :: j
        if (n/=size(d,1).or.n<1.or.size(d,2)<1.or..not.all(ieee_is_finite(d)).or.any(d<0.0_dp)) then
            allocate(w(0,0)); return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(w(n,size(d,2)))
        do j=1,size(d,2)
            mx=maxval(d(:,j))
            if (mx==0.0_dp) then
                w(:,j)=nan
            else
                w(:,j)=d(:,j)/mx
                w(:,j)=w(:,j)/sum(w(:,j))
            end if
        end do
    end function normalized_groups

    function groupmean_vector(x,d) result(m)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: d(:,:)
        real(dp), allocatable :: m(:),w(:,:)
        w=normalized_groups(d,size(x))
        if (size(w,2)==0.or..not.all(ieee_is_finite(x))) then
            allocate(m(0)); return
        end if
        m=matmul(x,w)
    end function groupmean_vector

    function groupmean_matrix(x,d) result(m)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: d(:,:)
        real(dp), allocatable :: m(:,:),w(:,:)
        w=normalized_groups(d,size(x,1))
        if (size(w,2)==0.or..not.all(ieee_is_finite(x))) then
            allocate(m(0,0)); return
        end if
        m=matmul(transpose(x),w)
    end function groupmean_matrix

    function groupmean_rank3(x,d) result(m)
        real(dp), intent(in) :: x(:,:,:)
        real(dp), intent(in) :: d(:,:)
        real(dp), allocatable :: m(:,:,:),w(:,:)
        integer :: j
        w=normalized_groups(d,size(x,1))
        if (size(w,2)==0.or..not.all(ieee_is_finite(x))) then
            allocate(m(0,0,0)); return
        end if
        allocate(m(size(x,2),size(x,3),size(w,2)))
        do j=1,size(x,3)
            m(:,j,:)=matmul(transpose(x(:,:,j)),w)
        end do
    end function groupmean_rank3

    function kron(a,b) result(c)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: b(:,:)
        real(dp), allocatable :: c(:,:)
        integer :: i,j,m,n
        integer(int64) :: nr,nc
        m=size(b,1); n=size(b,2)
        nr=int(size(a,1),int64)*m; nc=int(size(a,2),int64)*n
        if (.not.allowed(nr,nc)) then
            allocate(c(0,0)); return
        end if
        allocate(c(int(nr),int(nc)))
        do i=1,size(a,1)
            do j=1,size(a,2)
                c((i-1)*m+1:i*m,(j-1)*n+1:j*n)=a(i,j)*b
            end do
        end do
    end function kron

    subroutine contrast_product(n1,n2,c1,c2,pairs)
        integer, intent(in) :: n1
        integer, intent(in) :: n2
        real(dp), allocatable, intent(out) :: c1(:,:)
        real(dp), allocatable, intent(out) :: c2(:,:)
        logical, intent(in), optional :: pairs
        real(dp), allocatable :: a(:,:),b(:,:)
        logical :: allpairs
        allpairs=.false.
        if (present(pairs)) allpairs=pairs
        if (min(n1,n2)<1.or..not.allowed(int(n1,int64),int(n1,int64)).or. &
            .not.allowed(int(n2,int64),int(n2,int64))) then
            allocate(c1(0,0),c2(0,0)); return
        end if
        if (allpairs) then
            a=-contrast_allpairs(n1); b=-contrast_allpairs(n2)
        else
            a=-contrast_all_one(n1); b=-contrast_all_one(n2)
        end if
        if (size(a,2)/=n1.or.size(b,2)/=n2) then
            allocate(c1(0,0),c2(0,0)); return
        end if
        c1=kron(a,identity(n2)); c2=kron(identity(n1),b)
    end subroutine contrast_product

    subroutine factorial_contrasts(n1,n2,main1,main2,interaction)
        integer, intent(in) :: n1
        integer, intent(in) :: n2
        real(dp), allocatable, intent(out) :: main1(:,:)
        real(dp), allocatable, intent(out) :: main2(:,:)
        real(dp), allocatable, intent(out) :: interaction(:,:)
        real(dp), allocatable :: a(:,:),b(:,:),w1(:,:),w2(:,:)
        if (min(n1,n2)<1.or..not.allowed(int(n1,int64),int(n2,int64)).or. &
            .not.allowed(int(n1,int64),int(n1,int64)).or..not.allowed(int(n2,int64),int(n2,int64))) then
            allocate(main1(0,0),main2(0,0),interaction(0,0)); return
        end if
        a=-contrast_all_one(n1); b=-contrast_all_one(n2)
        allocate(w1(1,n1),source=1.0_dp/real(n1,dp))
        allocate(w2(1,n2),source=1.0_dp/real(n2,dp))
        main1=kron(a,w2); main2=kron(w1,b); interaction=kron(a,b)
    end subroutine factorial_contrasts

    function dummy_transform_fit(d1,d2) result(out)
        real(dp), intent(in) :: d1(:,:)
        real(dp), intent(in) :: d2(:,:)
        type(dummy_transform) :: out
        real(dp), allocatable :: ip(:,:),a(:,:),b(:,:)
        integer :: n,k,info,r
        real(dp) :: tol
        n=size(d1,1); k=size(d1,2)
        if (n<k.or.k<1.or.size(d2,1)/=n.or.size(d2,2)/=k.or. &
            .not.allowed(int(n,int64),int(k,int64)).or..not.all(ieee_is_finite(d1)).or. &
            .not.all(ieee_is_finite(d2))) then
            out%message='Require equal finite designs with n >= k >= 1'; return
        end if
        allocate(ip(k,n))
        call pinv(d1,ip,info,rank=r)
        if (info/=linalg_status_success.or.r/=k) then
            out%message='First design is rank deficient'; return
        end if
        a=matmul(ip,d2)
        call pinv(d2,ip,info,rank=r)
        if (info/=linalg_status_success.or.r/=k) then
            out%message='Second design is rank deficient'; return
        end if
        b=matmul(ip,d1)
        tol=128.0_dp*real(max(n,k),dp)*epsilon(1.0_dp)
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) then
            out%message='Nonfinite basis transformation'; return
        end if
        if (maxval(abs(matmul(d1,a)-d2))>tol*maxval(abs(d2)).or. &
            maxval(abs(matmul(d2,b)-d1))>tol*maxval(abs(d1)).or. &
            maxval(abs(matmul(a,b)-identity(k)))>tol.or.maxval(abs(matmul(b,a)-identity(k)))>tol) then
            out%message='Designs have different spans or are too ill conditioned'; return
        end if
        out%transf_matrix=a; out%invtransf_matrix=b; out%status=0; out%message='OK'
    end function dummy_transform_fit

    function transform_left(self,x) result(y)
        class(dummy_transform), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: y(:)
        allocate(y(0))
        if (self%status/=0) return
        if (size(x)/=size(self%transf_matrix,2)) return
        y=matmul(self%transf_matrix,x)
    end function transform_left

    function transform_right(self,x) result(y)
        class(dummy_transform), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable :: y(:,:)
        allocate(y(0,0))
        if (self%status/=0) return
        if (size(x,2)/=size(self%transf_matrix,1)) return
        y=matmul(x,self%transf_matrix)
    end function transform_right

    function transform_inv_left(self,x) result(y)
        class(dummy_transform), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: y(:)
        allocate(y(0))
        if (self%status/=0) return
        if (size(x)/=size(self%invtransf_matrix,2)) return
        y=matmul(self%invtransf_matrix,x)
    end function transform_inv_left

    function transform_inv_right(self,x) result(y)
        class(dummy_transform), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable :: y(:,:)
        allocate(y(0,0))
        if (self%status/=0) return
        if (size(x,2)/=size(self%invtransf_matrix,1)) return
        y=matmul(x,self%invtransf_matrix)
    end function transform_inv_right

    function two_way_fit(y,factor1,factor2,cov_type,use_t) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: factor1(:)
        integer, intent(in) :: factor2(:)
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: use_t
        type(two_way_results) :: out
        integer, allocatable :: g1(:),g2(:)
        real(dp), allocatable :: d1(:,:),d2(:,:),x(:,:)
        integer :: n,n1,n2,k,i,j
        integer(int64) :: k64
        n=size(y)
        if (size(factor1)/=n.or.size(factor2)/=n.or.n<2.or..not.all(ieee_is_finite(y))) then
            out%message='Require finite y and equally sized factors'; return
        end if
        call encode_groups(factor1,g1,out%levels1)
        call encode_groups(factor2,g2,out%levels2)
        n1=size(out%levels1); n2=size(out%levels2); k64=int(n1,int64)*n2
        if (k64>=n.or..not.allowed(int(n,int64),k64)) then
            out%message='Need positive residual degrees of freedom and feasible design size'; return
        end if
        k=int(k64)
        allocate(out%counts(k),source=0)
        do i=1,n
            j=(g1(i)-1)*n2+g2(i)
            out%counts(j)=out%counts(j)+1
        end do
        if (any(out%counts==0)) then
            out%message='Empty cells: complete factorial effects are not estimable'; return
        end if
        allocate(d1(k,n1),d2(k,n2))
        d1=0.0_dp; d2=0.0_dp
        do i=1,n1
            do j=1,n2
                d1((i-1)*n2+j,i)=1.0_dp
                d2((i-1)*n2+j,j)=1.0_dp
            end do
        end do
        out%cell_design=dummy_product(d1,d2,'drop-first')
        allocate(x(n,k))
        do i=1,n
            x(i,:)=out%cell_design((g1(i)-1)*n2+g2(i),:)
        end do
        out%fit=ols(y,x,cov_type=cov_type,use_t=use_t)
        if (out%fit%status/=0.or.out%fit%rank/=k) then
            out%message=out%fit%message; return
        end if
        out%params=matmul(out%cell_design,out%fit%params)
        out%cov_params=matmul(out%cell_design,matmul(out%fit%cov_params,transpose(out%cell_design)))
        out%status=0; out%message='OK'
    end function two_way_fit

    function cell_t_test(self,r,q) result(t)
        class(two_way_results), intent(in) :: self
        real(dp), intent(in) :: r(:)
        real(dp), intent(in), optional :: q
        type(hypothesis_results) :: t
        if (self%status/=0) return
        if (size(r)/=size(self%params)) return
        t=self%fit%t_test(matmul(r,self%cell_design),q)
    end function cell_t_test

    function cell_f_test(self,r,q) result(t)
        class(two_way_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in), optional :: q(:)
        type(hypothesis_results) :: t
        if (self%status/=0) return
        if (size(r,2)/=size(self%params)) return
        t=self%fit%f_test(matmul(r,self%cell_design),q)
    end function cell_f_test

    function two_way_nointer(self) result(r)
        class(two_way_results), intent(in) :: self
        real(dp), allocatable :: r(:,:),a(:,:),b(:,:)
        if (self%status/=0) then
            allocate(r(0,0)); return
        end if
        call factorial_contrasts(size(self%levels1),size(self%levels2),a,b,r)
    end function two_way_nointer

    function row_tests(self,r) result(t)
        class(two_way_results), intent(in) :: self
        real(dp), intent(in) :: r(:,:)
        type(hypothesis_results), allocatable :: t(:)
        integer :: i
        allocate(t(size(r,1)))
        do i=1,size(r,1)
            t(i)=self%t_test(r(i,:))
        end do
    end function row_tests

    function two_way_ttest_interaction(self) result(t)
        class(two_way_results), intent(in) :: self
        type(hypothesis_results), allocatable :: t(:)
        t=row_tests(self,self%r_nointer())
    end function two_way_ttest_interaction

    function two_way_ftest_interaction(self) result(t)
        class(two_way_results), intent(in) :: self
        type(hypothesis_results) :: t
        t=self%f_test(self%r_nointer())
    end function two_way_ftest_interaction

    function two_way_conditional(self,factorind,pairs) result(t)
        class(two_way_results), intent(in) :: self
        integer, intent(in) :: factorind
        logical, intent(in), optional :: pairs
        type(hypothesis_results), allocatable :: t(:)
        real(dp), allocatable :: a(:,:),b(:,:)
        if (self%status/=0.or.factorind<1.or.factorind>2) then
            allocate(t(0)); return
        end if
        call contrast_product(size(self%levels1),size(self%levels2),a,b,pairs)
        if (factorind==1) then
            t=row_tests(self,a)
        else
            t=row_tests(self,b)
        end if
    end function two_way_conditional

    function two_way_marginal(self,factorind) result(t)
        class(two_way_results), intent(in) :: self
        integer, intent(in) :: factorind
        type(hypothesis_results) :: t
        real(dp), allocatable :: a(:,:),b(:,:),r(:,:)
        if (self%status/=0.or.factorind<1.or.factorind>2) return
        call factorial_contrasts(size(self%levels1),size(self%levels2),a,b,r)
        if (factorind==1) then
            t=self%f_test(a)
        else
            t=self%f_test(b)
        end if
    end function two_way_marginal
end module statsmodels_contrast_tools
