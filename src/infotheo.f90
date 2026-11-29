! SPDX-License-Identifier: MIT
! Discrete information measures, motivated by statsmodels.sandbox.infotheo.
module statsmodels_infotheo
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_math, only : log1p_safe, expm1_safe
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: ln2 = log(2.0_dp), probability_tol = 1.0e-10_dp
    public :: shannonentropy, shannoninfo, renyientropy, tsallisentropy, condentropy, mutualinfo, corrent, covent
    public :: crossentropy, kl_divergence, information_divergence, gencrossentropy
    public :: logbasechange, natstobits, bitstonats, discretize, empirical_joint, empirical_joint_results

    type :: empirical_joint_results
        real(dp), allocatable :: probabilities(:,:), px(:), py(:)
        integer, allocatable :: xlabels(:), ylabels(:)
        integer :: status = 1
        character(len=120) :: message = 'Not computed'
    end type empirical_joint_results

    interface shannonentropy
        module procedure shannon_vector, shannon_matrix
    end interface
    interface condentropy
        module procedure conditional_joint, conditional_marginals
    end interface
    interface mutualinfo
        module procedure mutual_joint, mutual_marginals
    end interface
    interface corrent
        module procedure correlation_joint, correlation_marginals
    end interface
    interface covent
        module procedure variation_joint, variation_marginals
    end interface
contains
    pure real(dp) function nan_value() result(v)
        v = ieee_value(0.0_dp, ieee_quiet_nan)
    end function nan_value

    pure real(dp) function inf_value() result(v)
        v = ieee_value(0.0_dp, ieee_positive_inf)
    end function inf_value

    pure real(dp) function log_base(logbase) result(b)
        real(dp), intent(in), optional :: logbase
        b = ln2
        if (present(logbase)) then
            if (.not. ieee_is_finite(logbase)) then
                b = nan_value()
            else if (logbase <= 1.0_dp) then
                b = nan_value()
            else
                b = log(logbase)
            end if
        end if
    end function log_base

    pure elemental real(dp) function logbasechange(a,b) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        v = log_base(a)/log_base(b)
    end function logbasechange

    pure elemental real(dp) function natstobits(x) result(v)
        real(dp), intent(in) :: x
        v = x/ln2
    end function natstobits

    pure elemental real(dp) function bitstonats(x) result(v)
        real(dp), intent(in) :: x
        v = x*ln2
    end function bitstonats

    pure elemental real(dp) function shannoninfo(px,logbase) result(v)
        real(dp), intent(in) :: px
        real(dp), intent(in), optional :: logbase
        real(dp) :: b
        b = log_base(logbase)
        v = nan_value()
        if (.not. ieee_is_finite(b) .or. .not. ieee_is_finite(px)) return
        if (px < 0.0_dp .or. px > 1.0_dp) return
        if (px == 0.0_dp) then
            v = inf_value()
        else
            v = -log(px)/b
        end if
    end function shannoninfo

    pure logical function valid_entries(p) result(ok)
        real(dp), intent(in) :: p(:)
        ok = size(p) > 0 .and. all(ieee_is_finite(p)) .and. all(p >= 0.0_dp) .and. all(p <= 1.0_dp)
    end function valid_entries

    pure logical function proper(p) result(ok)
        real(dp), intent(in) :: p(:)
        ok = valid_entries(p)
        if (ok) ok = abs(sum(p)-1.0_dp) <= probability_tol
    end function proper

    pure real(dp) function shannon_vector(px,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: b
        integer :: i
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. .not. valid_entries(px)) return
        v = 0.0_dp
        do i = 1,size(px)
            if (px(i) > 0.0_dp) v = v - px(i)*log(px(i))
        end do
        v = v/b
    end function shannon_vector

    pure real(dp) function shannon_matrix(px,logbase) result(v)
        real(dp), intent(in) :: px(:,:)
        real(dp), intent(in), optional :: logbase
        v = shannon_vector(reshape(px,[size(px)]),logbase)
    end function shannon_matrix

    pure real(dp) function renyientropy(px,alpha,logbase,measure) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: logbase
        character(len=*), intent(in), optional :: measure
        real(dp) :: a,b,d,m,s,l,h,lp,pmax,logscale
        real(dp) :: p(size(px)), logs(size(px))
        integer :: i,n,imax
        logical :: tsallis
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. .not. proper(px)) return
        a = 1.0_dp
        if (present(alpha)) a = alpha
        if (ieee_is_nan(a) .or. a < 0.0_dp) return
        tsallis = .false.
        if (present(measure)) then
            select case (measure)
            case ('R','r')
            case ('T','t')
                tsallis = .true.
            case default
                return
            end select
        end if
        n = 0
        h = 0.0_dp
        s = sum(px)
        ! Log of the normalized largest probability without rounding 1-eps to 1.
        imax = maxloc(px,dim=1)
        pmax = px(imax)
        logscale = 0.0_dp
        do i = 1,size(px)
            if (i /= imax) logscale = logscale + px(i)/pmax
        end do
        m = -log1p_safe(logscale)
        do i = 1,size(px)
            if (px(i) <= 0.0_dp) cycle
            n = n+1
            p(n) = px(i)/s
            ! Keep log probabilities even if the normalized value underflows.
            logs(n) = m+log_ratio(px(i),pmax)
            h = h - p(n)*logs(n)
        end do
        m = maxval(logs(:n))
        if (a == 1.0_dp) then
            v = h/b
        else if (a == 0.0_dp) then
            if (tsallis) then
                v = real(n-1,dp)/b
            else
                v = log(real(n,dp))/b
            end if
        else if (.not. ieee_is_finite(a)) then
            v = 0.0_dp
            if (.not. tsallis) v = -m/b
        else
            d = a-1.0_dp
            if (abs(d) <= 0.25_dp/max(1.0_dp,maxval(abs(logs(:n))))) then
                ! S(alpha)-1 = sum p*expm1((alpha-1)*log p).
                ! Divide each term before summation to retain the order-one limit.
                s = 0.0_dp
                do i = 1,n
                    lp = d*logs(i)
                    if (lp == 0.0_dp) then
                        s = s + p(i)*logs(i)
                    else
                        s = s + p(i)*(expm1_safe(lp)/d)
                    end if
                end do
                if (tsallis) then
                    v = -s/b
                else if (d*s == 0.0_dp) then
                    v = -s/b
                else
                    v = -(log1p_safe(d*s)/d)/b
                end if
            else
                ! Shift by the largest log probability, including very large orders.
                s = 0.0_dp
                imax = maxloc(logs(:n),dim=1)
                do i = 1,n
                    if (i == imax) cycle
                    if (logs(i) == m) then
                        s = s + 1.0_dp
                    else if (a <= 750.0_dp/(m-logs(i))) then
                        s = s + exp(a*(logs(i)-m))
                    end if
                end do
                l = log1p_safe(s)
                if (tsallis) then
                    if (m < -750.0_dp/a) then
                        v = (1.0_dp/d)/b
                    else
                        v = -(expm1_safe(a*m+l)/d)/b
                    end if
                else
                    v = -((a/d)*m+l/d)/b
                end if
            end if
        end if
        v = max(v,0.0_dp)
    end function renyientropy

    pure real(dp) function tsallisentropy(px,alpha,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: logbase
        v = renyientropy(px,alpha,logbase,'T')
    end function tsallisentropy

    pure real(dp) function log_ratio(p,q) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        if (abs(p-q) <= 0.25_dp*q) then
            v = log1p_safe((p-q)/q)
        else
            v = log(p)-log(q)
        end if
    end function log_ratio

    pure real(dp) function expm1_minus_x(x) result(v)
        real(dp), intent(in) :: x
        integer :: k
        if (abs(x) < 0.5_dp) then
            v = 1.0_dp
            do k = 20,3,-1
                v = 1.0_dp + v*x/real(k,dp)
            end do
            v = (0.5_dp*x*x)*v
        else
            v = expm1_safe(x)-x
        end if
    end function expm1_minus_x

    pure real(dp) function crossentropy(p,q,logbase) result(v)
        real(dp), intent(in) :: p(:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: b,sp,sq
        integer :: i
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. size(p) /= size(q)) return
        if (.not. proper(p) .or. .not. proper(q)) return
        sp = sum(p)
        sq = sum(q)
        v = 0.0_dp
        do i = 1,size(p)
            if (p(i) == 0.0_dp) cycle
            if (q(i) == 0.0_dp) then
                v = inf_value()
                return
            end if
            v = v - (p(i)/sp)*(log(q(i))-log(sq))
        end do
        v = v/b
    end function crossentropy

    pure real(dp) function kl_term(p,q) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        real(dp) :: r
        if (p == 0.0_dp) then
            v = q
        else if (q == 0.0_dp) then
            v = inf_value()
        else
            r = log_ratio(p,q)
            if (abs(r) < 0.5_dp) then
                ! p log(p/q)-p+q = p*[exp(-r)-1+r].
                v = p*expm1_minus_x(-r)
            else
                v = p*r-p+q
            end if
        end if
    end function kl_term

    pure real(dp) function kl_divergence(p,q,logbase) result(v)
        real(dp), intent(in) :: p(:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: b,sp,sq
        integer :: i
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. size(p) /= size(q)) return
        if (.not. proper(p) .or. .not. proper(q)) return
        sp = sum(p)
        sq = sum(q)
        v = 0.0_dp
        do i = 1,size(p)
            v = v + kl_term(p(i)/sp,q(i)/sq)
        end do
        v = v/b
    end function kl_divergence

    pure real(dp) function cr_term(p,q,a,delta) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        real(dp), intent(in) :: a ! a >= 1/2, excluding 1 unless delta supplied
        real(dp), intent(in), optional :: delta
        real(dp) :: d,r,t,l
        d = a-1.0_dp
        if (present(delta)) d = delta
        if (p == 0.0_dp) then
            v = q/a
        else if (q == 0.0_dp) then
            if (d > 0.0_dp) then
                v = inf_value()
            else
                v = -p/d
            end if
        else
            r = log_ratio(p,q)
            t = d*r
            if (abs(r) < 0.5_dp .and. abs(t) < 0.5_dp) then
                v = (p/a)*((expm1_minus_x(t)/d)+expm1_minus_x(-r))
            else if (abs(t) < 0.5_dp) then
                if (abs(t) < epsilon(1.0_dp)) then
                    v = (p*r-(p-q))/a
                else
                    v = (p*(expm1_safe(t)/d)-(p-q))/a
                end if
            else if (d > 0.0_dp) then
                l = log(p)+t-log(d)-log(a)
                if (l > log(huge(1.0_dp))) then
                    v = inf_value()
                else
                    v = exp(l)-(p/d)/a-(p-q)/a
                end if
            else
                v = ((exp(log(p)+t)-p)/d-(p-q))/a
            end if
            v = max(0.0_dp,v)
        end if
    end function cr_term

    pure real(dp) function information_divergence(p,q,alpha,logbase,measure) result(v)
        real(dp), intent(in) :: p(:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: logbase
        character(len=*), intent(in), optional :: measure
        real(dp) :: a,b,sp,sq,c
        integer :: i
        logical :: tsallis
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. size(p) /= size(q)) return
        if (.not. proper(p) .or. .not. proper(q)) return
        a = 1.0_dp
        if (present(alpha)) a = alpha
        if (.not. ieee_is_finite(a) .or. a < 0.0_dp) return
        tsallis = .true.
        if (present(measure)) then
            select case (measure)
            case ('T','t')
            case ('CR','cr')
                tsallis = .false.
            case default
                return
            end select
        end if
        if (a == 1.0_dp) then
            v = kl_divergence(p,q,logbase)
            return
        end if
        sp = sum(p)
        sq = sum(q)
        if (a == 0.0_dp) then
            if (tsallis) then
                v = sum(q,mask=p==0.0_dp)/sq/b
            else
                v = kl_divergence(q,p,logbase)
            end if
            return
        end if
        v = 0.0_dp
        do i = 1,size(p)
            if (a < 0.5_dp) then
                c = 1.0_dp-a
                if (p(i) == 0.0_dp .and. q(i) > 0.0_dp .and. tsallis) then
                    ! Avoid a reciprocal of a subnormal order.
                    v = v+q(i)/sq
                    cycle
                end if
                c = cr_term(q(i)/sq,p(i)/sp,c,delta=-a)
            else
                c = cr_term(p(i)/sp,q(i)/sq,a)
            end if
            if (tsallis) c = a*c
            v = v+c
        end do
        v = v/b
    end function information_divergence

    pure logical function joint_valid(w) result(ok)
        real(dp), intent(in) :: w(:,:)
        ok = proper(reshape(w,[size(w)]))
    end function joint_valid

    pure logical function consistent_marginals(px,py,w) result(ok)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in) :: w(:,:)
        ok = .false.
        if (size(w,1) /= size(py) .or. size(w,2) /= size(px)) return
        if (.not. proper(px) .or. .not. proper(py) .or. .not. joint_valid(w)) return
        ok = all(abs(sum(w,dim=1)-px) <= probability_tol*max(sum(w,dim=1),px)) .and. &
             all(abs(sum(w,dim=2)-py) <= probability_tol*max(sum(w,dim=2),py))
    end function consistent_marginals

    pure real(dp) function conditional_joint(w,logbase) result(v)
        real(dp), intent(in) :: w(:,:) ! rows Y, columns X
        real(dp), intent(in), optional :: logbase
        real(dp) :: b,total,m,tail,logscale
        integer :: i,j,k
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. .not. joint_valid(w)) return
        total = sum(w)
        v = 0.0_dp
        do i = 1,size(w,1)
            k = maxloc(w(i,:),dim=1)
            m = w(i,k)
            if (m == 0.0_dp) cycle
            tail = 0.0_dp
            do j = 1,size(w,2)
                if (j /= k) tail = tail+w(i,j)/m
            end do
            logscale = log1p_safe(tail)
            do j = 1,size(w,2)
                if (w(i,j) > 0.0_dp) v = v + (w(i,j)/total)*(logscale+log_ratio(m,w(i,j)))
            end do
        end do
        v = v/b
    end function conditional_joint

    pure real(dp) function conditional_marginals(px,py,pxpy,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in), optional :: pxpy(:,:)
        real(dp), intent(in), optional :: logbase
        v = nan_value()
        if (.not. proper(px) .or. .not. proper(py)) return
        if (present(pxpy)) then
            if (consistent_marginals(px,py,pxpy)) v = conditional_joint(pxpy,logbase)
        else
            v = renyientropy(px,logbase=logbase)
        end if
    end function conditional_marginals

    pure real(dp) function mutual_joint(w,logbase) result(v)
        real(dp), intent(in) :: w(:,:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: b,p,q,px(size(w,2)),py(size(w,1)),total
        integer :: i,j
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. .not. joint_valid(w)) return
        total = sum(w)
        px = sum(w,dim=1)/total
        py = sum(w,dim=2)/total
        v = 0.0_dp
        do j = 1,size(w,2)
            do i = 1,size(w,1)
                p = w(i,j)/total
                q = px(j)*py(i)
                if (p > 0.0_dp .and. q < tiny(1.0_dp)) then
                    ! The product of the marginals can underflow, even though p>0.
                    v = v + max(0.0_dp,p*(log(p)-log(px(j))-log(py(i)))-p+q)
                else
                    v = v + kl_term(p,q)
                end if
            end do
        end do
        v = v/b
    end function mutual_joint

    pure real(dp) function mutual_marginals(px,py,pxpy,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in), optional :: pxpy(:,:)
        real(dp), intent(in), optional :: logbase
        v = nan_value()
        if (.not. proper(px) .or. .not. proper(py) .or. .not. ieee_is_finite(log_base(logbase))) return
        if (present(pxpy)) then
            if (consistent_marginals(px,py,pxpy)) v = mutual_joint(pxpy,logbase)
        else
            v = 0.0_dp
        end if
    end function mutual_marginals

    pure real(dp) function correlation_joint(w,logbase) result(v)
        real(dp), intent(in) :: w(:,:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: h
        v = nan_value()
        if (.not. joint_valid(w)) return
        h = renyientropy(sum(w,dim=2)/sum(w),logbase=logbase)
        if (h > 0.0_dp) v = min(1.0_dp,mutual_joint(w,logbase)/h)
    end function correlation_joint

    pure real(dp) function correlation_marginals(px,py,pxpy,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in), optional :: pxpy(:,:)
        real(dp), intent(in), optional :: logbase
        real(dp) :: h
        v = nan_value()
        if (.not. proper(px) .or. .not. proper(py)) return
        if (present(pxpy)) then
            if (consistent_marginals(px,py,pxpy)) v = correlation_joint(pxpy,logbase)
        else
            h = renyientropy(py,logbase=logbase)
            if (h > 0.0_dp) v = 0.0_dp
        end if
    end function correlation_marginals

    pure real(dp) function variation_joint(w,logbase) result(v)
        real(dp), intent(in) :: w(:,:)
        real(dp), intent(in), optional :: logbase
        v = conditional_joint(w,logbase)+conditional_joint(transpose(w),logbase)
    end function variation_joint

    pure real(dp) function variation_marginals(px,py,pxpy,logbase) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in), optional :: pxpy(:,:)
        real(dp), intent(in), optional :: logbase
        v = nan_value()
        if (.not. proper(px) .or. .not. proper(py)) return
        if (present(pxpy)) then
            if (consistent_marginals(px,py,pxpy)) v = variation_joint(pxpy,logbase)
        else
            v = renyientropy(px,logbase=logbase)+renyientropy(py,logbase=logbase)
        end if
    end function variation_marginals

    pure real(dp) function gencrossentropy(px,py,pxpy,alpha,logbase,measure) result(v)
        real(dp), intent(in) :: px(:)
        real(dp), intent(in) :: py(:)
        real(dp), intent(in), optional :: pxpy(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: logbase
        character(len=*), intent(in), optional :: measure
        real(dp) :: a,b,c
        logical :: tsallis
        integer :: i,j
        real(dp), allocatable :: p(:,:), q(:,:), pmx(:), pmy(:)
        v = nan_value()
        b = log_base(logbase)
        if (.not. ieee_is_finite(b) .or. .not. proper(px) .or. .not. proper(py)) return
        a = 1.0_dp
        if (present(alpha)) a = alpha
        if (.not. ieee_is_finite(a) .or. a < 0.0_dp) return
        tsallis = .true.
        if (present(measure)) then
            select case (measure)
            case ('T','t')
            case ('CR','cr')
                tsallis = .false.
            case default
                return
            end select
        end if
        if (.not. present(pxpy)) then
            v = 0.0_dp
            return
        end if
        if (.not. consistent_marginals(px,py,pxpy)) return
        if (a == 1.0_dp) then
            v = mutual_joint(pxpy,logbase)
            return
        end if
        p = pxpy/sum(pxpy)
        allocate(q(size(py),size(px)))
        pmx = sum(p,dim=1)
        pmy = sum(p,dim=2)
        do j = 1,size(px)
            q(:,j) = pmx(j)*pmy
        end do
        ! When a positive joint cell's independence probability underflows,
        ! use its log probability in the Cressie-Read term instead.
        if (a > 0.0_dp .and. any(p > 0.0_dp .and. q < tiny(1.0_dp))) then
            v = 0.0_dp
            do j = 1,size(px)
                do i = 1,size(py)
                    if (p(i,j) > 0.0_dp .and. q(i,j) < tiny(1.0_dp)) then
                        c = cr_logq_term(p(i,j),log(pmx(j))+log(pmy(i)),a)
                    else if (a < 0.5_dp) then
                        if (p(i,j) == 0.0_dp .and. q(i,j) > 0.0_dp .and. tsallis) then
                            v = v+q(i,j)
                            cycle
                        end if
                        c = cr_term(q(i,j),p(i,j),1.0_dp-a,delta=-a)
                    else
                        c = cr_term(p(i,j),q(i,j),a)
                    end if
                    if (tsallis) c = c*a
                    v = v+c
                end do
            end do
            v = v/b
        else
            v = information_divergence(reshape(p,[size(p)]),reshape(q,[size(q)]),a,logbase,measure)
        end if
    end function gencrossentropy

    pure real(dp) function cr_logq_term(p,lq,a) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: lq
        real(dp), intent(in) :: a
        real(dp) :: d,r,t,l
        d = a-1.0_dp
        r = log(p)-lq
        t = d*r
        if (a < 0.5_dp) then
            ! Swap arguments and use order 1-a. Here exp(lq) may be zero.
            ! The difference exp(lq+a*r)-exp(lq) is evaluated in log scale.
            t = a*r
            if (abs(t) < 0.5_dp) then
                v = (p-exp(lq)-exp(lq)*(expm1_safe(t)/a))/(1.0_dp-a)
            else
                v = (p-exp(lq)-(exp(lq+t)-exp(lq))/a)/(1.0_dp-a)
            end if
        else if (abs(r) < 0.5_dp .and. abs(t) < 0.5_dp) then
            v = (p/a)*(expm1_minus_x(t)/d+expm1_minus_x(-r))
        else if (abs(t) < 0.5_dp) then
            v = (p*(expm1_safe(t)/d)-(p-exp(lq)))/a
        else if (d > 0.0_dp) then
            l = log(p)+t-log(d)-log(a)
            if (l > log(huge(1.0_dp))) then
                v = inf_value()
            else
                v = exp(l)-(p/d)/a-(p-exp(lq))/a
            end if
        else
            v = ((exp(log(p)+t)-p)/d-(p-exp(lq)))/a
        end if
        v = max(0.0_dp,v)
    end function cr_logq_term

    pure recursive subroutine merge_sort(x,order,work,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo >= hi) return
        mid = lo+(hi-lo)/2
        call merge_sort(x,order,work,lo,mid)
        call merge_sort(x,order,work,mid+1,hi)
        if (x(order(mid)) <= x(order(mid+1))) return
        i = lo
        j = mid+1
        do k = lo,hi
            if (i > mid) then
                work(k) = order(j)
                j = j+1
            else if (j > hi) then
                work(k) = order(i)
                i = i+1
            else if (x(order(i)) <= x(order(j))) then
                work(k) = order(i)
                i = i+1
            else
                work(k) = order(j)
                j = j+1
            end if
        end do
        order(lo:hi) = work(lo:hi)
    end subroutine merge_sort

    pure function discretize(x,method,nbins) result(bins)
        real(dp), intent(in) :: x(:)
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: nbins
        integer, allocatable :: bins(:)
        integer, allocatable :: order(:),work(:)
        integer :: n,k,i,j,b
        integer(int64) :: num,den
        real(dp) :: lo,hi,s,f
        character(len=2) :: m
        n = size(x)
        allocate(bins(0))
        if (n == 0 .or. .not. all(ieee_is_finite(x))) return
        k = int(sqrt(real(n,dp)))
        if (present(nbins)) k = nbins
        if (k <= 0) return
        m = 'ef'
        if (present(method)) then
            select case (method)
            case ('ef','equal-frequency')
                m = 'ef'
            case ('ew','equal-width')
                m = 'ew'
            case default
                return
            end select
        end if
        deallocate(bins)
        allocate(bins(n))
        if (m == 'ef') then
            allocate(order(n),work(n))
            order = [(i,i=1,n)]
            call merge_sort(x,order,work,1,n)
            i = 1
            den = 2_int64*int(n,int64)
            do while (i <= n)
                j = i
                do while (j < n)
                    if (x(order(j+1)) /= x(order(i))) exit
                    j = j+1
                end do
                num = int(k,int64)*(int(i,int64)+int(j,int64))
                b = int(num/den)
                if (mod(num,den) /= 0_int64) b = b+1
                bins(order(i:j)) = b
                i = j+1
            end do
        else
            lo = minval(x)
            hi = maxval(x)
            if (hi == lo) then
                bins = 1
                return
            end if
            s = 1.0_dp
            if (lo < 0.0_dp .and. hi > 0.0_dp) then
                if (hi > huge(1.0_dp)+lo) s = max(abs(lo),hi)
            end if
            do i = 1,n
                f = (x(i)/s-lo/s)/(hi/s-lo/s)
                if (f >= 1.0_dp) then
                    bins(i) = k
                else
                    bins(i) = min(k,1+int(real(k,dp)*max(0.0_dp,f)))
                end if
            end do
        end if
    end function discretize

    pure subroutine category_indices(x,labels,idx)
        integer, intent(in) :: x(:)
        integer, allocatable, intent(out) :: labels(:)
        integer, intent(out) :: idx(:)
        integer :: order(size(x)),work(size(x)),tmp(size(x)),i,n
        order = [(i,i=1,size(x))]
        call merge_sort(real(x,dp),order,work,1,size(x))
        n = 1
        tmp(n) = x(order(1))
        idx(order(1)) = n
        do i = 2,size(x)
            if (x(order(i)) /= tmp(n)) then
                n = n+1
                tmp(n) = x(order(i))
            end if
            idx(order(i)) = n
        end do
        labels = tmp(:n)
    end subroutine category_indices

    function empirical_joint(x,y,weights,max_cells) result(res)
        integer, intent(in) :: x(:)
        integer, intent(in) :: y(:)
        real(dp), intent(in), optional :: weights(:)
        integer(int64), intent(in), optional :: max_cells
        type(empirical_joint_results) :: res
        integer, allocatable :: ix(:),iy(:)
        integer :: i,n,nx,ny,st
        integer(int64) :: limit
        real(dp) :: scale,total
        n = size(x)
        if (n == 0 .or. n /= size(y)) then
            res%message = 'x and y must be nonempty and have the same length'
            return
        end if
        scale = 1.0_dp
        if (present(weights)) then
            if (size(weights) /= n) then
                res%message = 'weights must match observation count'
                return
            end if
            if (.not. all(ieee_is_finite(weights)) .or. any(weights < 0.0_dp)) then
                res%message = 'weights must be finite and nonnegative'
                return
            end if
            scale = maxval(weights)
            if (scale <= 0.0_dp) then
                res%message = 'at least one weight must be positive'
                return
            end if
        end if
        allocate(ix(n),iy(n))
        call category_indices(x,res%xlabels,ix)
        call category_indices(y,res%ylabels,iy)
        nx = size(res%xlabels)
        ny = size(res%ylabels)
        limit = 10000000_int64
        if (present(max_cells)) limit = max_cells
        if (int(nx,int64)*int(ny,int64) > min(limit,int(huge(1),int64))) then
            res%message = 'joint table exceeds max_cells or default integer indexing limit'
            return
        end if
        allocate(res%probabilities(ny,nx),stat=st)
        if (st /= 0) then
            res%message = 'joint table allocation failed'
            return
        end if
        res%probabilities = 0.0_dp
        do i = 1,n
            if (present(weights)) then
                res%probabilities(iy(i),ix(i)) = res%probabilities(iy(i),ix(i))+weights(i)/scale
            else
                res%probabilities(iy(i),ix(i)) = res%probabilities(iy(i),ix(i))+1.0_dp
            end if
        end do
        total = sum(res%probabilities)
        res%probabilities = res%probabilities/total
        res%px = sum(res%probabilities,dim=1)
        res%py = sum(res%probabilities,dim=2)
        res%status = 0
        res%message = 'Success'
    end function empirical_joint
end module statsmodels_infotheo
