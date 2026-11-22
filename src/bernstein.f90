! SPDX-License-Identifier: MIT
! Bernstein-polynomial distributions on the unit interval and the unit square.
! Independent implementation of statsmodels.distributions.bernstein (0.14.6).
module statsmodels_bernstein
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: probability_tolerance=2.0e-12_dp

    public :: bernstein_evaluation_result, bernstein_uv_distribution, bernstein_bv_distribution
    public :: bernstein_uv_from_cdf, bernstein_uv_from_data
    public :: bernstein_bv_from_cdf, bernstein_bv_from_data, bernstein_bv_marginal

    type :: bernstein_evaluation_result
        real(dp), allocatable :: values(:)  !! one value for each evaluation point
        integer :: status=1                !! zero means valid result
        character(len=160) :: message='Not evaluated'
    end type bernstein_evaluation_result

    type :: bernstein_uv_distribution
        real(dp), allocatable :: cdf_grid(:)  !! (n_bins+1) CDF values, including F(0)=0
        real(dp), allocatable :: prob_grid(:) !! (n_bins) nonnegative cell probabilities
        integer :: status=1                  !! zero means successfully initialized
        character(len=160) :: message='Not initialized'
    contains
        procedure :: pdf => bernstein_uv_pdf
        procedure :: cdf => bernstein_uv_cdf
    end type bernstein_uv_distribution

    type :: bernstein_bv_distribution
        real(dp), allocatable :: cdf_grid(:,:)  !! (n1+1,n2+1) joint CDF grid
        real(dp), allocatable :: prob_grid(:,:) !! (n1,n2) joint cell probabilities
        integer :: status=1                    !! zero means successfully initialized
        character(len=160) :: message='Not initialized'
    contains
        procedure :: pdf => bernstein_bv_pdf
        procedure :: cdf => bernstein_bv_cdf
        procedure :: marginal => bernstein_bv_marginal
    end type bernstein_bv_distribution

contains

    function bernstein_uv_from_cdf(cdf_grid) result(res)
        real(dp), intent(in) :: cdf_grid(:) !! cumulative cell masses on [0,1], length >=2
        type(bernstein_uv_distribution) :: res
        integer :: n
        n=size(cdf_grid)
        res%message='The CDF grid needs at least two points'
        if (n<2) return
        res%message='CDF grid entries must be finite'
        if (.not.all(ieee_is_finite(cdf_grid))) return
        res%message='CDF grid must start at zero and end at one'
        if (abs(cdf_grid(1))>probability_tolerance .or. &
            abs(cdf_grid(n)-1.0_dp)>probability_tolerance) return
        res%message='CDF grid must be nondecreasing'
        if (any(cdf_grid(2:)-cdf_grid(:n-1)<-probability_tolerance)) return
        allocate(res%cdf_grid(n),res%prob_grid(n-1))
        res%cdf_grid=cdf_grid
        res%prob_grid=max(0.0_dp,cdf_grid(2:)-cdf_grid(:n-1))
        res%status=0
        res%message='OK'
    end function bernstein_uv_from_cdf

    function bernstein_uv_from_data(data, k_bins) result(res)
        real(dp), intent(in) :: data(:)  !! sample values in [0,1]
        integer, intent(in) :: k_bins    !! number of equal-width bins (>=1)
        type(bernstein_uv_distribution) :: res
        real(dp), allocatable :: cdf_grid(:)
        integer :: i,j
        res%message='At least one observation and one bin are required'
        if (size(data)<1 .or. k_bins<1) return
        res%message='Sample values must be finite and within [0,1]'
        if (.not.all(ieee_is_finite(data))) return
        if (any(data<0.0_dp) .or. any(data>1.0_dp)) return
        allocate(cdf_grid(k_bins+1))
        cdf_grid=0.0_dp
        do i=1,size(data)
            j=histogram_bin(data(i),k_bins)
            cdf_grid(j+1)=cdf_grid(j+1)+1.0_dp/real(size(data),dp)
        end do
        do i=2,k_bins+1
            cdf_grid(i)=cdf_grid(i)+cdf_grid(i-1)
        end do
        res=bernstein_uv_from_cdf(cdf_grid)
    end function bernstein_uv_from_data

    function bernstein_bv_from_cdf(cdf_grid) result(res)
        real(dp), intent(in) :: cdf_grid(:,:) !! joint CDF values; size at least (2,2)
        type(bernstein_bv_distribution) :: res
        real(dp), allocatable :: p(:,:)
        integer :: n1,n2,i,j
        n1=size(cdf_grid,1)
        n2=size(cdf_grid,2)
        res%message='The CDF grid needs at least two points per axis'
        if (n1<2 .or. n2<2) return
        res%message='CDF grid entries must be finite'
        if (.not.all(ieee_is_finite(cdf_grid))) return
        res%message='CDF grid must be zero on the lower edges and one at (1,1)'
        if (any(abs(cdf_grid(1,:))>probability_tolerance) .or. &
            any(abs(cdf_grid(:,1))>probability_tolerance) .or. &
            abs(cdf_grid(n1,n2)-1.0_dp)>probability_tolerance) return
        allocate(p(n1-1,n2-1))
        do j=1,n2-1
            do i=1,n1-1
                p(i,j)=cdf_grid(i+1,j+1)-cdf_grid(i,j+1)-cdf_grid(i+1,j)+cdf_grid(i,j)
            end do
        end do
        res%message='CDF grid must have nonnegative joint cell probabilities'
        if (any(p< -probability_tolerance)) return
        allocate(res%cdf_grid(n1,n2),res%prob_grid(n1-1,n2-1))
        res%cdf_grid=cdf_grid
        res%prob_grid=max(p,0.0_dp)
        res%status=0
        res%message='OK'
    end function bernstein_bv_from_cdf

    function bernstein_bv_from_data(data, k_bins) result(res)
        real(dp), intent(in) :: data(:,:) !! observations (rows), two variables (columns)
        integer, intent(in) :: k_bins(2)  !! number of equal-width bins on each axis
        type(bernstein_bv_distribution) :: res
        real(dp), allocatable :: cdf_grid(:,:)
        integer :: i,j,k
        res%message='Bivariate observations must have two columns and at least one row'
        if (size(data,2)/=2 .or. size(data,1)<1) return
        res%message='Both bin counts must be positive'
        if (any(k_bins<1)) return
        res%message='Observations must be finite and in [0,1] on both axes'
        if (.not.all(ieee_is_finite(data))) return
        if (any(data<0.0_dp) .or. any(data>1.0_dp)) return
        allocate(cdf_grid(k_bins(1)+1,k_bins(2)+1))
        cdf_grid=0.0_dp
        do k=1,size(data,1)
            i=histogram_bin(data(k,1),k_bins(1))
            j=histogram_bin(data(k,2),k_bins(2))
            cdf_grid(i+1,j+1)=cdf_grid(i+1,j+1)+1.0_dp/real(size(data,1),dp)
        end do
        do j=1,k_bins(2)+1
            do i=2,k_bins(1)+1
                cdf_grid(i,j)=cdf_grid(i,j)+cdf_grid(i-1,j)
            end do
        end do
        do i=1,k_bins(1)+1
            do j=2,k_bins(2)+1
                cdf_grid(i,j)=cdf_grid(i,j)+cdf_grid(i,j-1)
            end do
        end do
        res=bernstein_bv_from_cdf(cdf_grid)
    end function bernstein_bv_from_data

    function bernstein_bv_marginal(self, dimension) result(res)
        class(bernstein_bv_distribution), intent(in) :: self !! joint Bernstein distribution
        integer, intent(in) :: dimension                         !! marginal axis 1 or 2
        type(bernstein_uv_distribution) :: res
        res%message='The joint distribution must be initialized'
        if (self%status/=0 .or. .not.allocated(self%cdf_grid)) return
        select case(dimension)
        case(1)
            res=bernstein_uv_from_cdf(self%cdf_grid(:,size(self%cdf_grid,2)))
        case(2)
            res=bernstein_uv_from_cdf(self%cdf_grid(size(self%cdf_grid,1),:))
        case default
            res%message='Marginal dimension must be 1 or 2'
        end select
    end function bernstein_bv_marginal

    function bernstein_uv_pdf(self, x, method) result(res)
        class(bernstein_uv_distribution), intent(in) :: self !! fitted distribution
        real(dp), intent(in) :: x(:)                            !! locations in [0,1]
        character(len=*), intent(in), optional :: method        !! binom, beta or bpoly
        type(bernstein_evaluation_result) :: res
        real(dp), allocatable :: basis(:)
        integer :: i,n
        call validate_queries(x,res)
        if (res%status/=0) return
        res%status=1
        res%message='Distribution must be initialized'
        if (self%status/=0 .or. .not.allocated(self%prob_grid)) return
        res%message='Method must be binom, beta or bpoly'
        if (present(method)) then
            select case(trim(lowercase(method)))
            case('binom','beta','bpoly')
            case default
                return
            end select
        end if
        n=size(self%prob_grid)
        allocate(basis(n))
        do i=1,size(x)
            call binomial_basis(n-1,x(i),basis)
            res%values(i)=real(n,dp)*dot_product(self%prob_grid,basis)
        end do
        res%status=0
        res%message='OK'
    end function bernstein_uv_pdf

    function bernstein_uv_cdf(self, x, method) result(res)
        class(bernstein_uv_distribution), intent(in) :: self !! fitted distribution
        real(dp), intent(in) :: x(:)                            !! locations in [0,1]
        character(len=*), intent(in), optional :: method        !! binom, beta or bpoly
        type(bernstein_evaluation_result) :: res
        real(dp), allocatable :: basis(:)
        integer :: i,n
        call validate_queries(x,res)
        if (res%status/=0) return
        res%status=1
        res%message='Distribution must be initialized'
        if (self%status/=0 .or. .not.allocated(self%cdf_grid)) return
        res%message='Method must be binom, beta or bpoly'
        if (present(method)) then
            select case(trim(lowercase(method)))
            case('binom','beta','bpoly')
            case default
                return
            end select
        end if
        n=size(self%cdf_grid)-1
        allocate(basis(n+1))
        do i=1,size(x)
            call binomial_basis(n,x(i),basis)
            res%values(i)=dot_product(self%cdf_grid,basis)
        end do
        res%status=0
        res%message='OK'
    end function bernstein_uv_cdf

    function bernstein_bv_pdf(self, x) result(res)
        class(bernstein_bv_distribution), intent(in) :: self !! bivariate distribution
        real(dp), intent(in) :: x(:,:)                         !! locations (npoints,2)
        type(bernstein_evaluation_result) :: res
        real(dp), allocatable :: b1(:),b2(:)
        integer :: i,j,k,n1,n2
        call validate_bivariate_queries(x,res)
        if (res%status/=0) return
        res%status=1
        res%message='Distribution must be initialized'
        if (self%status/=0 .or. .not.allocated(self%prob_grid)) return
        n1=size(self%prob_grid,1)
        n2=size(self%prob_grid,2)
        allocate(b1(n1),b2(n2))
        do k=1,size(x,1)
            call binomial_basis(n1-1,x(k,1),b1)
            call binomial_basis(n2-1,x(k,2),b2)
            do j=1,n2
                do i=1,n1
                    res%values(k)=res%values(k)+b1(i)*b2(j)*self%prob_grid(i,j)
                end do
            end do
            res%values(k)=real(n1,dp)*real(n2,dp)*res%values(k)
        end do
        res%status=0
        res%message='OK'
    end function bernstein_bv_pdf

    function bernstein_bv_cdf(self, x) result(res)
        class(bernstein_bv_distribution), intent(in) :: self !! bivariate distribution
        real(dp), intent(in) :: x(:,:)                         !! locations (npoints,2)
        type(bernstein_evaluation_result) :: res
        real(dp), allocatable :: b1(:),b2(:)
        integer :: i,j,k,n1,n2
        call validate_bivariate_queries(x,res)
        if (res%status/=0) return
        res%status=1
        res%message='Distribution must be initialized'
        if (self%status/=0 .or. .not.allocated(self%cdf_grid)) return
        n1=size(self%cdf_grid,1)-1
        n2=size(self%cdf_grid,2)-1
        allocate(b1(n1+1),b2(n2+1))
        do k=1,size(x,1)
            call binomial_basis(n1,x(k,1),b1)
            call binomial_basis(n2,x(k,2),b2)
            do j=1,n2+1
                do i=1,n1+1
                    res%values(k)=res%values(k)+b1(i)*b2(j)*self%cdf_grid(i,j)
                end do
            end do
        end do
        res%status=0
        res%message='OK'
    end function bernstein_bv_cdf

    subroutine validate_queries(x,res)
        real(dp), intent(in) :: x(:)                      !! evaluation grid
        type(bernstein_evaluation_result), intent(out) :: res !! result and validation message
        res%message='Evaluation points must be finite and in [0,1]'
        if (.not.all(ieee_is_finite(x))) return
        if (any(x<0.0_dp) .or. any(x>1.0_dp)) return
        allocate(res%values(size(x)))
        res%values=0.0_dp
        res%status=0
    end subroutine validate_queries

    subroutine validate_bivariate_queries(x,res)
        real(dp), intent(in) :: x(:,:)                      !! evaluation points (npoints,2)
        type(bernstein_evaluation_result), intent(out) :: res !! result and validation message
        res%message='Bivariate evaluation points must have two columns'
        if (size(x,2)/=2) return
        res%message='Evaluation points must be finite and in [0,1]'
        if (.not.all(ieee_is_finite(x))) return
        if (any(x<0.0_dp) .or. any(x>1.0_dp)) return
        allocate(res%values(size(x,1)))
        res%values=0.0_dp
        res%status=0
    end subroutine validate_bivariate_queries

    ! Centered and normalized Binomial(n,x) weights. The modal recurrence
    ! avoids underflow of (1-x)**n for large n and interior points.
    subroutine binomial_basis(n,x,basis)
        integer, intent(in) :: n         !! polynomial degree >=0
        real(dp), intent(in) :: x        !! evaluation coordinate in [0,1]
        real(dp), intent(out) :: basis(:) !! weights in increasing polynomial order (n+1)
        integer :: i,m
        real(dp) :: ratio,sum_basis
        basis=0.0_dp
        if (x<=0.0_dp) then
            basis(1)=1.0_dp
        else if (x>=1.0_dp) then
            basis(n+1)=1.0_dp
        else
            m=min(n,int(real(n+1,dp)*x))
            basis(m+1)=1.0_dp
            ratio=(1.0_dp-x)/x
            do i=m,1,-1
                basis(i)=basis(i+1)*real(i,dp)/real(n-i+1,dp)*ratio
            end do
            ratio=x/(1.0_dp-x)
            do i=m+2,n+1
                basis(i)=basis(i-1)*real(n-i+2,dp)/real(i-1,dp)*ratio
            end do
            sum_basis=sum(basis)
            basis=basis/sum_basis
        end if
    end subroutine binomial_basis

    ! Reproduce numpy.histogramdd edges linspace(-1/k,1,k+2) in
    ! statsmodels 0.14.6, including floating-point rounding at grid knots.
    pure integer function histogram_bin(value,k_bins) result(bin)
        real(dp), intent(in) :: value !! observation on the closed unit interval
        integer, intent(in) :: k_bins !! number of bins after the initial padding cell
        real(dp) :: start,step,upper
        integer :: i
        start=-1.0_dp/real(k_bins,dp)
        step=(1.0_dp-start)/real(k_bins+1,dp)
        bin=k_bins
        do i=1,k_bins-1
            upper=start+real(i+1,dp)*step
            if (value<upper) then
                bin=i
                return
            end if
        end do
    end function histogram_bin

    pure function lowercase(s) result(t)
        character(len=*), intent(in) :: s !! input ASCII string
        character(len=len(s)) :: t
        integer :: i,j
        t=s
        do i=1,len(s)
            j=iachar(t(i:i))
            if (j>=iachar('A') .and. j<=iachar('Z')) t(i:i)=achar(j+32)
        end do
    end function lowercase

end module statsmodels_bernstein
