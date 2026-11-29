! SPDX-License-Identifier: MIT
program test_empirical_histogram
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : empiricalcdf, plotting_positions, plotting_positions_w1d, meppf, &
        quantiles, scoreatpercentile, percentileofscore, edf_normal_inverse_transformed, &
        histogram_distribution, histdist, histdist_from_counts, optimize_binning
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: methods(7)=[character(len=12):: &
        'Hazen','Weibull','California','Chegodayev','Cunnane','Gringorten','Blom']
    integer :: u,nr,nh,k,n,im,np,nq,fd,sc,checks,i
    real(dp) :: a,b,maxerr,nan
    real(dp), allocatable :: x(:),w(:),p(:),q(:),pos(:),z(:),qr(:),pct(:),wp(:),wn(:), &
        edges(:),counts(:),pdf(:),cdf(:),sf(:),ppf(:),isf(:),draw(:)
    real(dp) :: mat(3,2),v(3),big
    type(histogram_distribution) :: h,h2
    character(len=512) :: path
    path='test/fixtures/empirical_histogram_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nr,nh
    checks=0; maxerr=0.0_dp
    do k=1,nr
        read(u,*) n,im,a,b,np,nq,fd,sc
        allocate(x(n),w(n),p(np),q(nq),pos(n),z(n),qr(np),pct(nq),wp(n),wn(n))
        read(u,*) x
        read(u,*) w
        read(u,*) p
        read(u,*) q
        read(u,*) pos
        read(u,*) z
        read(u,*) qr
        read(u,*) pct
        read(u,*) wp
        read(u,*) wn
        call check(empiricalcdf(x,methods(im)),pos,'empiricalcdf')
        call check(plotting_positions(x,a,b),pos,'plotting positions')
        call check(edf_normal_inverse_transformed(x),z,'normal scores')
        call check(quantiles(x,p,a,b),qr,'quantiles')
        call check(scoreatpercentile(x,100.0_dp*p,methods(im)),qr,'score at percentile')
        call check(percentileofscore(x,q,methods(im)),pct,'percentile of score')
        call check(plotting_positions_w1d(x,w,a,b),wp,'weighted positions')
        call check(plotting_positions_w1d(x,w,a,b,'normed'),wn,'normalized weighted positions')
        if (optimize_binning(x,'freedman')/=fd) then
            print *, 'FD mismatch',k,n,fd,optimize_binning(x,'freedman')
            error stop 1
        end if
        if (optimize_binning(x,'scott')/=sc) error stop 'Scott count'
        checks=checks+2
        deallocate(x,w,p,q,pos,z,qr,pct,wp,wn)
    end do
    do k=1,nh
        read(u,*) n,nq,np
        allocate(edges(n+1),counts(n),x(nq),p(np),pdf(nq),cdf(nq),sf(nq),ppf(np),isf(np))
        read(u,*) edges
        read(u,*) counts
        read(u,*) x
        read(u,*) p
        read(u,*) pdf
        read(u,*) cdf
        read(u,*) sf
        read(u,*) ppf
        read(u,*) isf
        h=histdist_from_counts(edges,counts)
        if (h%status/=0) error stop 'Histogram constructor'
        call check(h%pdf(x),pdf,'hist PDF')
        call check(h%cdf(x),cdf,'hist CDF')
        call check(h%sf(x),sf,'hist SF')
        call check(h%ppf(p),ppf,'hist PPF')
        call check(h%isf(p),isf,'hist ISF')
        call check(h%probabilities(),counts/sum(counts),'hist probabilities')
        call check(h%bin_edges(),edges,'hist edges')
        h2=histdist((edges(:n)+edges(2:))/2,edges=edges,weights=counts)
        if (h2%status/=0) error stop 'Sample histogram constructor'
        call check(h2%probabilities(),counts/sum(counts),'sample histogram probabilities')
        deallocate(edges,counts,x,p,pdf,cdf,sf,ppf,isf)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    v=[3.0_dp,nan,1.0_dp]
    if (.not.all(ieee_is_nan(plotting_positions(v)))) error stop 'NaN rejection'
    pos=plotting_positions(v,masknan=.true.)
    if (.not.ieee_is_nan(pos(2))) error stop 'NaN propagation'
    call check(pos([1,3]),[1.6_dp/2.2_dp,0.6_dp/2.2_dp],'masked ranks')
    call check(quantiles(v,[0.0_dp,0.5_dp,1.0_dp],masknan=.true.),[1.0_dp,2.0_dp,3.0_dp],'masked quantile')
    call check(quantiles([1.0_dp,2.0_dp,3.0_dp],[0.0_dp,1.0_dp],limit=[1.0_dp,3.0_dp]), &
        [2.0_dp,2.0_dp],'exclusive limits')
    mat=reshape([3.0_dp,1.0_dp,2.0_dp,4.0_dp,8.0_dp,5.0_dp],[3,2])
    do i=1,2
        call check(meppf(mat(:,i)),plotting_positions(mat(:,i)),'alias')
    end do
    call check(reshape(plotting_positions(mat,axis=1),[6]), &
        [2.6_dp,0.6_dp,1.6_dp,0.6_dp,2.6_dp,1.6_dp]/3.2_dp,'matrix columns')
    call check(reshape(plotting_positions(mat,axis=2),[6]), &
        [0.6_dp,0.6_dp,0.6_dp,1.6_dp,1.6_dp,1.6_dp]/2.2_dp,'matrix rows')
    call check(reshape(quantiles(mat,[0.5_dp],axis=1),[2]),[2.0_dp,5.0_dp],'matrix quantile columns')
    call check(reshape(quantiles(mat,[0.5_dp],axis=2),[3]),[3.5_dp,4.5_dp,3.5_dp],'matrix quantile rows')
    call check(reshape(edf_normal_inverse_transformed(mat,axis=2),[6]), &
        [-0.589455797849778_dp,-0.589455797849778_dp,-0.589455797849778_dp, &
          0.589455797849778_dp,0.589455797849778_dp,0.589455797849778_dp],'matrix normal scores')
    call check(plotting_positions([2.0_dp,1.0_dp,2.0_dp],ties='ordinal'), &
        [1.6_dp,0.6_dp,2.6_dp]/3.2_dp,'ordinal ties')
    call check(plotting_positions([2.0_dp,1.0_dp,2.0_dp],ties='min'), &
        [1.6_dp,0.6_dp,1.6_dp]/3.2_dp,'minimum ties')
    call check(plotting_positions([2.0_dp,1.0_dp,2.0_dp],ties='max'), &
        [2.6_dp,0.6_dp,2.6_dp]/3.2_dp,'maximum ties')
    h=histdist_from_counts([0.0_dp,1.0_dp,2.0_dp,3.0_dp],[1.0_dp,0.0_dp,1.0_dp])
    call check([h%ppf(0.5_dp),h%isf(0.5_dp)],[1.0_dp,1.0_dp],'flat CDF crossing')
    h=histdist_from_counts([0.0_dp,1.0_dp,2.0_dp],[1.0_dp,1.0e-300_dp])
    if (abs(h%sf(1.5_dp)/5.0e-301_dp-1.0_dp)>1.0e-14_dp) error stop 'Small survival mass'
    call check([h%isf(5.0e-301_dp)],[1.5_dp],'small ISF')
    big=huge(1.0_dp)*0.8_dp
    h=histdist_from_counts([-big,big],[1.0_dp])
    call check([h%cdf(0.0_dp),h%sf(0.0_dp),h%ppf(0.5_dp)],[0.5_dp,0.5_dp,0.0_dp],'wide interval')
    call check(quantiles([-big,big],[0.5_dp]),[0.0_dp],'wide quantile')
    h=histdist([3.0_dp,3.0_dp,3.0_dp])
    if (h%status/=0 .or. size(h%probabilities())/=1) error stop 'Constant data'
    h=histdist([0.0_dp,1.0_dp,2.0_dp,3.0_dp],edges=[0.0_dp,1.0_dp,3.0_dp])
    call check(h%probabilities(),[0.25_dp,0.75_dp],'endpoint histogram')
    h=histdist([1.0_dp,2.0_dp],edges=[0.0_dp,1.5_dp])
    if (h%status==0) error stop 'Out of range histogram data'
    h=histdist_from_counts([0.0_dp,0.0_dp],[1.0_dp])
    if (h%status==0) error stop 'Invalid histogram edges'
    h=histdist_from_counts([0.0_dp,1.0_dp],[0.0_dp])
    if (h%status==0) error stop 'Zero histogram mass'
    h=histdist_from_counts([0.0_dp,1.0_dp,2.0_dp],[1.0_dp,3.0_dp])
    call random_seed(size=n); block
        integer :: seed(n)
        seed=310; call random_seed(put=seed)
    end block
    draw=h%rvs(100000)
    if (abs(real(count(draw<1.0_dp),dp)/size(draw)-0.25_dp)>0.01_dp) error stop 'Random bin frequencies'
    if (any(draw<0.0_dp) .or. any(draw>2.0_dp)) error stop 'Random support'
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nr,' rank cases, ',nh,' histograms, ',checks, &
        ' scalar checks; maximum scaled error ',maxerr
contains
    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'Shape mismatch'
        if (any(.not.ieee_is_finite(actual))) then
            print *, 'Nonfinite ',label,k
            error stop 1
        end if
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err); checks=checks+size(actual)
        if (err>5.0e-12_dp) then
            print *, 'Mismatch ',label,k,err
            print *, actual
            print *, expected
            error stop 1
        end if
    end subroutine
end program test_empirical_histogram
