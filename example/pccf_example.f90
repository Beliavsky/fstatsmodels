program pccf_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : pccf, pccf_result, pccf_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=120
    integer :: i
    real(dp) :: x(n), y(n)
    real(dp), allocatable :: corr(:), intervals(:,:)
    type(pccf_results) :: adjusted
    do i=1,n
        x(i)=sin(0.42_dp*real(i,dp))+0.3_dp*cos(1.17_dp*real(i,dp))
        y(i)=0.55_dp*sin(0.42_dp*real(i-1,dp))+ &
            0.12_dp*cos(0.69_dp*real(i,dp))
    end do
    corr=pccf(x,y,nlags=5,alpha=0.05_dp,confint=intervals)
    adjusted=pccf_result(x,y,nlags=5,method='yw')
    print '(a)', 'lag   ywm pccf    95% lower    95% upper    yw adjusted'
    do i=1,5
        print '(i3,4f13.6)', i,corr(i),intervals(i,1),intervals(i,2),adjusted%values(i)
    end do
end program pccf_example
