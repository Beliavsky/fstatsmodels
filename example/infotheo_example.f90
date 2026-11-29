! SPDX-License-Identifier: MIT
program infotheo_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : shannonentropy, renyientropy, tsallisentropy, mutualinfo, &
        condentropy, discretize, empirical_joint, empirical_joint_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(12), y(12)
    integer, allocatable :: xb(:), yb(:)
    type(empirical_joint_results) :: joint

    x = [1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp,9.0_dp,10.0_dp,11.0_dp,12.0_dp]
    y = (x-6.5_dp)**2
    xb = discretize(x,method='ef',nbins=3)
    yb = discretize(y,method='ef',nbins=3)
    joint = empirical_joint(xb,yb)
    if (joint%status /= 0) error stop 'empirical joint distribution failed'
    print '(a,f12.6)', 'Shannon entropy H(X): ', shannonentropy(joint%px)
    print '(a,f12.6)', 'Renyi collision entropy H2(X): ', renyientropy(joint%px,alpha=2.0_dp)
    print '(a,f12.6)', 'Tsallis entropy T2(X): ', tsallisentropy(joint%px,alpha=2.0_dp)
    print '(a,f12.6)', 'Conditional entropy H(X|Y): ', condentropy(joint%probabilities)
    print '(a,f12.6)', 'Mutual information I(X;Y): ', mutualinfo(joint%probabilities)
end program infotheo_example
