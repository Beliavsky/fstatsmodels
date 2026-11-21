! SPDX-License-Identifier: MIT
program test_factor
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels_factor, only: factor_fit, factor_fit_corr, factor_results
    implicit none
    type(factor_results) :: pa,ml,pa_data,invalid
    integer :: n,p,k,i,j,unit,stat
    real(dp), allocatable :: x(:,:),corr(:,:),ref_pa(:),ref_comm(:),ref_eig(:),ref_ml(:)
    real(dp), allocatable :: coeff(:,:),scores(:,:),reconstructed(:,:),base(:,:),rotation(:,:),ref_rot(:,:,:)
    real(dp), allocatable :: rotation_values(:,:)
    real(dp) :: expected_obj
    logical :: ok
    open(newunit=unit,file='test/data/factor_endog.txt',status='old',action='read',iostat=stat)
    if (stat/=0) error stop 'Unable to open factor data fixture'
    read(unit,*) n,p,k
    allocate(x(n,p),corr(p,p),ref_pa(p),ref_comm(p),ref_eig(p),ref_ml(p))
    do i=1,n
        read(unit,*) x(i,:)
    end do
    close(unit)
    open(newunit=unit,file='test/data/factor_corr.txt',status='old')
    do i=1,p
        read(unit,*) corr(i,:)
    end do
    close(unit)
    open(newunit=unit,file='test/data/factor_expected.txt',status='old')
    read(unit,*) ref_pa
    read(unit,*) ref_comm
    read(unit,*) ref_eig
    read(unit,*) ref_ml
    read(unit,*) expected_obj
    close(unit)
    allocate(ref_rot(p,k,4))
    open(newunit=unit,file='test/data/factor_rotations_expected.txt',status='old')
    do j=1,4
        do i=1,p
            read(unit,*) ref_rot(i,:,j)
        end do
    end do

    pa=factor_fit_corr(corr,k,method='pa',smc=.true.,tol=1.0e-10_dp,max_iter=700)
    print *, 'PA status',pa%status,pa%message
    print *, 'PA uniq',pa%uniqueness
    if (pa%status/=0) error stop 'PA did not converge'
    call check(maxval(abs(pa%uniqueness-ref_pa))<2.0e-5_dp,'PA uniqueness')
    call check(maxval(abs(pa%communality-ref_comm))<2.0e-5_dp,'PA communalities')
    call check(maxval(abs(pa%eigenvalues-ref_eig))<2.0e-5_dp,'PA eigenvalues')
    reconstructed=pa%implied_corr()
    call check(maxval(abs(diag(reconstructed)-1.0_dp))<0.1_dp,'PA implied diagonal')
    pa_data=factor_fit(x,k,method='pa',tol=1.0e-10_dp,max_iter=700)
    call check(pa_data%status==0,'PA raw data convergence')
    call check(maxval(abs(pa_data%uniqueness-pa%uniqueness))<1.0e-10_dp,'corr/endog PA equivalence')
    call check(maxval(abs(pa_data%means))>0.01_dp,'standardization means')

    base=pa%loadings
    call pa%rotate('varimax',ok)
    call check(ok,'varimax rotation')
    call check(maxval(abs(pa%loadings-ref_rot(:,:,1)))<1.0e-4_dp,'varimax statsmodels loadings')
    reconstructed=pa%implied_corr()
    call check(maxval(abs(reconstructed-pa_data%implied_corr()))<1.0e-8_dp,'varimax model invariance')
    coeff=pa%score_coefficients('bartlett')
    call check(allocated(coeff),'Bartlett score coefficients')
    scores=pa_data%factor_scores(x,'regression')
    call check(size(scores,1)==n .and. size(scores,2)==k,'regression factor scores')
    call check(all(abs(sum(scores,dim=1))<1.0e-9_dp),'centered scores')
    rotation=pa%rotation_matrix
    call check(maxval(abs(matmul(transpose(rotation),rotation)-eye(k)))<1.0e-9_dp,'orthogonal rotation')
    call pa%rotate('quartimax',ok)
    call check(ok,'quartimax rotation')
    call check(maxval(abs(pa%loadings-ref_rot(:,:,2)))<1.0e-4_dp,'quartimax statsmodels loadings')
    call pa%rotate('equamax',ok)
    call check(ok,'equamax rotation')
    call check(maxval(abs(pa%loadings-ref_rot(:,:,3)))<1.0e-4_dp,'equamax statsmodels loadings')
    call pa%rotate('promax',ok)
    call check(ok,'promax rotation')
    call check(maxval(abs(pa%loadings-ref_rot(:,:,4)))<1.0e-4_dp,'promax default statsmodels')
    call check(maxval(abs(pa%implied_corr()-pa_data%implied_corr()))<1.0e-7_dp,'promax model invariance')
    call pa%rotate('promax',ok,promax_power=4.0_dp)
    call check(ok,'nontrivial oblique promax')
    call check(maxval(abs(pa%factor_corr-eye(k)))>1.0e-3_dp,'promax obliqueness')
    call check(maxval(abs(pa%implied_corr()-pa_data%implied_corr()))<1.0e-7_dp,'oblique model invariance')
    call pa%rotate('varimax',ok)
    coeff=pa%score_coefficients('bartlett')
    allocate(rotation_values(p,k))
    do i=1,p
        read(unit,*) rotation_values(i,:)
    end do
    call check(maxval(abs(coeff-rotation_values))<1.0e-4_dp,'statsmodels Bartlett scoring')
    coeff=pa%score_coefficients('regression')
    do i=1,p
        read(unit,*) rotation_values(i,:)
    end do
    close(unit)
    call check(maxval(abs(coeff-rotation_values))<1.0e-4_dp,'statsmodels regression scoring')
    call pa%rotate('not_a_rotation',ok)
    call check(.not.ok,'invalid rotation rejected')
    call pa%rotate('none',ok)
    call check(ok,'reset rotation')
    call check(maxval(abs(pa%loadings-base))<1.0e-12_dp,'reset original loadings')

    ml=factor_fit_corr(corr,k,method='ml',max_iter=1500,tol=1.0e-8_dp)
    print *, 'ML status',ml%status,ml%message
    print *, 'ML uniq',ml%uniqueness
    print *, 'ML obj',ml%objective, 'statsmodels ref',-expected_obj
    if (ml%status/=0) error stop 'ML did not converge'
    call check(maxval(abs(ml%uniqueness-ref_ml))<2.0e-3_dp,'ML uniqueness')
    call check(abs(ml%objective+expected_obj)<1.0e-5_dp,'ML objective')
    call check(maxval(abs(matmul(ml%loadings,transpose(ml%loadings))+diagmat(ml%uniqueness) &
                    -ml%implied_corr()))<1.0e-8_dp,'ML implied correlation')
    call check(maxval(abs(matmul(transpose(ml%loadings),spread(1.0_dp/ml%uniqueness,2,k)*ml%loadings) &
                    - diagmat(diag(matmul(transpose(ml%loadings), &
                    spread(1.0_dp/ml%uniqueness,2,k)*ml%loadings)))))<1.0e-7_dp,'ML IC3')

    invalid=factor_fit_corr(corr,k,method='bad')
    call check(invalid%status/=0,'invalid method')
    invalid=factor_fit_corr(corr,k,method='pa',max_iter=0)
    call check(invalid%status/=0,'invalid max_iter')
    corr(1,1)=2.0_dp
    invalid=factor_fit_corr(corr,k)
    call check(invalid%status/=0,'invalid correlation diagonal')
    print *, 'FACTOR PA, ML, ROTATIONS, SCORES AND INPUT CHECKS PASS'
contains
    subroutine check(yes,label)
        logical, intent(in) :: yes
        character(len=*), intent(in) :: label
        if (.not.yes) then
            print *, 'FAIL: ',label
            error stop 'factor regression test failed'
        end if
    end subroutine check
    function diag(a) result(d)
        real(dp), intent(in) :: a(:,:)
        real(dp) :: d(size(a,1))
        integer :: ix
        do ix=1,size(d)
            d(ix)=a(ix,ix)
        end do
    end function diag
    function diagmat(d) result(a)
        real(dp), intent(in) :: d(:)
        real(dp) :: a(size(d),size(d))
        integer :: ix
        a=0.0_dp
        do ix=1,size(d)
            a(ix,ix)=d(ix)
        end do
    end function diagmat
    function eye(n) result(a)
        integer, intent(in) :: n
        real(dp) :: a(n,n)
        integer :: ix
        a=0.0_dp
        do ix=1,n
            a(ix,ix)=1.0_dp
        end do
    end function eye
end program test_factor
