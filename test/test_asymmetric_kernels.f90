program test_asymmetric_kernels
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : asymmetric_kernel_result, pdf_kernel_asym, cdf_kernel_asym, &
        kernel_pdf_gamma, kernel_cdf_gamma, kernel_pdf_beta, kernel_cdf_beta
    implicit none
    integer, parameter :: dp = real64
    type(asymmetric_kernel_result) :: density, cdf
    real(dp), allocatable :: sample(:), x(:), weight(:), ref_pdf(:), ref_cdf(:)
    real(dp) :: bw, scaled, maxerr, total
    integer :: u, ncase, icase, n, m, weighted, i, ncheck
    character(len=24) :: family

    open(newunit=u,file='test/data/asymmetric_kernels_reference.txt',action='read',status='old')
    read(u,*) ncase
    ncheck=0
    maxerr=0.0_dp
    do icase=1,ncase
        read(u,*) family,n,m,bw,weighted
        allocate(sample(n),x(m),ref_pdf(m),ref_cdf(m))
        read(u,*) sample
        read(u,*) x
        if (weighted==1) then
            allocate(weight(n))
            read(u,*) weight
            density=pdf_kernel_asym(x,sample,bw,trim(family),weight)
            cdf=cdf_kernel_asym(x,sample,bw,trim(family),weight)
        else
            density=pdf_kernel_asym(x,sample,bw,trim(family))
            cdf=cdf_kernel_asym(x,sample,bw,trim(family))
        end if
        read(u,*) ref_pdf
        read(u,*) ref_cdf
        if (density%status/=0 .or. cdf%status/=0) then
            print *, 'Case ',icase,trim(family), 'PDF/CDF status',density%status,cdf%status
            print *, trim(density%message), trim(cdf%message)
            error stop 'Asymmetric kernel evaluation failed'
        end if
        do i=1,m
            scaled=abs(density%values(i)-ref_pdf(i))/max(1.0_dp,abs(ref_pdf(i)))
            maxerr=max(maxerr,scaled)
            if (scaled>5.0e-10_dp) then
                print *, 'Density mismatch',icase,trim(family),i,density%values(i),ref_pdf(i),scaled
                error stop 'Asymmetric kernel PDF mismatch'
            end if
            scaled=abs(cdf%values(i)-ref_cdf(i))/max(1.0_dp,abs(ref_cdf(i)))
            maxerr=max(maxerr,scaled)
            if (scaled>5.0e-10_dp) then
                print *, 'CDF mismatch',icase,trim(family),i,cdf%values(i),ref_cdf(i),scaled
                error stop 'Asymmetric kernel CDF mismatch'
            end if
            ncheck=ncheck+2
        end do
        if (allocated(weight)) deallocate(weight)
        deallocate(sample,x,ref_pdf,ref_cdf)
    end do
    close(u)

    density=pdf_kernel_asym([1.0_dp], [1.0_dp], -0.1_dp, 'gamma')
    if (density%status==0) error stop 'Missing invalid bandwidth check'
    density=pdf_kernel_asym([1.0_dp], [1.0_dp], 0.2_dp, 'unknown')
    if (density%status==0) error stop 'Missing invalid kernel check'
    density=pdf_kernel_asym([1.0_dp], [1.0_dp], 0.2_dp, 'gamma', [1.0_dp,1.0_dp])
    if (density%status==0) error stop 'Missing weights shape check'
    density=pdf_kernel_asym([0.4_dp], [1.1_dp], 0.1_dp, 'beta')
    if (density%status==0) error stop 'Missing beta domain check'
    density=pdf_kernel_asym([0.1_dp], [1.0_dp], 0.2_dp, 'recipinvgauss')
    if (density%status==0) error stop 'Missing reciprocal IG domain check'
    density=pdf_kernel_asym([0.4_dp], [1.0_dp], 0.2_dp, 'gamma', [-1.0_dp])
    if (density%status==0) error stop 'Missing nonnegative weights check'
    density=pdf_kernel_asym([0.4_dp], [1.0_dp], 0.2_dp, 'gamma', [0.5_dp])
    if (density%status/=0) error stop 'Positive weight failed'
    if (abs(density%values(1)-0.5_dp*kernel_pdf_gamma(0.4_dp,1.0_dp,0.2_dp))>1.0e-12_dp) &
        error stop 'Scalar gamma wrapper failed'
    cdf=cdf_kernel_asym([0.4_dp], [1.0_dp], 0.2_dp, 'gamma')
    if (abs(cdf%values(1)-kernel_cdf_gamma(0.4_dp,1.0_dp,0.2_dp))>1.0e-12_dp) &
        error stop 'Scalar gamma CDF wrapper failed'
    density=pdf_kernel_asym([0.4_dp], [0.2_dp], 0.1_dp, 'beta')
    if (abs(density%values(1)-kernel_pdf_beta(0.4_dp,0.2_dp,0.1_dp))>1.0e-12_dp) &
        error stop 'Scalar beta wrapper failed'
    cdf=cdf_kernel_asym([0.4_dp], [0.2_dp], 0.1_dp, 'beta')
    if (abs(cdf%values(1)-kernel_cdf_beta(0.4_dp,0.2_dp,0.1_dp))>1.0e-12_dp) &
        error stop 'Scalar beta CDF wrapper failed'
    ncheck=ncheck+10
    print '(a,i0,a,i0,a,es12.4)', 'Asymmetric kernels: ',ncase,' cases, ',ncheck, &
        ' checks passed; maximum scaled error ',maxerr
end program test_asymmetric_kernels
