! SPDX-License-Identifier: MIT
program test_ordered_marginal_effects
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: ordered_fit, ordered_results, ordered_marginal_effects, ordered_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64
    type(ordered_results) :: fit
    type(ordered_marginal_effects_results) :: me, ext
    real(dp), allocatable :: x(:,:), custom(:,:), theta(:), cov(:,:), avg(:,:), jac(:,:), cv(:,:), &
        se(:,:), z(:,:), pv(:,:), lo(:,:), hi(:,:), obs(:,:,:)
    integer, allocatable :: y(:)
    integer :: u, nd, ds, n, k, j, m, d, nc, ic, idum, icount, ncustom, neval, checks, cases, ios, v, c
    real(dp) :: alpha, maxerr, fiterr, err
    character(len=8) :: link, at
    character(len=4) :: method
    character(len=512) :: path
    logical :: dummy, counts
    path='test/fixtures/ordered_marginal_effects_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open ordered marginal-effects reference fixture'
    read(u,*) nd
    checks=0; cases=0; maxerr=0.0_dp; fiterr=0.0_dp
    do ds=1,nd
        read(u,*) n,k,j,nc,link
        m=k+j-1; d=k*j
        allocate(y(n),x(n,k),theta(m),cov(m,m),avg(k,j),jac(d,m),cv(d,d), &
            se(k,j),z(k,j),pv(k,j),lo(k,j),hi(k,j))
        read(u,*) y
        read(u,*) x
        read(u,*) theta
        read(u,*) cov
        fit=ordered_fit(y,x,link)
        if (fit%status/=0) then
            print *, 'Fit',ds,trim(fit%message),fit%gradient_inf_norm
            error stop 'Ordered fit failed'
        end if
        if (.not.allocated(fit%exog)) error stop 'Fit must retain training design'
        err=maxval(abs(fit%params-theta)/max(1.0_dp,abs(theta)))
        if (err>2.0e-6_dp) then
            print *, 'Fit error', ds,err
            error stop 'MLE reference disagreement'
        end if
        do ic=1,nc
            read(u,*) at,method,idum,icount,ncustom,neval,alpha
            dummy=idum/=0; counts=icount/=0
            if (ncustom>0) then
                allocate(custom(ncustom,k)); read(u,*) custom
                me=ordered_marginal_effects(theta,x,link,cov_params=cov,at=at,method=method, &
                    dummy=dummy,count=counts,atexog=custom,alpha=alpha)
                deallocate(custom)
            else
                me=ordered_marginal_effects(theta,x,link,cov_params=cov,at=at,method=method, &
                    dummy=dummy,count=counts,alpha=alpha)
            end if
            if (me%status/=0) then
                print *, ds,ic,at,method,trim(me%message)
                error stop 'Marginal effects failed'
            end if
            if (me%n_eval/=neval.or.me%n_categories/=j) error stop 'Evaluation shape metadata'
            if (any(me%regressor_index/=[1,2,3])) error stop 'Regressor indices'
            if (any(me%regressor_type/=[0,idum,2*icount])) error stop 'Regressor types'
            if (at=='all') then
                allocate(obs(neval,k,j)); read(u,*) obs
                if (me%has_inference.or.allocated(me%margeff)) error stop 'at=all inference'
                if (any(shape(me%margeff_obs)/=shape(obs))) error stop 'Observation-specific shape'
                call check(reshape(me%margeff_obs,[size(obs)]),reshape(obs,[size(obs)]),'per observation')
                if (method(:1)=='d') then
                    if (maxval(abs(sum(me%margeff_obs,dim=3)))>1.0e-12_dp) error stop 'Effects must sum to zero'
                end if
                deallocate(obs)
            else
                read(u,*) avg
                read(u,*) jac
                read(u,*) cv
                read(u,*) se
                read(u,*) z
                read(u,*) pv
                read(u,*) lo
                read(u,*) hi
                if (.not.me%has_inference) error stop 'Expected delta-method inference'
                call check(reshape(me%margeff,[d]),reshape(avg,[d]),'mean effect')
                call check(reshape(me%jacobian,[d*m]),reshape(jac,[d*m]),'Jacobian')
                call check(reshape(me%margeff_cov,[d*d]),reshape(cv,[d*d]),'covariance')
                call check(reshape(me%margeff_se,[d]),reshape(se,[d]),'SE')
                call check(reshape(me%lower,[d]),reshape(lo,[d]),'lower')
                call check(reshape(me%upper,[d]),reshape(hi,[d]),'upper')
                do c=1,j
                    do v=1,k
                        if (se(v,c)==0.0_dp) then
                            if (.not.ieee_is_nan(me%zvalues(v,c)).or..not.ieee_is_nan(me%pvalues(v,c))) &
                                error stop 'Zero-variance inference must be undefined'
                        else
                            call check([me%zvalues(v,c)],[z(v,c)],'z statistic')
                            call check([me%pvalues(v,c)],[pv(v,c)],'p value')
                        end if
                    end do
                end do
                if (method(:1)=='d') then
                    if (maxval(abs(sum(me%margeff,dim=2)))>1.0e-12_dp) error stop 'Effects must sum to zero'
                end if
                if (ic==1) then
                    ext=fit%get_margeff()
                    if (ext%status/=0.or..not.ext%has_inference) error stop 'Fitted method failure'
                    err=maxval(abs(ext%margeff-avg)/max(1.0_dp,abs(avg)))
                    fiterr=max(fiterr,err)
                    if (err>2.0e-6_dp) error stop 'Fitted marginal effects differ'
                    ! Python's ordered fit uses numerical observed information.
                    if (maxval(abs(ext%margeff_se-se))>2.0e-5_dp) error stop 'Fitted marginal SE differs'
                end if
            end if
            cases=cases+1
        end do
        deallocate(y,x,theta,cov,avg,jac,cv,se,z,pv,lo,hi)
    end do
    close(u)
    call edge_cases()
    print *, 'test_ordered_marginal_effects: PASS', cases,' cases;',checks,' numerical checks'
    print *, 'Maximum scaled reference error:',maxerr,' fitted effect error:',fiterr
contains
    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(actual)/=size(expected)) error stop 'Unexpected result shape'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite result'
        e=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        maxerr=max(maxerr,e); checks=checks+size(actual)
        if (e>5.0e-9_dp) then
            print *, 'Mismatch: ',ds,ic,trim(label),e
            error stop 'Ordered marginal-effects reference mismatch'
        end if
    end subroutine check

    subroutine edge_cases()
        type(ordered_marginal_effects_results) :: res
        real(dp) :: design(2,1), eval(1,1), design2(2,2), eval2(1,2), expected
        design(:,1)=[-1.0_dp,1.0_dp]; eval=40.0_dp
        res=ordered_marginal_effects([1.0_dp,0.0_dp],design,'probit',method='eydx',atexog=eval)
        if (res%status/=0.or.res%has_inference) error stop 'Tail point estimates failed'
        ! High precision: phi(40)/Phi(-40) = 40.024968847207263723...
        call check([res%margeff(1,1)],[-40.024968847207264_dp],'lower probit tail')
        if (abs(res%jacobian(1,2)-0.9993773316214086_dp)>1.0e-7_dp) error stop 'Extreme probit cut gradient'
        eval=10000.0_dp
        res=ordered_marginal_effects([1.0_dp,0.0_dp,0.0_dp],design,'probit',method='eydx',atexog=eval)
        if (res%status/=0) error stop 'Remote normal interval failed'
        call check([res%margeff(1,1)],[-10000.000099999998_dp],'remote outer normal tail')
        call check([res%jacobian(1,2)],[0.9999999900000006_dp],'remote outer gradient')
        call check([res%margeff(1,2)],[-9999.000100009999_dp],'remote interior normal tail')
        call check([res%jacobian(2,2),res%jacobian(2,3)], &
            [0.9999999899980003_dp,0.9999999899980003_dp],'remote interior gradient')
        eval=-10000.0_dp
        res=ordered_marginal_effects([1.0_dp,-1.0_dp,0.0_dp],design,'probit',method='eydx',atexog=eval)
        if (res%status/=0) error stop 'Remote upper normal interval failed'
        call check([res%margeff(1,2)],[9999.000100009999_dp],'remote upper interior tail')
        call check([res%jacobian(2,2)],[0.9999999899980003_dp],'remote upper interior gradient')
        eval=40.0_dp
        res=ordered_marginal_effects([1.0_dp,0.0_dp],design,'logit',method='eydx',atexog=eval)
        call check([res%margeff(1,1)],[-1.0_dp],'logit tail')
        design2(:,1)=[0.0_dp,1.0_dp]; design2(:,2)=[-1.0_dp,1.0_dp]; eval2(1,:)=[0.0_dp,100.0_dp]
        res=ordered_marginal_effects([1.0_dp,1.0_dp,0.0_dp],design2,'logit',dummy=.true.,atexog=eval2)
        if (res%status/=0) error stop 'Logit discrete tail failure'
        expected=exp(-100.0_dp)*(1.0_dp-exp(-1.0_dp))
        if (abs(res%margeff(1,2)/expected-1.0_dp)>1.0e-12_dp) error stop 'Lost tiny dominant-category contrast'
        eval=0.0_dp
        res=ordered_marginal_effects([1.0_dp,0.0_dp,log(1.0e-12_dp)],design,'logit',method='eydx',atexog=eval)
        if (res%status/=0) error stop 'Nearly coincident logistic cutpoints'
        call check([res%margeff(1,2)],[2.5e-13_dp],'narrow logistic interval')
        call check([res%jacobian(2,2)],[0.5_dp],'narrow logistic interval gradient')
        res=ordered_marginal_effects([1.0_dp,0.0_dp],design,'logit',at='unknown')
        if (res%status==0) error stop 'Unknown evaluation accepted'
        res=ordered_marginal_effects([1.0_dp,0.0_dp],design,'bad')
        if (res%status==0) error stop 'Unknown link accepted'
        res=ordered_marginal_effects([1.0_dp,0.0_dp],design,'logit',cov_params=reshape([1.0_dp],[1,1]))
        if (res%status==0) error stop 'Wrong covariance shape accepted'
    end subroutine edge_cases
end program test_ordered_marginal_effects
