program survdiff_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : survdiff, survdiff_results
    implicit none
    real(dp) :: time(12)=[1.0_dp,3.0_dp,4.0_dp,2.0_dp,4.0_dp,6.0_dp, &
                         2.0_dp,5.0_dp,7.0_dp,3.0_dp,5.0_dp,8.0_dp]
    integer :: event(12)=[1,1,0,1,0,1,1,1,0,1,1,0]
    integer :: group(12)=[1,2,3,1,2,3,1,2,3,1,2,3]
    integer :: strata(12)=[1,1,1,1,1,1,2,2,2,2,2,2]
    character(len=7), parameter :: methods(4)=[character(len=7)::'logrank','gb','tw','fh']
    type(survdiff_results) :: fit
    integer :: i
    print '(a)', 'Stratified three-group survival comparisons:'
    do i=1,size(methods)
        if (methods(i)=='fh') then
            fit=survdiff(time,event,group,strata=strata,weight_type=methods(i),fh_p=1.0_dp)
        else
            fit=survdiff(time,event,group,strata=strata,weight_type=methods(i))
        end if
        if (fit%status/=0) then
            print *, trim(fit%message)
            error stop 'Survival comparison failed'
        end if
        print '(a7,a,f10.5,a,i0,a,es13.5)', methods(i),': chi-square=',fit%chisq,', df=',fit%df,', p=',fit%pvalue
    end do
end program survdiff_example
