! SPDX-License-Identifier: MIT
program test_subset_multicomp
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : homogeneous_subsets, stepdown, range_stepdown, subset_comparison_results, &
        set_partition, set_remove_subs, subset_partition_results, compact_group_labels, compact_group_results, &
        subset_success, subset_invalid, subset_budget
    implicit none
    integer, parameter :: dp=real64
    type(subset_comparison_results) :: out,other
    type(subset_partition_results) :: part
    type(compact_group_results) :: labels
    real(dp), allocatable :: vals(:),matrix(:,:),critical(:)
    integer, allocatable :: counts(:),order(:),rej(:,:),tested(:,:),accept(:),selected(:),group(:),maximal(:)
    logical, allocatable :: reduced(:,:)
    real(dp) :: mse,alpha,df,max_error,nan,err
    integer :: u,ncase,ngraph,c,kind,n,visits,conflicts,na,np,nm,i,j,k,checks,range_cases,conflict_cases
    character(len=512) :: path
    path='test/fixtures/subset_multicomp_reference.dat'
    if(command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase,ngraph
    checks=0; max_error=0.0_dp; range_cases=0; conflict_cases=0
    do c=1,ncase
        read(u,*) kind,n,visits,conflicts,na,np,nm
        allocate(vals(n),matrix(n,n),critical(n),counts(n),order(n),rej(n,n),tested(n,n), &
            accept(na),selected(np),group(n),maximal(nm))
        read(u,*) vals
        read(u,*) matrix
        read(u,*) critical
        read(u,*) counts
        read(u,*) mse,alpha,df
        read(u,*) order
        read(u,*) rej
        read(u,*) tested
        if(na>0) read(u,*) accept
        if(np>0) read(u,*) selected
        read(u,*) group
        if(nm>0) read(u,*) maximal
        select case(kind)
        case(1)
            out=homogeneous_subsets(vals,critical(1))
        case(2)
            ! Only the original upper triangle is authoritative.
            do j=1,n
                matrix(j:n,j)=-1.0_dp
            end do
            out=homogeneous_subsets(vals,matrix)
        case(3)
            out=stepdown(matrix,critical)
        case(4)
            out=stepdown(matrix,critical(1))
        case(5)
            out=range_stepdown(vals,counts,mse,alpha,df)
        case(6)
            out=range_stepdown(vals,counts,mse,alpha,df,method='snk')
        end select
        if(out%status/=subset_success) then
            print *,c,kind,n,trim(out%message)
            error stop 'Subset status'
        end if
        if(out%tested_subsets/=visits.or.out%conflicting_subsets/=conflicts) then
            print *, c,kind,n,out%tested_subsets,visits,out%conflicting_subsets,conflicts
            error stop 'Traversal or conflict count'
        end if
        if(conflicts>0) conflict_cases=conflict_cases+1
        if(any(out%order/=order)) error stop 'Order'
        if(any(out%rejected.neqv.(rej==1))) error stop 'Rejections'
        if(any(out%tested_pair.neqv.(tested==1))) error stop 'Tested endpoints'
        if(size(out%accepted,2)/=na) error stop 'Accepted subset count'
        do j=1,na
            if(membership_mask(out%accepted(:,j))/=accept(j)) error stop 'Accepted subset membership'
        end do
        checks=checks+2+n+2*n*n+na
        if(kind>=5) then
            range_cases=range_cases+1
            do i=2,n
                err=abs(out%critical(i)-critical(i))/(1.0_dp+abs(critical(i)))
                max_error=max(max_error,err)
                if(err>2.0e-7_dp) then
                    print *,c,i,out%critical(i),critical(i),err
                    error stop 'Studentized range critical discrepancy'
                end if
                checks=checks+1
            end do
            if(kind==5) then
                do j=2,n
                    do i=1,j-1
                        if(out%rejected(i,j).neqv.(abs(vals(i)-vals(j)) > critical(n)* &
                            sqrt(mse*(1.0_dp/counts(i)+1.0_dp/counts(j))/2.0_dp))) error stop 'Tukey equivalence'
                        checks=checks+1
                    end do
                end do
            end if
        end if
        part=set_partition(out%accepted)
        if(part%status/=subset_success) error stop 'Partition status'
        if(size(part%selected)/=np) error stop 'Partition count'
        if(any(part%selected/=selected).or.any(part%group/=group)) error stop 'Partition selection'
        if(size(part%missing)/=count(group==0)) error stop 'Partition missing count'
        if(any(part%missing/=pack([(i,i=1,n)],group==0))) error stop 'Partition missing indices'
        reduced=set_remove_subs(out%accepted)
        if(size(reduced,2)/=nm) error stop 'Maximal subset count'
        do j=1,nm
            if(membership_mask(reduced(:,j))/=maximal(j)) error stop 'Maximal subset membership'
        end do
        checks=checks+np+n+size(part%missing)+nm
        call check_labels(out%rejected)
        deallocate(vals,matrix,critical,counts,order,rej,tested,accept,selected,group,maximal)
    end do
    do c=1,ngraph
        read(u,*) n
        allocate(rej(n,n))
        read(u,*) rej
        call check_labels(rej==1)
        deallocate(rej)
    end do
    close(u)
    ! Published homogeneous-subsets example, with one-based indices.
    out=homogeneous_subsets([0.0_dp,2.0_dp,2.5_dp,3.0_dp,6.0_dp,8.0_dp,9.0_dp,9.5_dp,10.0_dp],2.0_dp)
    if(out%status/=subset_success) error stop 'Documented example'
    if(.not.out%rejected(1,9).or.out%rejected(1,2)) error stop 'Documented decisions'
    ! Boundary: equality does not reject. Invalid inputs and budget never return decisions.
    out=homogeneous_subsets([0.0_dp,1.0_dp],1.0_dp)
    if(any(out%rejected).or..not.out%tested_pair(1,2)) error stop 'Critical equality'
    out=homogeneous_subsets([0.0_dp,1.0_dp],0.0_dp,max_subsets=1)
    if(out%status/=subset_budget.or.allocated(out%rejected)) error stop 'Interval budget'
    out=stepdown(reshape([0.0_dp,2.0_dp,2.0_dp,0.0_dp],[2,2]),1.0_dp,max_subsets=1)
    if(out%status/=subset_success.or..not.out%rejected(1,2)) error stop 'Complete pair at budget'
    out=stepdown(reshape([0.0_dp,1.0_dp,2.0_dp,1.0_dp,0.0_dp,2.0_dp,2.0_dp,2.0_dp,0.0_dp],[3,3]), &
        0.0_dp,max_subsets=1)
    if(out%status/=subset_budget.or.allocated(out%accepted)) error stop 'All-subsets budget'
    out=stepdown(reshape([0.0_dp,1.0_dp,2.0_dp,0.0_dp],[2,2]),1.0_dp)
    if(out%status/=subset_invalid) error stop 'Asymmetric distance'
    out=range_stepdown([0.0_dp,1.0_dp],[5,6],1.0_dp,method='snk')
    if(out%status/=subset_invalid) error stop 'Unbalanced SNK'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    out=homogeneous_subsets([0.0_dp],nan)
    if(out%status/=subset_invalid) error stop 'Nonfinite critical'
    out=homogeneous_subsets([0.0_dp,nan],1.0_dp)
    if(out%status/=subset_invalid) error stop 'Nonfinite mean'
    allocate(matrix(21,21),source=0.0_dp)
    out=stepdown(matrix,1.0_dp)
    if(out%status/=subset_budget) error stop 'All-subsets size limit'
    deallocate(matrix)
    ! Large fully rejected ordered data: quadratic traversal instead of recursive explosion.
    allocate(vals(400))
    vals=[(real(i,dp),i=1,400)]
    out=homogeneous_subsets(vals,0.0_dp)
    if(out%status/=subset_success.or.out%tested_subsets/=400*401/2.or.size(out%accepted,2)/=400) &
        error stop 'Large cached interval traversal'
    deallocate(vals)
    ! Nontransitivity: A~B and B~C, but A and C differ.
    call check_labels(reshape([.false.,.false.,.true.,.false.,.false.,.false.,.true.,.false.,.false.],[3,3]))
    labels=compact_group_labels(reshape([.false.,.false.,.true.,.false.],[2,2]))
    if(labels%status/=subset_invalid) error stop 'Asymmetric decisions'
    ! Duplicate, contained and empty sets; all unrepresented rows remain missing.
    reduced=set_remove_subs(reshape([.true.,.false.,.false.,.true.,.true.,.false., &
        .true.,.true.,.false.,.false.,.false.,.false.],[3,4]))
    if(size(reduced,2)/=1.or..not.all(reduced(:2,1)).or.reduced(3,1)) error stop 'Subset deduplication'
    part=set_partition(reduced)
    if(size(part%missing)/=1.or.part%missing(1)/=3) error stop 'Missing group'
    print '(a,i0,a,i0,a,i0,a,i0,a,i0,a)', 'PASS: ',ncase,' subset cases; ',ngraph,' extra decision graphs; ', &
        range_cases,' range cases; ',conflict_cases,' conflict cases; ',checks,' decision/numerical checks'
    print '(a,es14.6)', 'Maximum scaled studentized-range critical discrepancy: ',max_error
contains
    integer function membership_mask(member) result(m)
        logical, intent(in) :: member(:)
        integer :: j
        m=0
        do j=1,size(member)
            if(member(j)) m=ibset(m,j-1)
        end do
    end function

    subroutine check_labels(rejected)
        logical, intent(in) :: rejected(:,:)
        type(compact_group_results) :: r,r2
        integer :: i,j,n
        n=size(rejected,1)
        r=compact_group_labels(rejected)
        if(r%status/=subset_success) error stop 'Label status'
        if(any(len_trim(r%labels)==0)) error stop 'Empty labels'
        if(any(count(r%membership,dim=1)==0)) error stop 'Empty clique'
        do j=1,n
            do i=1,n
                if(any(r%membership(i,:).and.r%membership(j,:)).eqv.rejected(i,j)) &
                    error stop 'Label pair invariant'
                if(shared_token(r%labels(i),r%labels(j)).eqv.rejected(i,j)) error stop 'Text label invariant'
                checks=checks+2
            end do
        end do
        r2=compact_group_labels(rejected)
        if(any(r%labels/=r2%labels)) error stop 'Deterministic labels'
    end subroutine

    logical function shared_token(a,b) result(shared)
        character(len=*), intent(in) :: a
        character(len=*), intent(in) :: b
        integer :: i,j
        shared=.false.
        i=1
        do while(i<=len_trim(a))
            j=index(a(i:),' ')
            if(j==0) then
                j=len_trim(a)+1
            else
                j=i+j-1
            end if
            if(index(' '//trim(b)//' ',' '//a(i:j-1)//' ')/=0) then
                shared=.true.
                return
            end if
            i=j+1
        end do
    end function
end program test_subset_multicomp
