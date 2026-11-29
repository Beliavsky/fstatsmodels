! Repeated binary choices with two latent preference classes.
program latent_class_logit_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : latent_class_logit_select, latent_logit_selection, latent_logit_prediction, &
        latent_class_logit_predict, latent_logit_success
    implicit none
    integer, parameter :: dp=real64, ng=60, nt=10, n=ng*nt
    real(dp) :: x(n,2,1),new_x(1,2,1)
    integer :: groups(n),y(n),i,t,k,successes
    type(latent_logit_selection) :: models
    type(latent_logit_prediction) :: population,individual

    x(:,1,1)=0.0_dp
    x(:,2,1)=1.0_dp
    do i=1,ng
        successes=1+mod(i,3)
        if (mod(i,2)==0) successes=7+mod(i,3)
        do t=1,nt
            k=(i-1)*nt+t
            groups(k)=100+7*i
            y(k)=1
            if (t<=successes) y(k)=2
        end do
    end do
    models=latent_class_logit_select(x,y,[1,2],groups=groups,seed=42,n_init=4,tol=1.0e-9_dp)
    if (models%status/=latent_logit_success) error stop 'No converged candidate'
    print '(a,i0)', 'BIC-selected class count: ',models%selected
    print '(a,*(f12.4))', 'Candidate BIC: ',models%bic
    print '(a,*(f12.4))', 'Coefficients: ',models%best%params
    print '(a,*(f12.4))', 'Population weights: ',models%best%class_weights
    print '(a,*(f12.4))', 'First individual posterior: ',models%best%posterior(1,:)

    new_x(1,1,1)=0.0_dp
    new_x(1,2,1)=1.0_dp
    population=models%best%predict(new_x)
    individual=latent_class_logit_predict(new_x,models%best%params,models%best%posterior(1,:))
    if (population%status/=latent_logit_success.or.individual%status/=latent_logit_success) error stop 'Prediction failed'
    print '(a,*(f12.4))', 'Population choice probabilities: ',population%probabilities(1,:)
    print '(a,*(f12.4))', 'First individual next-choice probabilities: ',individual%probabilities(1,:)
end program latent_class_logit_example
