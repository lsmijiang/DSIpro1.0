function C = GLRT_CR(imgnum,alpha)
%This function is used to find the critical region of two-sample Generalized Likelihood
%Ratio Test (GLRT) under Rayleigh distribution
%
%   Usage:
%       C = GLRT_CR(imgnum,alpha);
%   
%
%   Inputs:
%   - imgnum:   the sample number 
%   - alpha:    A value between 0 and 1 specifying the
%               significance level. Default is 0.05 for 5% significance.
%
%   This toolbox can be used only for research purposes, you should cite 
%   the aforementioned papers in any resulting publication.
%
%   Mi JIANG, Hohai University/The Hong Kong Polytechnic University,  

if nargin < 2
    alpha =.05;
end

if nargin < 1
    help GLRT_CR 
    return
end

sigma = 200/sqrt(2);
rep=10000;

a1=random('rayl',sigma,[imgnum,rep]);
a2=random('rayl',sigma,[imgnum,rep]);
spest1=1/imgnum*sum(a1.^2);
spest2=1/imgnum*sum(a2.^2);
sigmamean=(spest1+spest2)/2;
T= 2*imgnum*log(sigmamean)-imgnum*log(spest1)-imgnum*log(spest2);
C=quantile(T,1-alpha);