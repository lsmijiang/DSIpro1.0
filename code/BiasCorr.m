function BiasCorrcoh = BiasCorr(CpxCoh,SHP,EstAgr)
%This function is used to mitigate the bias of sample coherence from
%complex coherence
%
%
%   Usage:
%       BiasCorrcoh = BiasCorr(CpxCoh,SHP,EstAgr)
%   
%
%   Inputs:
%   - CpxCoh:   A height by width by page complex coherence estimated from 
%               the script "AdpCohEst.m"
%   - SHP:      See script "SHP_SelPoint.m" for details
%   - EstAgr:   'reg':  regular statistic (reduce bias with increased variance)
%               'sec':  second kind statistic (reduce both bias and variance)
%
%   Outputs:
%   - BiasCorrcoh: coherence magnitude after bias mitigation
%
%
%   [1] Fast Statistically Homogeneous Pixel Selection for Covariance Matrix Estimation for Multitemporal InSAR
%        Mi Jiang, Xiaoli Ding, Ramon F. Hanssen, Rakesh Malhotra and Ling Chang,
%        IEEE Transactions on Geoscience and Remote Sensing vol. 53, no. 3,
%        March 2015, pp. 1213-1224.
% 
%   [2] Hybrid Approach for Unbiased Coherence Estimation for Multitemporal InSAR
%        Mi Jiang, Xiaoli Ding and Zhiwei Li,
%        IEEE Transactions on Geoscience and Remote Sensing vol. 52, no. 5,
%        May  2014, pp. 2459-2473.
% 
%
% 
% 
%   This toolbox can be used only for research purposes, you should cite 
%   the aforementioned papers in any resulting publication.
%
%   Mi JIANG, Hohai University/The Hong Kong Polytechnic University,  



if nargin < 3
    EstAgr='sec';
end

if nargin < 2
    help BiasCorr
    return
end

if isreal(CpxCoh)
    error('The CpxCoh should be complex data.');
end
tic;

[nlines,nwidths,npages]=size(CpxCoh);
CalWin =SHP.CalWin;
RadiusRow=(CalWin(1)-1)/2;
RadiusCol=(CalWin(2)-1)/2;  
BiasCorrcoh = CpxCoh;
CpxCoh = padarray(CpxCoh,[RadiusRow RadiusCol],'symmetric');
for ii=1:npages
    temp = CpxCoh(:,:,ii);
    num  = 1;
    %estimate method
    if strcmpi(EstAgr,'sec') %second kind statistic
        temp=abs(temp);
        for jj = 1:nwidths
            for kk= 1:nlines
                x_global  = jj+RadiusCol;
                y_global  = kk+RadiusRow;
                CohValue  = temp(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                CohValue  = CohValue(SHP.PixelInd(:,num));
                BiasCorrcoh(kk,jj,ii) = mean(log(CohValue));
                num=num+1;
            end
        end 
        BiasCorrcoh(:,:,ii) = exp(BiasCorrcoh(:,:,ii));
        METHOD='LOG-MOMENT';
    else%regular statistic
        for jj = 1:nwidths
            for kk= 1:nlines
                x_global  = jj+RadiusCol;
                y_global  = kk+RadiusRow;
                CohValue  = temp(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                CohValue  = CohValue(SHP.PixelInd(:,num));
                BiasCorrcoh(kk,jj,ii) = mean(CohValue);
                num=num+1;
            end
        end             
        BiasCorrcoh(:,:,ii) = abs(BiasCorrcoh(:,:,ii));
        METHOD='REGULAR-MOMENT';
    end
    fprintf([METHOD,' BIAS MITIGATION: %d / %d is finished...\n'],ii,npages);
end

t=toc;
disp(['BiasCorr operation completed in ',num2str(t/60),' minute(s).']);
disp('Done!');       


