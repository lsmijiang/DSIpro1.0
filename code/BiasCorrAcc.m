function BiasCorrcoh = BiasCorrAcc(CpxCoh,SHP,EstAgr)
%This function is used to mitigate the bias of sample coherence from
%complex coherence (An accelerate version of BiasCorr)
%
%
%   Usage:
%       BiasCorrcoh = BiasCorrAcc(CpxCoh,SHP,EstAgr)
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
    help BiasCorrAcc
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
% [status,cmdout] = unix('cat /proc/meminfo | grep MemFree:');
% stats = str2double(regexp(cmdout,'[0-9]*','match'));
bstep=1000000;
blocksize=floor(length(SHP.PixelInd)/bstep);
if blocksize==0
    blocksize=1;
end
lineidx = floor(linspace(1,length(SHP.PixelInd),blocksize+1));
block_size=zeros(blocksize,2);
for i=1:blocksize
    if i~=blocksize
        block_size(i,:)=[lineidx(i),lineidx(i+1)-1];
    else
        block_size(i,:)=[lineidx(i),length(SHP.PixelInd)];
    end
end

BiasCorrcoh=zeros(nlines*nwidths,npages,'single');
CpxCoh = padarray(CpxCoh,[RadiusRow RadiusCol],'symmetric');
for kk=1:npages
    if strcmpi(EstAgr,'sec') %second kind statistic
        tempcoh = log(abs(CpxCoh(:,:,kk)));
        METHOD='LOG-MOMENT';
    else
        tempcoh = CpxCoh(:,:,kk);
        METHOD='REGULAR-MOMENT';
    end
    %batch process
    for ii=1:blocksize
        num = block_size(ii,2)-block_size(ii,1)+1;
        temp = zeros(CalWin(1),CalWin(2),num,'single');
        [Y,X]=ind2sub([nlines,nwidths],block_size(ii,1):block_size(ii,2));
        Y = Y + RadiusRow;
        X = X + RadiusCol; 
        for jj=1:num
            temp(:,:,jj)=tempcoh(Y(jj)-RadiusRow:Y(jj)+RadiusRow,X(jj)-RadiusCol:X(jj)+RadiusCol);
        end
        temp=reshape(temp,[CalWin(1)*CalWin(2),num]);
        temp(~SHP.PixelInd(:,block_size(ii,1):block_size(ii,2)))=nan;
        BiasCorrcoh(block_size(ii,1):block_size(ii,2),kk)=nanmean(temp,1);
    end
    fprintf([METHOD,' BIAS MITIGATION: %d / %d is finished...\n'],kk,npages);
end

if strcmpi(EstAgr,'sec') 
    BiasCorrcoh=exp(BiasCorrcoh);
else
    BiasCorrcoh=abs(BiasCorrcoh);
end    
BiasCorrcoh = reshape(BiasCorrcoh,[nlines,nwidths,npages]);


t=toc;
disp(['BiasCorrAcc operation completed in ',num2str(t/60),' minute(s).']);
disp('Done!');      
        
   
