function Mliimg = DeSpeckling(mlistack,SHP,Acc)
%This function filters the intensity stack image with fully speckle noise,
% returns boxcar filtered intensity stack image without SHP file
%
%
%   Usage:
%       Mliimg = DeSpeckling(mlistack,SHP,Acc)
%   
%
%   Inputs:
%   - mlistack: A height by width by page (real) matrix,e.g., SAR single-look
%               intensity series
%   - SHP:      See script "SHP_SelPoint.m" for details
%   - Acc:      Improve the computational efficiency at the cost of memory exhaust 
%
%   Outputs:
%   - Mliimg:   filtered intensity images 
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


BoxFilt=false;

if nargin < 3
    Acc=true;
end

if nargin < 2
    BoxFilt=true;
end

if nargin < 1
    help DeSpeckling
    return
end

tic;
[nlines,nwidths,npages]=size(mlistack);
Mliimg = mlistack;
if BoxFilt
    h = fspecial('gaussian',[7 7],2); % gaussian weight with sigma=2
    for ii=1:npages
        Mliimg(:,:,ii) = filter2(h,mlistack(:,:,ii));
        fprintf('BOXCAR DESPECKLING: %d / %d is finished...\n',ii,npages);
    end       
end

if exist('SHP','var')
    CalWin =SHP.CalWin;
    RadiusRow=(CalWin(1)-1)/2;
    RadiusCol=(CalWin(2)-1)/2;  
    mlistack = padarray(mlistack,[RadiusRow RadiusCol],'symmetric');
    %Despeckling
    if Acc
        Mliimg=reshape(Mliimg,[nlines*nwidths,npages]);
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
        for ii=1:npages
            tempmli = mlistack(:,:,ii);
            for jj=1:blocksize
                num = block_size(jj,2)-block_size(jj,1)+1;
                temp= zeros(CalWin(1),CalWin(2),num,'single');
                [Y,X]=ind2sub([nlines,nwidths],block_size(jj,1):block_size(jj,2));
                Y = Y + RadiusRow;
                X = X + RadiusCol; 
                for kk=1:num
                    temp(:,:,kk)=tempmli(Y(kk)-RadiusRow:Y(kk)+RadiusRow,X(kk)-RadiusCol:X(kk)+RadiusCol);
                end 
                temp=reshape(temp,[CalWin(1)*CalWin(2),num]);
                temp(~SHP.PixelInd(:,block_size(jj,1):block_size(jj,2)))=nan;
                Mliimg(block_size(jj,1):block_size(jj,2),ii)=nanmean(temp,1);
            end
            fprintf(' ADP. DESPECKLING: %d / %d is finished...\n',ii,npages);
        end  
        Mliimg = reshape(Mliimg,[nlines,nwidths,npages]);
    else
        for ii=1:npages
            temp = mlistack(:,:,ii);
            num=1;
            for jj = 1:nwidths
                for kk= 1:nlines
                    x_global  = jj+RadiusCol;
                    y_global  = kk+RadiusRow;
                    MliValue  = temp(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    MliValue  = MliValue(SHP.PixelInd(:,num));
                    Mliimg(kk,jj,ii) = mean(MliValue);
                    num=num+1;
                end
            end         
            fprintf(' ADP. DESPECKLING: %d / %d is finished...\n',ii,npages);
        end    
    end
end

t=toc;
disp(['DeSpeckling operation completed in ',num2str(t/60),' minute(s).']);
disp('Done!');      
        
   
