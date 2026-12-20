function Ph = IntfFilt(intfstack,coh,SHP,FiltWin,Acc)
%This function filters the phase noise in single-look interferogram using the coherence as a
%weight, returns boxcar filtered phase image without SHP file
%
%
%
%   Usage:
%       Ph = IntfFilt(intfstack,coh,SHP,FiltWin,Acc)
%   
%
%   Inputs:
%   - infstack: A height by width by page (complex) matrix,e.g., InSAR
%               single-look interferogram
%   - coh:      Corresponding coherence magnitude obs. (real) 
%   - SHP:      See script "SHP_SelPoint.m" for details
%   - FiltWin:  Filtering window in which SHPs are collected to average, it
%               is not larger than CalWin used in SHP_SelPoint, smaller
%               window incidiates higher resolution of interferogram.
%   - Acc:      Improve the computational efficiency at the cost of memory exhaust
%               (not very useful when Cohthre is larger)
%
%   Outputs:
%   - Ph: filtered interferometric phase (real)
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

if nargin < 5
    Acc=true;
end

if nargin < 4
    FiltWin=[9 9];
end

if nargin < 3
    BoxFilt=true;
end

if nargin < 2 
    coh = 1;
end

if nargin < 1
    help IntfFilt
    return
end

if isreal(intfstack)
    intfstack = exp(1i*intfstack);
else
    intfstack(intfstack~=0) = intfstack(intfstack~=0)./abs(intfstack(intfstack~=0));
end
tic;

%
[nlines,nwidths,npages]=size(intfstack);
Ph = intfstack;
if BoxFilt
    fprintf('BOXCAR filter.\n');
    h = ones(5); %conventional boxcar with 5*5 window size
    for ii=1:npages
        Ph(:,:,ii) = filter2(h,intfstack(:,:,ii));
        fprintf('BOX PHASE FILTERING: %d / %d is finished...\n',ii,npages);    
    end    
    Ph = angle(Ph);
end

if exist('SHP','var')
    %Adp.
    %----------------------------------------------------------------%
    Cohthre=.25;
    BroNumthre=5;
    mask = coh < Cohthre; %reduce faker for low coherence area due to spatial average 
    mask(repmat(SHP.BroNum,[1,1,npages]) < BroNumthre)=true; %preserve point-wise targets
    %----------------------------------------------------------------%
    CalWin =SHP.CalWin;
    if FiltWin(1)> CalWin(1)
        FiltWin(1) = CalWin(1);
    end
    if FiltWin(2)> CalWin(2)
        FiltWin(2) = CalWin(2);
    end
    RadiusRow=(CalWin(1)-1)/2;
    RadiusCol=(CalWin(2)-1)/2; 
    InitRow=(CalWin(1)+1)/2; 
    InitCol=(CalWin(2)+1)/2; 
    Radiusy=(FiltWin(1)-1)/2;
    Radiusx=(FiltWin(2)-1)/2; 

    if FiltWin(1)==FiltWin(2)
        % circular window
        [x, y] = meshgrid(1:CalWin(2), 1:CalWin(1)); 
        WinFT  = (x - InitCol).^2 + (y - InitRow).^2 <= ((FiltWin(1)-1)/2)^2;
    else
        % rectangle window
        WinFT = false(CalWin(1),CalWin(2));
        WinFT(InitRow-Radiusy:InitRow+Radiusy,InitCol-Radiusx:InitCol+Radiusx) = true;
    end
    WinFT = WinFT(:);
    SHP.PixelInd(~repmat(WinFT,1,length(SHP.PixelInd)))=false;
    %read data 
    intfstack = ~mask.*intfstack;
    intfstack = padarray(intfstack,[RadiusRow RadiusCol],'symmetric');
    coh = padarray(coh,[RadiusRow RadiusCol],'symmetric');
    %phase filter
    if Acc
        %weighted matrix
        Ph=reshape(Ph,nlines*nwidths,npages);
        mask=reshape(mask,nlines*nwidths,npages);
        wtinf = intfstack.*coh;
        clear intfstack coh
        % [status,cmdout] = unix('cat /proc/meminfo | grep MemFree:');
        % stats = str2double(regexp(cmdout,'[0-9]*','match'));
        bstep=1000000;
        blocksize=floor(length(SHP.PixelInd)/bstep);
        if blocksize==0
            blocksize=1;
        end
        lineidx = floor(linspace(1,length(SHP.PixelInd),blocksize+1));
        block_size=zeros(blocksize,2);
        for ii=1:blocksize
            if ii~=blocksize
                block_size(ii,:)=[lineidx(ii),lineidx(ii+1)-1];
            else
                block_size(ii,:)=[lineidx(ii),length(SHP.PixelInd)];
            end
        end

        for ii=1:npages
            tempcoh = wtinf(:,:,ii);
            for jj=1:blocksize
                num = block_size(jj,2)-block_size(jj,1)+1;
                temp= zeros(CalWin(1),CalWin(2),num,'single');
                Idx = uint32(block_size(jj,1):block_size(jj,2));
                [Y,X]=ind2sub([nlines,nwidths],Idx);
                Y = Y + RadiusRow;
                X = X + RadiusCol; 
                for kk=1:num
                    temp(:,:,kk)=tempcoh(Y(kk)-RadiusRow:Y(kk)+RadiusRow,X(kk)-RadiusCol:X(kk)+RadiusCol);
                end 
                temp=reshape(temp,[CalWin(1)*CalWin(2),num]);
                temp(~SHP.PixelInd(:,Idx))=nan;
                temp=nansum(temp(:,~mask(Idx,ii)),1);
                Idx(mask(Idx,ii))=[]; 
                Ph(Idx,ii)=temp;
            end
            fprintf(' ADP. PHASE FILTERING: %d / %d is finished...\n',ii,npages);
        end
        Ph = reshape(angle(Ph),[nlines,nwidths,npages]);
    else
        for ii=1:npages
            tempintf=intfstack(:,:,ii);
            tempcoh=coh(:,:,ii);
            num=1;
            for jj = 1:nwidths
                for kk= 1:nlines
                    if ~mask(kk,jj,ii)
                        x_global  = jj+RadiusCol;
                        y_global  = kk+RadiusRow;
                        IntfValue = tempintf(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                        CohValue  = tempcoh(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                        IntfValue = IntfValue(SHP.PixelInd(:,num));
                        CohValue  = CohValue(SHP.PixelInd(:,num));
                        Ph(kk,jj,ii) = sum(IntfValue.*CohValue); % sum(IntfValue.*CohValue)/sum(CohValue),ignore denominator due to complex
                    end
                    num=num+1;
                end
            end  
            fprintf(' ADP. PHASE FILTERING: %d / %d is finished...\n',ii,npages);
        end   
         Ph =  angle(Ph);
    end
end
        
t=toc;
disp(['IntfFilt operation completed in ',num2str(t/60),' minute(s).']);
disp('Done!');      
        
   
