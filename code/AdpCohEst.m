function [Coh,CpxCoh,BtCoh] = AdpCohEst(mlistack,mlilist,infstack,inflist,SHP,Btflag,Acc)
%This function is used to estimate complex coherence, returns boxcar filtered 
%coherence image without SHP file
%
%   Usage:
%       [Coh] = AdpCohEst(mlistack,mlilist,infstack,inflist);
%       [Coh,CpxCoh] = AdpCohEst(mlistack,mlilist,infstack,inflist,SHP);
%       [Coh,CpxCoh,BtCoh] = AdpCohEst(mlistack,mlilist,infstack,inflist,SHP,true)
%
%
%   Inputs:
%   - mlistack: A height by width by page (real) matrix,e.g., SAR single-look
%               intensity series
%   - mlilist:  A n*1 file list including the intensity images named by <yyyymmdd>
%   - infstack: A height by width by page (complex) matrix,e.g., InSAR
%               single-look interferogram after removing phase gradient (topo., disp.)
%   - inflist:  A n*2 file list including complex interferogram named by <yyyymmdd yyyymmdd>
%   - SHP:      See script "SHP_SelPoint.m" for details
%   - Btflag:   Open bootstrapping estimate to mitigate the bias of
%               coherence.Two opinions: 
%               1) B: Bootstrapping replication number. Large value 
%               corresponding to more robust result but with higher burden.  
%               B=200 (default);
%
%               2) coh_thre: coherence threshold. All coherence less than
%               coh_thre will be corrected by bootstrapping as low
%               coherence corresponding to high bias.
%               coh_thre=0.5 (default);
%   - Acc:      Improve the computational efficiency at the cost of memory exhaust 
%
%   Outputs:
%   - Coh:      Coherence magnitude stack
%   - CpxCoh:   Complex coherence (Only output when SHP exists)            
%   - BtCoh:    Coherence magnitude after bootstrapping estimate (Only output when SHP exists)   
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


BoxCar = false;
if nargin < 7
    Acc=true;
end

if nargin < 6
    Btflag = false;
end

if nargin < 5
    BoxCar= true;
end

if nargin < 4
    help AdpCohEst
    return
end

tic;
[nlines,nwidths,npages]=size(infstack);
 % normalize 
infstack(infstack~=0) = infstack(infstack~=0)./abs(infstack(infstack~=0));
Coh=zeros(nlines,nwidths,npages,'single');
[~,idx]=ismember(inflist,mlilist);

if BoxCar
    fprintf('BOXCAR COHERENCE ESTIMATE.\n');
    h = fspecial('gaussian',[7 7],2); % gaussian weight with sigma=2
    for ii=1:npages
        % intensity image of m and s
        m1 = mlistack(:,:,idx(ii,1));
        m2 = mlistack(:,:,idx(ii,2));
        % numerator
        nu = filter2(h,sqrt(m1.*m2).*infstack(:,:,ii));
        % denominator
        de1 = filter2(h,m1);
        de2 = filter2(h,m2);
        Coh(:,:,ii) = abs(nu)./sqrt(de1.*de2);
    end
else
    CalWin =SHP.CalWin;
    RadiusRow=(CalWin(1)-1)/2;
    RadiusCol=(CalWin(2)-1)/2;   
    if Acc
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
        Coh=reshape(Coh,[nlines*nwidths,npages]);    
    end    
    for ii=1:npages
        %Coherence estimate
        if ~Acc
            %Read data
            m1 = mlistack(:,:,idx(ii,1));
            m2 = mlistack(:,:,idx(ii,2));
            Intf= sqrt(m1.*m2).*infstack(:,:,ii);
            %Edge process
            m1 = padarray(m1,[RadiusRow RadiusCol],'symmetric');
            m2 = padarray(m2,[RadiusRow RadiusCol],'symmetric');
            Intf= padarray(Intf,[RadiusRow RadiusCol],'symmetric');           
            nu = zeros(nlines,nwidths,'single');
            de1=nu;
            de2=nu;
            num=1;
            for jj = 1:nwidths
                for kk= 1:nlines
                    x_global  = jj+RadiusCol;
                    y_global  = kk+RadiusRow;
                    MasterValue= m1(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    SlaveValue = m2(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    InterfValue= Intf(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    MasterValue= MasterValue(SHP.PixelInd(:,num));
                    SlaveValue = SlaveValue(SHP.PixelInd(:,num));
                    InterfValue= InterfValue(SHP.PixelInd(:,num));
                    nu(kk,jj)  = sum(InterfValue);
                    de1(kk,jj) = sum(MasterValue);
                    de2(kk,jj) = sum(SlaveValue);       
                    num=num+1;
                end
            end
            Coh(:,:,ii) = nu./sqrt(de1.*de2);   
        else
            %acceleration with more memory
            m1 = mlistack(:,:,idx(ii,1));
            m1(:,:,2) = mlistack(:,:,idx(ii,2));
            m1(:,:,3) = sqrt(m1(:,:,1).*m1(:,:,2)).*infstack(:,:,ii);
            m1 = padarray(m1,[RadiusRow RadiusCol],'symmetric');
            for kk=1:blocksize
                num = block_size(kk,2)-block_size(kk,1)+1;
                temp = zeros(CalWin(1),CalWin(2),3,num,'single');
                [Y,X]=ind2sub([nlines,nwidths],block_size(kk,1):block_size(kk,2));
                Y = Y + RadiusRow;
                X = X + RadiusCol; 
                for jj=1:num
                    temp(:,:,:,jj)=m1(Y(jj)-RadiusRow:Y(jj)+RadiusRow,X(jj)-RadiusCol:X(jj)+RadiusCol,:);
                end     
                temp = permute(temp,[1 2 4 3]);
                temp = reshape(temp,[CalWin(1)*CalWin(2),num,3]).*repmat(SHP.PixelInd(:,block_size(kk,1):block_size(kk,2)),[1,1,3]);
                temp = shiftdim(sum(temp,1));
                Coh(block_size(kk,1):block_size(kk,2),ii)=temp(:,3)./sqrt(temp(:,1).*temp(:,2));
            end
        end
        fprintf('ADP. COHERENCE: %d / %d is finished...\n',ii,npages);
    end
    if Acc
        Coh = reshape(Coh,[nlines,nwidths,npages]);
    end
    CpxCoh = Coh;
    Coh = abs(Coh);
end

%bootstrapping bias mitigation
if Btflag
    BtCoh = Coh;
    %Bt Parameter
    %---------------------------------------------------------------------%
    B = 200;        %bootstrapping replication
    coh_thre =.5;   %remove bias only at low coherence which has a larger bias
    %---------------------------------------------------------------------%
    for ii=1:npages
        %Read data
        m1 = mlistack(:,:,idx(ii,1));
        m2 = mlistack(:,:,idx(ii,2));
        Intf= sqrt(m1.*m2).*infstack(:,:,ii);
        %Edge process
        m1 = padarray(m1,[RadiusRow RadiusCol],'symmetric');
        m2 = padarray(m2,[RadiusRow RadiusCol],'symmetric');
        Intf= padarray(Intf,[RadiusRow RadiusCol],'symmetric');
        %Bootstrapping estimate
        remove_bias = Coh(:,:,ii) < coh_thre;
        num=1;
        for jj = 1:nwidths
            for kk= 1:nlines
                if remove_bias(kk,jj)
                    x_global  = jj+RadiusCol;
                    y_global  = kk+RadiusRow;
                    MasterValue= m1(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    SlaveValue = m2(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    InterfValue= Intf(y_global-RadiusRow:y_global+RadiusRow,x_global-RadiusCol:x_global+RadiusCol);
                    MasterValue= MasterValue(SHP.PixelInd(:,num));
                    SlaveValue = SlaveValue(SHP.PixelInd(:,num));
                    InterfValue= InterfValue(SHP.PixelInd(:,num));
                    %Non-parametric Bootstrapping
                    Idx   = randi(SHP.BroNum(kk,jj)+1,SHP.BroNum(kk,jj)+1,B);
                    MasterValue = MasterValue(Idx);
                    SlaveValue  = SlaveValue(Idx);
                    InterfValue = InterfValue(Idx);
                    BtCoh(kk,jj,ii)  = mean(abs(sum(InterfValue,1))./sqrt(sum(MasterValue,1).*sum(SlaveValue,1)));                      
                end     
                num=num+1;
            end
        end
        fprintf('BOOTSTRAPPING BIAS MITIGATION: %d / %d is finished...\n',ii,npages);
    end    
    BtCoh = 2*Coh - BtCoh;
    BtCoh(BtCoh<0)=0; % due to the variance of estimate
end        

if nargout > 1 && ~exist('SHP','var')
    CpxCoh=[];BtCoh = [];
end

if nargout > 2 && ~Btflag
    BtCoh = [];
end
t=toc;
disp(['AdpCohEst operation completed in ',num2str(t/60),' minute(s).']);
disp('Done!');    
