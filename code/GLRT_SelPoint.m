function [SHP] = GLRT_SelPoint(mlistack,CalWin,Alpha)
%SHP slection using Generalized Likelihood Ratio Test that published in PARIZZI et al., IEEE GRSL, 2011.
%   Usage:
%       [SHP] = GLRT_SelPoint(mlistack,CalWin,Alpha)
%   
%
%   Inputs:
%   - mlistack: A height by width by page matrix
%   - CalWin:   Fixed boxcar window size
%   - Alpha:    A value between 0 and 1 specifying the
%               significance level. Default is 0.05 for 5% significance.
%   Outputs:
%   - SHP.PixelInd: A CalWin(1)*CalWin(2) by size(mlistack,1)*size(mlistack,2) array with elements of type logical, containing a SHPs set per pixel 
%   - SHP.BroNum:   The SHP number per pixel (reference pixel is not included) 
%   - SHP.CalWin:   Fixed boxcar window size
%
%   [1] Adaptive InSAR Stack Multilooking Exploiting Amplitude Statistics: A Comparison Between Different Techniques and Practical Results
%        Alessandro Parizzi and Ramon Brcic,
%        IEEE Geoscience and Remote Sensing Letters, vol. 8, no. 3, 
%        May 2011, pp. 441-445 
% 
%   [2] The potential of more accurate InSAR covariance matrix estimation for land cover mapping
%        Mi Jiang, Bin Yong, Xin Tian, Rakesh Malhotra, Rui Hu, Zhiwei Li, Zhongbo Yu and Xinxin Zhang,
%        ISPRS Journal of Photogrammetry and Remote Sensing Vol. 126,
%        April 2017, pp. 120-128.
% 
%
% 
% 
%   This toolbox can be used only for research purposes, you should cite 
%   the aforementioned papers in any resulting publication.
%
%   Mi JIANG, Hohai University/The Hong Kong Polytechnic University,
if nargin < 3
    Alpha = .05;
end

if nargin < 2
    CalWin = [15 15];
end

if nargin < 1
    help GLRT_SelPoint
    return
end

tic;

%mlistack =sqrt(mlistack);

%get the parameters
[L,P,Y]=size(mlistack);

% L    = floor(row/look(1));
% P    = floor(col/look(2));

RadiusRow=(CalWin(1)-1)/2;
RadiusCol=(CalWin(2)-1)/2;
InitRow=(CalWin(1)+1)/2; % InitRow is CenterRow
InitCol=(CalWin(2)+1)/2; % InitCol is CenterCol

%Edeg mirror-image
mlistack = padarray(mlistack,[RadiusRow RadiusCol],'symmetric');
CR = GLRT_CR(Y,Alpha); 

% linear Index determine in inital matrix and after edge process
[L_EP,P_EP]= size(mlistack(:,:,1));

%estimate SHPs
all = L*P;
all_step = floor(all/10);
disp(['Pixel Clustering: ...']);

p=1;
num=1;
SHP.PixelInd=false(CalWin(1)*CalWin(2),L*P);
for kk=InitCol:P_EP-RadiusCol
    for ll=InitRow:L_EP-RadiusRow
%        Matrix = mlistack(ll-RadiusRow:ll+RadiusRow,kk-RadiusCol:kk+RadiusCol,:);
%        Coord  = IndeX_EP(ll-RadiusRow:ll+RadiusRow,kk-RadiusCol:kk+RadiusCol);
%        Ref = Matrix(InitRow,InitCol,:);
%        for ii=1:CalWin(2)
%            for jj=1:CalWin(1)
%                temp_stand=Matrix(jj,ii,:);
%                temp(jj,ii)=glrt(Ref(:),temp_stand(:),Y,CR);
%            end
%        end
%        temp=~temp;
        Matrix = mlistack(ll-RadiusRow:ll+RadiusRow,kk-RadiusCol:kk+RadiusCol,:);
        ref_GLRT = repmat(mlistack(ll,kk,:),[CalWin(1),CalWin(2),1]) ;
        spest1=1/Y*sum(ref_GLRT,3); 
        spest2=1/Y*sum(Matrix,3);            
        sigmamean=(spest1+spest2)/2;
        T= 2*Y*log(sigmamean)-Y*log(spest1)-Y*log(spest2);
        T= T <=CR;
        %connection
        LL = bwlabel(T); %double
        SHP.PixelInd(:,num)=LL(:)==LL(InitRow,InitCol);         
        num=num+1;
        if num == all_step * p;
            disp(['progress: ', num2str(10*p),'%']);
            p = p+1;
        end;        
    end
end
%SHPs map            
SHP.BroNum = sum(SHP.PixelInd,1);
SHP.BroNum = reshape(SHP.BroNum(:),[L,P]);
SHP.BroNum = single((SHP.BroNum-1));          
SHP.CalWin = CalWin;   

t=toc;
% s=whos('PixelInd');
% if s.bytes <= 2*10^9 %2GB
%     save('PixelInd','PixelInd');
% else
%     save('PixelInd','PixelInd','-v7.3');
%     %memo: SAVE does not work without '-v7.3' if size is bigger than 2GB.
% end
% save('BroNum','BroNum');
% figure;imagesc(BroNum);axis image
figure;imagesc(SHP.BroNum);axis image off
ti=title ('Homogeneous Pixel Number');
set(ti,'fontweight','bold');
disp(['GLRT_SelPoint operation completed in ',int2str(t),' second(s).']);
disp('Done!');

%
%function h = glrt(R1,R2,spnum,CR)
%%Jiangmi, PolyU,13/11/2011
%spest1=1/spnum*sum(R1.^2);
%spest2=1/spnum*sum(R2.^2);
%sigmamean=(spest1+spest2)/2;
%T= 2*spnum*log(sigmamean)-spnum*log(spest1)-spnum*log(spest2);  
%h = T>=CR;



