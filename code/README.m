clc;clear

%tested on MATLAB 2011b,2015b and 2017a (Linux and Windows)
%set path
curpath  = fileparts(mfilename('fullpath'));
mlipath  = fullfile(curpath,'..','data','MLI'); %directory name
diffpath = fullfile(curpath,'..','data','DIFF');
basemapname = 'mli_ave.ras';

%data input
nlines = 501;
mlistack =ImgRead(mlipath,'mli',nlines,'float32');
intfstack =ImgRead(diffpath,'diff',nlines,'cpxfloat32');

%SHP selection
CalWin = [15 15]; %[row col]
Alpha=0.05;
[SHP]=SHP_SelPoint(mlistack.datastack,CalWin,Alpha);
%BWS SHP selection
%[BWSSHP]=SHP_SelPoint(mlistack.datastack,CalWin,Alpha,'BWS');

%BoxCar coherence estimation 
Boxcoh = AdpCohEst(mlistack.datastack,mlistack.filename,intfstack.datastack,intfstack.filename);

%Adp. coherence estimation (including Bootstrapping bias removal)
[Coh,Cpxcoh,btcoh] = AdpCohEst(mlistack.datastack,mlistack.filename,intfstack.datastack,intfstack.filename,SHP,false,false);

%A alternative to acceleration with more memory exhaust
%[Coh,Cpxcoh,btcoh] = AdpCohEst(mlistack.datastack,mlistack.filename,intfstack.datastack,intfstack.filename,SHP,false,true);

%Bias mitigation with log-moment method
%Biascorrcoh = BiasCorr(Cpxcoh,SHP,'sec');

%%A alternative to acceleration with more memory exhaust
Biascorrcoh = BiasCorrAcc(Cpxcoh,SHP,'sec');

%Phase filtering
Acc=true;
ADPPh = IntfFilt(intfstack.datastack,Coh,SHP,[13 13],Acc);
BOXPh = IntfFilt(intfstack.datastack);
%Despeckling
ADPMli = DeSpeckling(mlistack.datastack(:,:,1:5),SHP,Acc);
BOXMli = DeSpeckling(mlistack.datastack(:,:,1:5));


% Plot some results
%Phase
figure(1)
clf;
npage =2;
subplot(1,3,1);imagesc(ADPPh(:,:,npage));axis image off; 
t=title ('Adp. Phase');
set(t,'fontweight','bold');
subplot(1,3,2);imagesc(BOXPh(:,:,npage));axis image off; 
t=title ('Boxcar Phase');
set(t,'fontweight','bold');
subplot(1,3,3);imagesc(angle(intfstack.datastack(:,:,npage)));axis image off; 
t=title ('Original Phase');
set(t,'fontweight','bold');
colormap jet

%Despeckling
figure(2)
clf;
npage =1;sc=1.5;exp=.7;
subplot(1,3,1);mlishow(ADPMli(:,:,npage),sc,exp);axis image off; 
t=title ('Adp. Despeckling');
set(t,'fontweight','bold');
subplot(1,3,2);mlishow(BOXMli(:,:,npage),sc,exp);axis image off; 
t=title ('Boxcar Despeckling');
set(t,'fontweight','bold');
subplot(1,3,3);mlishow(mlistack.datastack(:,:,npage),sc,exp);axis image off; 
t=title ('Full Speckle');
set(t,'fontweight','bold');

%Coherence
figure(3)
clf;
npage =1;
subplot(1,3,1);imagesc(Biascorrcoh(:,:,npage),[0,1]);axis image off; 
t=title ('Adp. Coherence (Second kind statistic)');
set(t,'fontweight','bold');
subplot(1,3,2);imagesc(Coh(:,:,npage),[0,1]);axis image off; 
t=title ('Adp. Coherence');
set(t,'fontweight','bold');
subplot(1,3,3);imagesc(Boxcoh(:,:,npage),[0,1]);axis image off; 
t=title ('Boxcar Coherence');
set(t,'fontweight','bold');
colormap jet

%SHP
figure(4);
clf;
imagesc(SHP.BroNum);
colormap('jet');
axis image off;
colorbar
t=title ('Homogeneous Pixel Number');
set(t,'fontweight','bold');

%SHP footprint for a given reference pixel
Footprint =[75,169];
SHP_FootPrint([mlipath,filesep,basemapname],SHP,Footprint);


for ii=5:-1:1
  figure(ii);
end;


% %accuracy validation for SHP selection 
% stacksize = 25;
% sigma  = 1000; %true intensity value
% simshp(stacksize,CalWin,sigma);
% 
% %accuracy validation for Bootstrapping coherence bias mitigation 
% B = 200; %bootstrapping replication
% Lshp = 5;%sample number in each SHP set
% simcoh=simcoh(B,Lshp);

