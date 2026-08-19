%% This script analyzes visual data and performs ridge regression to determine the contribution of mean GRAbs cholinergic and behavioral variable activity during the trial to visual response
clear all; 
%% input folders 
outputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\DualMiceNewMaxV1DFF(1s)';
outputFolder1='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\VisControl\DualMiceNewMaxV1DFFVisStimControlSpont';%where the preprocessed trial delimited data are 
figuresFolder=fullfile(outputFolder,'Figures\VisualStimResponse'); %where you want to save the figures 
% input mice folder names 
MiceAnalyze=[{'grabAM10\imaging with 575 excitation'},{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'},{'grabAM07\imaging with 575 excitation'},{'grabAM06\imaging with 575 excitation'},{'grabAM05\imaging with 575 excitation'}];
Condition='NoDrug'; %'NoDrug','PreDrug','PostDrug' 
EEGRemove=[1]; % animal idx if you want to remove all EEG for this animal 
%% parameters 
%% parameters 
params.fsspike2=5000; %spike2 sampling rate 
params.fsimaging=10; %imaging sampling rate
params.fspupilcam=10; %pupil cam sampling rate 
params.visDur=2;%visual stim duration in s
params.visITI=5; %visual stim iti in s 
params.runSpeedThresRun=0.02; %speed threshold in m/s to classify trial as running 
params.preEventWin=2; %pre event window in seconds 
params.postEventWin=5;%post event window in seconds 
params.baselineWin=[0 2]; %baseline window for nromalization 
params.uniqContrasts=[1 2 5 10 20 50 100]; % all contrasts presented , 1% corresponds to 0% pseudo trials 
params.preAnalyze=[-1 0];%pre stim window for GRABs analysis
params.postAnalyze=[0 1]; %post stim window for GRABs analysis 
params.postAnalyze1=[0 1];%post stim window for RCaMP analysis
params.signalsExtraction.sigs='RCaMP_AC';

%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end 
%% combine data across mice 
[Comb_BlueTrials]= combineData_vis('Blue',outputFolder,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials]= combineData_vis('Green',outputFolder,MiceAnalyze,Condition,params);
end 
[Spike2Out]= combineSpike2Out(outputFolder,MiceAnalyze,Condition); %extract spike2 outputs 

%combine control data across mice 
[Comb_BlueTrials1]= combineData_vis('Blue',outputFolder1,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials1]= combineData_vis('Green',outputFolder1,MiceAnalyze,Condition,params);
end 
[Spike2Out1]= combineSpike2Out(outputFolder1,MiceAnalyze,Condition); %extract spike2 outputs 

%% combine control data with experimental data 
blue=Comb_BlueTrials1.viscontrast_NonNorm_LeftVis_dffIntp;
green=Comb_GreenTrials1.viscontrast_DiffNorm_maxV1DFF;
spike2Idx=Spike2Out1.contrastId;
%extract the bottom 3 pseudo contrast trials (~100trials) from the spont
%session and include it as 0%contrast (coded as 1%) 
for i=1:size(blue,1)
    currDataB=cell2mat(blue(i,:));
    currDataG=cell2mat(green(i,:));   
    spike2I=cell2mat(spike2Idx(i,:)'); 
    controlDataBlue{i}=currDataB(:,1:100); 
    controlDataGreen{i}=currDataG(:,1:100);
    controlSpike2Idx{i}=spike2I(1:100);  
end 
combinedBlueAll=Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp;
combinedGreenAll=Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF;
combinedBlueAll(:,1)=controlDataBlue; %add the 0% pseudo trial data from spontaneous sessions 
combinedGreenAll(:,1)=controlDataGreen; %add the 0% pseudo trial data from spontaneous sessions 
%% use mean grabs response and mean behavioral variable during the entire stim trial 
% and  run ridge regression on an animal by animal basis 
postStimFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fsimaging)); %post stimulus acetylcholine window 
postStimFrames1=(((params.postAnalyze1(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze1(2)+params.preEventWin)*params.fsimaging)); %post stimulus RCaMP window 
preStimFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fsimaging)); %pre stimulus acetylcholine window 

pupil=Comb_BlueTrials.visStim_pupilNorm; 
pupilC=Comb_BlueTrials1.visStim_pupilNorm; %control 
facePC1=Comb_BlueTrials.visStim_facePC1CorrNorm; 
facePC1C=Comb_BlueTrials1.visStim_facePC1CorrNorm; %control
runSpeed=Comb_BlueTrials.visStim_RunSpeed;
runSpeedC=Comb_BlueTrials1.visStim_RunSpeed;%control
preRunFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fsspike2)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fsspike2)); %pre stimulus spike2 window  
postRunFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fsspike2)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fsspike2)); %post stimulus spike2 window 
prePupilFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fspupilcam)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fspupilcam)); %pre stimulus pupilcam window 
postPupilFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fspupilcam)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fspupilcam)); %post stimulus pupilcam window 
% load EEG, clean up trials, and calculate bandpower in high and low freqs
EEG=Comb_BlueTrials.visStim_EEG; 
zThresh1=2; zThresh2=5; %Z-score thresholds for removing trials with artifacts 
EventDurAn=[-params.preAnalyze(1) params.postAnalyze(2)];%determine whether EEG is good or bad only during this time interval around event;
preEventDur=params.preEventWin; %length of preEvent window 
[cleanEEG,cleanIdxEEG]= cleanupEEG(EEG,zThresh1,zThresh2,EventDurAn,preEventDur);
preEEGLowPower=cellfun(@(x) bandpower(x(preRunFrames,:),params.fsspike2,[1 10]),EEG,'UniformOutput',false);
postEEGLowPower=cellfun(@(x) bandpower(x(postRunFrames,:),params.fsspike2,[1 10]),EEG,'UniformOutput',false);
trialEEGLowPower=cellfun(@(x) bandpower(x([preRunFrames postRunFrames],:),params.fsspike2,[1 10]),EEG,'UniformOutput',false);
preEEGHighPower=cellfun(@(x) bandpower(x(preRunFrames,:),params.fsspike2,[30 100]),EEG,'UniformOutput',false);
postEEGHighPower=cellfun(@(x) bandpower(x(postRunFrames,:),params.fsspike2,[30 100]),EEG,'UniformOutput',false);
trialEEGHighPower=cellfun(@(x) bandpower(x([preRunFrames postRunFrames],:),params.fsspike2,[30 100]),EEG,'UniformOutput',false);

EEGC=Comb_BlueTrials1.visStim_EEG; %control 
[cleanEEGC,cleanIdxEEGC]= cleanupEEG(EEGC,zThresh1,zThresh2,EventDurAn,preEventDur);
preEEGLowPowerC=cellfun(@(x) bandpower(x(preRunFrames,:),params.fsspike2,[1 10]),EEGC,'UniformOutput',false);
postEEGLowPowerC=cellfun(@(x) bandpower(x(postRunFrames,:),params.fsspike2,[1 10]),EEGC,'UniformOutput',false);
trialEEGLowPowerC=cellfun(@(x) bandpower(x([preRunFrames postRunFrames],:),params.fsspike2,[1 10]),EEGC,'UniformOutput',false);
preEEGHighPowerC=cellfun(@(x) bandpower(x(preRunFrames,:),params.fsspike2,[30 100]),EEGC,'UniformOutput',false);
postEEGHighPowerC=cellfun(@(x) bandpower(x(postRunFrames,:),params.fsspike2,[30 100]),EEGC,'UniformOutput',false);
trialEEGHighPowerC=cellfun(@(x) bandpower(x([preRunFrames postRunFrames],:),params.fsspike2,[30 100]),EEGC,'UniformOutput',false);
numAnimals=size(preEEGLowPower,2); 

for i=1:length(params.uniqContrasts)
for an=1:numAnimals 
       Contrastidx=params.uniqContrasts(i);
       combinedBlue=cell2mat(combinedBlueAll(an,Contrastidx)');
       meanStimBlue=(nanmean(combinedBlue([preStimFrames,postStimFrames],:),1)); 
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
       frames=[preStimFrames,postStimFrames]; 
       combinedBlue = fillmissing(combinedBlue,'linear',1,'EndValues','nearest');
       data=combinedBlue(frames,:);
       rhoBlue=(corr(data,frames','type','Spearman')); %gives an index for whether cholingergic activity is increasing/decreasing during trial 
       
       combinedGreen=cell2mat(combinedGreenAll(an,Contrastidx)');  
       postStimGreen=nanmean(combinedGreen(postStimFrames1,:),1);
       
       %get pre post run speeds 
       if Contrastidx ==1  % for 0% contrast 
       tmp=runSpeedC{an};
       currIdx=controlSpike2Idx{an};
       else % for all other contrasts 
       tmp=runSpeed{an}; 
       currIdx=Spike2Out.contrastId{an,Contrastidx};
       end 
       allSpeed=tmp(:,currIdx); clear tmp
       meanStimSpeed=(nanmean(allSpeed([preRunFrames,postRunFrames],:),1)); 
       allSpeed = fillmissing(allSpeed,'linear',1,'EndValues','nearest');
       frames=[preRunFrames,postRunFrames]; 
       data=allSpeed(frames,:);     
       rhoSpeed=corr(data,frames','type','Spearman'); %gives an index for whether speed is increasing/decreasing during trial 
       
       %get a binary categorical variable of run vs sit  
       meanStimRun=double(abs(meanStimSpeed)>=params.runSpeedThresRun); 
       
       %get pre post pupil area
       if Contrastidx ==1  % for 0% contrast 
       tmp=pupilC{an}; 
       else
       tmp=pupil{an}; 
       end  
       allPupil=tmp(:,currIdx); clear tmp
       meanStimPupil=(nanmean(allPupil([prePupilFrames,postPupilFrames],:),1)); 
       allPupil = fillmissing(allPupil,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       data=allPupil(frames,:);    
       rhoPupil=corr(data,frames','type','Spearman');
       
       %get pre post face PC1 energy 
       if Contrastidx ==1  % for 0% contrast 
       tmp=facePC1C{an};    
       else
       tmp=facePC1{an}; 
       end 
       allFace=tmp(:,currIdx); clear tmp
       meanStimFace=(nanmean(allFace([prePupilFrames,postPupilFrames],:),1)); 
       allFace= fillmissing(allFace,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       data=allFace(frames,:);     
       rhoFace=corr(data,frames','type','Spearman');
       
       %get pre post high and low EEG, replace bad eeg trials with the
       %median EEG 
       if Contrastidx ==1
           goodTrials=cleanIdxEEGC{an};
           preEEGLowPower1=preEEGLowPowerC{an};
           postEEGLowPower1=postEEGLowPowerC{an};
           trialEEGLowPower1=trialEEGLowPowerC{an};
           preEEGHighPower1=preEEGHighPowerC{an};
           postEEGHighPower1=postEEGHighPowerC{an};
           trialEEGHighPower1=trialEEGHighPowerC{an};
       else
           goodTrials=cleanIdxEEGC{an};
           preEEGLowPower1=preEEGLowPower{an};
           postEEGLowPower1=postEEGLowPower{an};
           trialEEGLowPower1=trialEEGLowPower{an};
           preEEGHighPower1=preEEGHighPower{an};
           postEEGHighPower1=postEEGHighPower{an};
           trialEEGHighPower1=trialEEGHighPower{an};
       end
       
       preEEGLowPower1(:,goodTrials==0)=median(preEEGLowPower1(:,goodTrials==1));
       preStimEEGLowPower=preEEGLowPower1(:,currIdx);
       postEEGLowPower1(:,goodTrials==0)=median(postEEGLowPower1(:,goodTrials==1));
       postStimEEGLowPower=postEEGLowPower1(:,currIdx);
       trialEEGLowPower1(:,goodTrials==0)=median(trialEEGLowPower1(:,goodTrials==1));
       trialStimEEGLowPower=trialEEGLowPower1(:,currIdx);
       
       preEEGHighPower1(:,goodTrials==0)=median(preEEGHighPower1(:,goodTrials==1));
       preStimEEGHighPower=preEEGHighPower1(:,currIdx);
       postEEGHighPower1(:,goodTrials==0)=median(postEEGHighPower1(:,goodTrials==1));
       postStimEEGHighPower=postEEGHighPower1(:,currIdx);
       trialEEGHighPower1(:,goodTrials==0)=median(trialEEGHighPower1(:,goodTrials==1));
       trialStimEEGHighPower=trialEEGHighPower1(:,currIdx);
       %% set up regressors 
       y1=normalize(postStimGreen)';      
       xa1=normalize(meanStimBlue)';      
       xa2=normalize(meanStimSpeed)';      
       xa3=normalize(meanStimPupil)';    
       xa4=normalize(meanStimFace)';    
       xa5=normalize(trialStimEEGLowPower)';      
       xa6=normalize(trialStimEEGHighPower)';  
      
% build a linear regression model including contrast term,grabs pre and post,
% behavioral variables pre and post, and pre post interaction (general
% linear regression). Exclude EEG from the model for animals that are really bad
if ismember(an,EEGRemove)
X =  [xa1 xa2 xa3 xa4];
RegressOutput.Linmdl{i,an} = fitlm(X,y1); 
else
X =  [xa1 xa2 xa3 xa4 xa5 xa6 ];
RegressOutput.Linmdl{i,an} = fitlm(X,y1); 
end 
 
 %% fit ridge regression model to imaging data
[RegressOutput.ridgeVals(i,an), ridgeBeta,ridgeconv] = ridgeMML(y1, X, true); %get ridge penalties and beta weights.
Vm = (X * ridgeBeta)';
corrMat = corr(y1,Vm');
RegressOutput.RidgeR2(i,an)=corrMat.*corrMat; %compute unadjusted non-corssvalidated explained variance

if ismember(an,EEGRemove)
    RegressOutput.ridgeBeta{i,an}=[ridgeBeta; NaN; NaN];
else 
    RegressOutput.ridgeBeta{i,an}=ridgeBeta; 
end 

%calculate 10-fold crossValidated Model single variable contribution vs unique contribution 
%full model 
randIdx = randperm(size(y1,1)); %generate randum number index
[~,~,RegressOutput.cR2_Full(i,an)]=crossValRidgeModel(y1,X,10,randIdx); 
fullIdx=true(1,size(X,2)); 
%GRABs
idx=[1];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_GrabsS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_GrabsR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.GrabsU(i,an)=1-(RegressOutput.cR2_GrabsR(i,an)/RegressOutput.cR2_Full(i,an)); 
%locomotion
idx=[2];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_wheelSpeedS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_wheelSpeedR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.wheelSpeedU(i,an)=1-(RegressOutput.cR2_wheelSpeedR(i,an)/RegressOutput.cR2_Full(i,an)); 
%pupil
idx=[3];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_pupilS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_pupilR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.pupilU(i,an)=1-(RegressOutput.cR2_pupilR(i,an)/RegressOutput.cR2_Full(i,an)); 
 
%face PC1
idx=[4];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_faceS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_faceR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.faceU(i,an)=1-(RegressOutput.cR2_faceR(i,an)/RegressOutput.cR2_Full(i,an)); 

% EEG low power and high power 
if ~ismember(an,EEGRemove)
idx=[5];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegLowS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_eegLowR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.eegLowU(i,an)=1-(RegressOutput.cR2_eegLowR(i,an)/RegressOutput.cR2_Full(i,an));    

idx=[6];
subidx=fullIdx; subidx(idx)=false; 
%Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegHighS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_eegHighR(i,an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.eegHighU(i,an)=1-(RegressOutput.cR2_eegHighR(i,an)/RegressOutput.cR2_Full(i,an));    

else
RegressOutput.cR2_eegLowS(i,an)=NaN; 
RegressOutput.cR2_eegLowR(i,an)=NaN;
RegressOutput.eegLowU(i,an)=NaN;
RegressOutput.cR2_eegHighS(i,an)=NaN;
RegressOutput.cR2_eegHighR(i,an)=NaN;
RegressOutput.eegHighU(i,an)=NaN; 
end 


clearvars x* y*
end 
% make box plot of cross valideated R2 
allVars_UniqueModel=[RegressOutput.GrabsU(i,:);RegressOutput.wheelSpeedU(i,:);RegressOutput.pupilU(i,:);RegressOutput.faceU(i,:);RegressOutput.eegLowU(i,:);RegressOutput.eegHighU(i,:);]; 
allVars_UniqueModel=allVars_UniqueModel'; 
h2=figure; boxplot(allVars_UniqueModel,'whisker', 2); xticklabels([{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'},]);xtickangle(90);ylabel('PartialR2 (Cross-validated)'); title(strcat('UniqueContibution',num2str(Contrastidx))); 


% make box plot of beta values
allVars_Beta=(cell2mat(RegressOutput.ridgeBeta(i,:)))'; 
h3=figure; boxplot(allVars_Beta,'whisker',2); xticklabels([{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'},]);xtickangle(90);ylabel('Beta');  title(strcat('Beta',num2str(Contrastidx))); 

%histogram of R2 
figure; hist(RegressOutput.cR2_Full(i,:))
xlabel('cR2_Full'); ylabel('count');title(strcat('cR2_Full',num2str(Contrastidx)))
end 

%plot full model cR2 as a function of contrast 
contrastLabels=[0 2 5 10 20 50 100]; 
cR2=RegressOutput.cR2_Full;
cR2=cR2'; 
meanCont=nanmean(cR2); 
semCont=nanstd(cR2)./sqrt(size(cR2,1)); 
figure;errorbar(meanCont,semCont);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('FullModelcR2'); 


%plot contribution for grabs only as a function of contrast 
contrastLabels=[0 2 5 10 20 50 100]; 
contribut=RegressOutput.GrabsU;
contribut=contribut'; 
contribut(contribut<0)=0; %set the contributions less than 0 to 0 coz it's not meaningufl 
meanCont=nanmean(contribut); 
semCont=nanstd(contribut)./sqrt(size(contribut,1)); 
figure;errorbar(meanCont,semCont);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('RelativeContribution'); 


%plot beta for grabs only as a function of contrast
Beta=cell2mat(cellfun(@(x) x(1,1),RegressOutput.ridgeBeta,'UniformOutput',false));
Beta=Beta'; 
meanB=mean(Beta); 
semB=std(Beta)./sqrt(size(Beta,1)); 
figure;errorbar(meanB,semB);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('Beta'); 
