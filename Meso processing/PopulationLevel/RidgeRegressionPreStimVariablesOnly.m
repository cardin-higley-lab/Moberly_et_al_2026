%% This script analyzes visual data and performs ridge regression to determine the contribution of pre stimulus GRAbs cholinergic and behavioral variable activity during the trial to visual response
clear all; 
%% input folders 
outputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\DualMiceNewMaxV1DFF(1s)';%where the preprocessed trial delimited data are 
figuresFolder=fullfile(outputFolder,'Figures\VisualStimResponse'); %where you want to save the figures 
% input mice folder names 
MiceAnalyze=[{'grabAM10\imaging with 575 excitation'},{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'},{'grabAM07\imaging with 575 excitation'},{'grabAM06\imaging with 575 excitation'},{'grabAM05\imaging with 575 excitation'}];
Condition='NoDrug'; %'NoDrug','PreDrug','PostDrug' 
EEGRemove=[1]; % animal idx if you want to remove all EEG for this animal 
%% parameters 
params.fsspike2=5000; %spike2 sampling rate 
params.fsimaging=10; %imaging sampling rate
params.fspupilcam=10; %pupil cam sampling rate 
params.visDur=2;%visual stim duration in s
params.visITI=5; %visual stim iti in s 
params.runSpeedThresRun=0.02; %speed threshold in m/s to classify trial as running 
params.preEventWin=2; %pre event window in seconds 
params.postEventWin=5;%post event window in seconds 
params.baselineWin=2; %baseline window for nromalization 
params.uniqContrasts=[2 5 10 20 50 100]; % all contrasts presented 
params.preAnalyze=[-2 0];%pre stim window for analysis
params.postAnalyze=[0 2]; %post stim window for analysis 
params.signalsExtraction.sigs='RCaMP_AC';

%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end 
%% combine data across mice 
[Comb_BlueTrials]= combineData('Blue',outputFolder,MiceAnalyze,Condition,params);
[Comb_UVTrials]= combineData('UV',outputFolder,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials]= combineData('Green',outputFolder,MiceAnalyze,Condition,params);
end 
[Spike2Out]= combineSpike2Out(outputFolder,MiceAnalyze,Condition); %extract spike2 outputs 
%% use mean grabs response and mean behavioral variable during the entire stim trial 
% and  run ridge regression on an animal by animal basis 
postStimFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fsimaging)); %post stimulus acetylcholine window 
preStimFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fsimaging)); %pre stimulus acetylcholine window 
pupil=Comb_BlueTrials.visStim_pupilNorm; 
facePC1=Comb_BlueTrials.visStim_facePC1CorrNorm; 
runSpeed=Comb_BlueTrials.visStim_RunSpeed;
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
numAnimals=size(preEEGLowPower,2); 

for an=1:numAnimals 
for i=1:length(params.uniqContrasts)
       Contrastidx=params.uniqContrasts(i);
       combinedBlue=cell2mat(Comb_BlueTrials.viscontrast_NonNorm_maxV1DFF(an,Contrastidx)');
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
  
       combinedGreen=cell2mat(Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF(an,Contrastidx)'); 
       postStimGreen=nanmean(combinedGreen(postStimFrames,:),1);
       
       %get pre post run speeds 
       tmp=runSpeed{an}; 
       currIdx=Spike2Out.contrastId{an,Contrastidx};
       allSpeed=tmp(:,currIdx); clear tmp
       preStimSpeed=(nanmean(allSpeed(preRunFrames,:),1)); 
       postStimSpeed=(nanmean(allSpeed(postRunFrames,:),1));  
       
       %get a binary categorical variable of run vs sit 
       preStimRun=abs(preStimSpeed)>=params.runSpeedThresRun  ;     
       postStimRun=abs(postStimSpeed)>=params.runSpeedThresRun  ;     
       
       %get pre post pupil area
       tmp=pupil{an}; 
       allPupil=tmp(:,currIdx); clear tmp
       preStimPupil=(nanmean(allPupil(prePupilFrames,:),1)); 
       postStimPupil=(nanmean(allPupil(postPupilFrames,:),1)); 
       
       %get pre post face PC1 energy 
       tmp=facePC1{an}; 
       allFace=tmp(:,currIdx); clear tmp
       preStimFace=(nanmean(allFace(prePupilFrames,:),1)); 
       postStimFace=(nanmean(allFace(postPupilFrames,:),1)); 
       
       %get pre post high and low EEG, replace bad eeg trials with the
       %median EEG 
       goodTrials=cleanIdxEEG{an}; 
       preEEGLowPower{an}(:,goodTrials==0)=median(preEEGLowPower{an}(:,goodTrials==1)); 
       preStimEEGLowPower=preEEGLowPower{an}(:,currIdx); 
       postEEGLowPower{an}(:,goodTrials==0)=median(postEEGLowPower{an}(:,goodTrials==1)); 
       postStimEEGLowPower=postEEGLowPower{an}(:,currIdx); 
       preEEGHighPower{an}(:,goodTrials==0)=median(preEEGHighPower{an}(:,goodTrials==1)); 
       preStimEEGHighPower=preEEGHighPower{an}(:,currIdx); 
       postEEGHighPower{an}(:,goodTrials==0)=median(postEEGHighPower{an}(:,goodTrials==1)); 
       postStimEEGHighPower=postEEGHighPower{an}(:,currIdx); 
       %% set up regressors 
       y{i}=postStimGreen'; 
       x1{i}=preStimBlue';      
       x2{i}=preStimSpeed'; 
       x3{i}=preStimPupil'; 
       x4{i}=preStimFace'; 
       x5{i}=preStimEEGLowPower'; 
       x6{i}=preStimEEGHighPower'; 
              
       contrast{i}=repmat(log10(Contrastidx),length(y{i}),1); %take a log of contrasts  ; 
end 

%include contrast in the linear model but exclude interaction with contrast for model simplicity 
% combine data across all contrasts 
y1=normalize(cell2mat(y')); 
xa0=normalize(cell2mat(contrast')); 
xa1=normalize(cell2mat(x1')); 
xa2=normalize(cell2mat(x2')); 
xa3=normalize(cell2mat(x3')); 
xa4=normalize(cell2mat(x4')); 
xa5=normalize(cell2mat(x5')); 
xa6=normalize(cell2mat(x6')); 


% build a linear regression model including contrast term,grabs pre and post,
% behavioral variables pre and post, and pre post interaction (general
% linear regression). Exclude EEG from the model for animals that are really bad
if ismember(an,EEGRemove)
X =  [xa0 xa1 xa2 xa3 xa4];
RegressOutput.Linmdl{an} = fitlm(X,y1); 
else
X =  [xa0 xa1 xa2 xa3 xa4 xa5 xa6 ];
RegressOutput.Linmdl{an} = fitlm(X,y1); 
end 
 
 %% fit ridge regression model to imaging data
[RegressOutput.ridgeVals(an), RegressOutput.ridgeBeta{an},RegressOutput.ridgeconv(an)] = ridgeMML(y1, X, true); %get ridge penalties and beta weights.
Vm = (X * RegressOutput.ridgeBeta{an})';
corrMat = corr(y1,Vm');
RegressOutput.RidgeR2(an)=corrMat.*corrMat; %compute unadjusted non-corssvalidated explained variance

%calculate 10-fold crossValidated Model single variable contribution vs unique contribution 
%full model 
randIdx = randperm(size(y1,1)); %generate randum number index
[~,~,RegressOutput.cR2_Full(an)]=crossValRidgeModel(y1,X,10,randIdx); 
fullIdx=true(1,size(X,2)); 
%contrast 
idx=1;
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx); 
%[~,~,RegressOutput.cR2_contrastS(an)]=crossValRidgeModel(y1,Xn,10);% single variable (Exclude for now because the algorithm gets stuck sometiems because probably can't find a good solution with one regressor and few data points) 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_contrastR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); %unique contribution 
RegressOutput.contrastU(an)=1-(RegressOutput.cR2_contrastR(an)/RegressOutput.cR2_Full(an)); 
%GRABs
idx=[2];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_GrabsS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_GrabsR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.GrabsU(an)=1-(RegressOutput.cR2_GrabsR(an)/RegressOutput.cR2_Full(an)); 
%locomotion
idx=[3];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_wheelSpeedS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_wheelSpeedR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.wheelSpeedU(an)=1-(RegressOutput.cR2_wheelSpeedR(an)/RegressOutput.cR2_Full(an)); 
%pupil
idx=[4];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_pupilS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_pupilR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.pupilU(an)=1-(RegressOutput.cR2_pupilR(an)/RegressOutput.cR2_Full(an)); 
 
%face PC1
idx=[5];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_faceS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_faceR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.faceU(an)=1-(RegressOutput.cR2_faceR(an)/RegressOutput.cR2_Full(an)); 

% EEG low power and high power 
if ~ismember(an,EEGRemove)
idx=[6];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegLowS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_eegLowR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.eegLowU(an)=1-(RegressOutput.cR2_eegLowR(an)/RegressOutput.cR2_Full(an));    

idx=[7];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegHighS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_eegHighR(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.eegHighU(an)=1-(RegressOutput.cR2_eegHighR(an)/RegressOutput.cR2_Full(an));    

else
RegressOutput.cR2_eegLowS(an)=NaN; 
RegressOutput.cR2_eegLowR(an)=NaN;
RegressOutput.eegLowU(an)=NaN;
RegressOutput.cR2_eegHighS(an)=NaN;
RegressOutput.cR2_eegHighR(an)=NaN;
RegressOutput.eegHighU(an)=NaN; 
end 

% partial R2 excluding all other behavioral variables 
if ~ismember(an,EEGRemove)
idx=[3,4,5,6,7];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegLowS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_allBehavVars(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.allBehavVarsU(an)=1-(RegressOutput.cR2_allBehavVars(an)/RegressOutput.cR2_Full(an));    
else 
idx=[3,4,5];
subidx=fullIdx; subidx(idx)=false; 
Xn=X(:,idx);
%[~,~,RegressOutput.cR2_eegLowS(an)]=crossValRidgeModel(y1,Xn,10); 
Xn = X(:,subidx);
[~,~,RegressOutput.cR2_allBehavVars(an)]=crossValRidgeModel(y1,Xn,10,randIdx); 
RegressOutput.allBehavVarsU(an)=1-(RegressOutput.cR2_allBehavVars(an)/RegressOutput.cR2_Full(an));  
end 

clearvars x* y*
end 
% %make box plot of cross valideated R2 
% allVars_SingleModel=[RegressOutput.cR2_contrastS;RegressOutput.cR2_GrabsS;RegressOutput.cR2_wheelSpeedS;RegressOutput.cR2_pupilS;RegressOutput.cR2_faceS;RegressOutput.cR2_eegLowS;RegressOutput.cR2_eegHighS]; 
% h1=figure; boxplot(allVars_SingleModel','whisker',2); xticklabels([{'Contrast'},{'GRABs'},{'Locomotion'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'}]);xtickangle(90);ylabel('R2');  title('SingleVar');

allVars_UniqueModel=[RegressOutput.contrastU;RegressOutput.GrabsU;RegressOutput.wheelSpeedU;RegressOutput.pupilU;RegressOutput.faceU;RegressOutput.eegLowU;RegressOutput.eegHighU;]; 
h2=figure; boxplot(allVars_UniqueModel','whisker', 2); xticklabels([{'Contrast'},{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'},]);xtickangle(90);ylabel('PartialR2 (Cross-validated)'); title('UniqueContibution'); 
%significance testing
data=allVars_UniqueModel'; 
[ptstat_all,pdiff_all]=permutePairedTest(data(:,2:end), 10000); 


% make box plot of beta values
All_Betas=nan(numAnimals,7); 
for j=1:numAnimals 
    currData=RegressOutput.ridgeBeta{j}; 
    All_Betas(j,1:length(currData))=currData; 
end 
h3=figure; boxplot(All_Betas,'whisker',2); xticklabels([{'Contrast'},{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'},]);xtickangle(90);ylabel('Beta');  title('Ridge-Betas');

[ptstat_beta,pbeta]=permutePairedTest(All_Betas(:,2:end), 10000); 


% compare GRABs with all other behavioral variables only 
allVars_UniqueModel=[RegressOutput.GrabsU;RegressOutput.allBehavVarsU]; 
h4=figure; boxplot(allVars_UniqueModel','whisker', 2); xticklabels([{'GRABs'},{'AllBehavVars'},]);xtickangle(90);ylabel('PartialR2 (Cross-validated)'); title('UniqueContibution'); 
%significance testing
data=allVars_UniqueModel'; 
[ptstat,pdiff]=permutePairedTest(data, 10000); 
