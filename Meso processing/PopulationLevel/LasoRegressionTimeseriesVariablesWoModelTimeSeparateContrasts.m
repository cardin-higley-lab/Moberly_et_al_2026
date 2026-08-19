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
params.preAnalyze=[0 0.1];%pre stim window for analysis
params.postAnalyze=[0.1 1]; %post stim window for analysis 
params.signalsExtraction.sigs='RCaMP_AC';
%eeg parameters 
win=0.5; step=0.05;
movingwin=[win step]; % set the moving window params
eegparams.Fs=params.fsspike2; % sampling frequency
eegparams.fpass=[1 100]; % frequencies of
eegparams.tapers=[3 5]; % tapers
eegparams.trialave=0; % average over trials
%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master\chronux_2_12'));     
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
EEGC=Comb_BlueTrials1.visStim_EEG; %control 
[cleanEEGC,cleanIdxEEGC]= cleanupEEG(EEGC,zThresh1,zThresh2,EventDurAn,preEventDur);
numAnimals=length(EEG); 
for i=1:length(params.uniqContrasts)
for an=1:numAnimals 
       Contrastidx=params.uniqContrasts(i);
       combinedBlue=cell2mat(combinedBlueAll(an,Contrastidx)');
       combinedGreen=cell2mat(combinedGreenAll(an,Contrastidx)');             
       frames=[preStimFrames,postStimFrames];
       [~,postFrames]=intersect(frames,postStimFrames);
      
       %blue and green imaging data 
       combinedBlue=fillmissing(combinedBlue,'linear',1,'EndValues','nearest');      
       combinedGreen =fillmissing(combinedGreen,'linear',1,'EndValues','nearest');
       combinedBlue=combinedBlue(frames,:); 
       combinedGreen=combinedGreen(frames,:); 
       numTrials=size(combinedGreen,2);
       imaging_time=frames/params.fsimaging;          
       
       %get pre post run speeds 
       if Contrastidx ==1  % for 0% contrast 
       tmp=runSpeedC{an};
       currIdx=controlSpike2Idx{an};
       else % for all other contrasts 
       tmp=runSpeed{an}; 
       currIdx=Spike2Out.contrastId{an,Contrastidx};
       end 
       allSpeed=tmp(:,currIdx); clear tmp
       allSpeed = fillmissing(allSpeed,'linear',1,'EndValues','nearest');
       frames=[preRunFrames,postRunFrames]; 
       allSpeed=allSpeed(frames,:); 
       allSpeed_time=frames/params.fsspike2;       
       allSpeed_interp=interp1(allSpeed_time,allSpeed,imaging_time); 
       
       %get pre post pupil area
       if Contrastidx ==1  % for 0% contrast 
       tmp=pupilC{an}; 
       else
       tmp=pupil{an}; 
       end 
       allPupil=tmp(:,currIdx); clear tmp     
       allPupil = fillmissing(allPupil,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       allPupil=allPupil(frames,:);  
       
       %get pre post face PC1 energy 
       if Contrastidx ==1  % for 0% contrast 
       tmp=facePC1C{an};    
       else
       tmp=facePC1{an}; 
       end 
       allFace=tmp(:,currIdx); clear tmp
       allFace= fillmissing(allFace,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       allFace=allFace(frames,:); 
       
       %get EEG power in low and high fequencies replace bad eeg trials with the
       %median EEG 
       if Contrastidx ==1  % for 0% contrast 
       tmp=EEGC{an}; 
       cleanTrials=cleanIdxEEGC; 
       else       
       tmp=EEG{an}; 
       cleanTrials=cleanIdxEEG; 
       end 
       
       allEEG=tmp(:,currIdx); clear tmp
       [S1,t,f]=mtspecgramc(allEEG,movingwin,eegparams);    
       LowPower=squeeze(nanmean(S1(:,f>1 & f<10,:),2)); 
       HighPower=squeeze(nanmean(S1(:,f>30 & f<100,:),2));      
       allEEGHigh_interp=interp1(t,HighPower,imaging_time,'linear','extrap'); 
       allEEGLow_interp=interp1(t,LowPower,imaging_time,'linear','extrap'); 
       
       %replace bad trials with median across trials 
       goodTrials=cleanTrials{an}; 
       goodTrials=goodTrials(currIdx);      
       trialEEGLowPower=allEEGLow_interp;  
       trialEEGLowPower(:,goodTrials==0)=repmat(median(trialEEGLowPower(:,goodTrials==1),2),1,sum(goodTrials==0));      
       trialEEGHighPower=allEEGHigh_interp; 
       trialEEGHighPower(:,goodTrials==0)=repmat(median(trialEEGHighPower(:,goodTrials==1),2),1,sum(goodTrials==0)); 
 
       %% set up regressors 
       %standardize variables to have mean 0  
       %y1=normalize(combinedGreen); 
       y1=reshape(normalize(combinedGreen(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa1=normalize(combinedBlue); 
       xa1=reshape(normalize(combinedBlue(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa2=normalize(allSpeed_interp); 
       xa2=reshape(normalize(allSpeed_interp(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa3=normalize(allPupil);
       xa3=reshape(normalize(allPupil(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa4=normalize(allFace);
       xa4=reshape(normalize(allFace(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa5=normalize(trialEEGLowPower);
       xa5=reshape(normalize(trialEEGLowPower(:)),size(combinedGreen,1),size(combinedGreen,2));
       %xa6=normalize(trialEEGHighPower);  
       xa6=reshape(normalize(trialEEGHighPower(:)),size(combinedGreen,1),size(combinedGreen,2));
       
% build a linear regression model including contrast term,grabs pre and post,
% behavioral variables pre and post, and pre post interaction (general
% linear regression). Exclude EEG from the model for animals that are really bad
Y=reshape(y1,1,size(y1,1),size(y1,2));  
if ismember(an,EEGRemove)
X=cat(3,xa1,xa2,xa3,xa4);
X=permute(X,[3,1,2]);
predictors_labels =[ 1 2 3 4]; 

else
X=cat(3,xa1,xa2,xa3,xa4,xa5,xa6); 
X=permute(X,[3,1,2]);
predictors_labels = [ 1 2 3 4 5,6];  
end 
%% fit model with lasso and do 10fold cross validation 
X_tmp=reshape(X,size(X,1),size(X,2)*size(X,3)); 
RegressOutput.Linmdl{i,an} = fitlm(X_tmp',Y(:)); 

foldsNum = 10; % 
[res_test, res_train, model_partial_x, model_partial_x0, model_full_x, modelfull_x0,model_single_x, modelsingle_x0] = ...
    LASSO_modeling_trials_data(X, Y, predictors_labels, foldsNum);

RegressOutput.cR2_Full(i,an)=squeeze(mean(res_test.R2full, 2)); 
RegressOutput.cR2_partial{i,an}=squeeze(mean(res_test.R2partial, 3));
contribution= max(1 -(RegressOutput.cR2_partial{i,an}./RegressOutput.cR2_Full(i,an)), 0);
cR2_single=squeeze(mean(res_test.R2single, 3));
if ismember(an,EEGRemove)
    RegressOutput.contribution{i,an}=[contribution,NaN,NaN]; 
    RegressOutput.lassoBeta{i,an}=[squeeze(nanmean(model_full_x,3)); NaN; NaN];
    RegressOutput.cR2_single{i,an}=[cR2_single,NaN,NaN]; 
else 
    RegressOutput.contribution{i,an}=contribution;
    RegressOutput.lassoBeta{i,an}=squeeze(nanmean(model_full_x,3));
    RegressOutput.cR2_single{i,an}=[cR2_single]; 
end 

clearvars x* y* X Y
end 
% %make box plot of cross valideated R2 

% allVars_UniqueModel=cell2mat(RegressOutput.contribution(i,:)'); 
% h2=figure; boxplot(allVars_UniqueModel,'whisker', 2); xticklabels([{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'}]);xtickangle(90);ylabel('PartialContr (CV)'); title(strcat('UniqueContibution',num2str(Contrastidx))); 
% %significance testing
% data=allVars_UniqueModel'; 
% [ptstat_all,pdiff_all]=permutePairedTest(data(:,2:end), 10000); 
% 
% allVars_Beta=(cell2mat(RegressOutput.lassoBeta(i,:)))'; 
% h3=figure; boxplot(allVars_Beta,'whisker', 2); xticklabels([{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'EEGLow'},{'EEGHigh'}]);xtickangle(90);ylabel('Beta'); title(strcat('Beta',num2str(Contrastidx))); 
% %significance testing
% data=allVars_UniqueModel'; 
% [ptstat_all,pdiff_all]=permutePairedTest(data(:,2:end), 10000);
% 
% figure;hist(RegressOutput.cR2_Full(i,:));
% xlabel('cR2_Full'); ylabel('count');title(strcat('cR2_Full',num2str(Contrastidx))); 

end 
%plot full model cR2 as a function of contrast 
contrastLabels=[0 2 5 10 20 50 100]; 
cR2=RegressOutput.cR2_Full;
cR2=cR2'; 
meanCont=nanmean(cR2); 
semCont=nanstd(cR2)./sqrt(size(cR2,1)); 
figure;errorbar(meanCont,semCont);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('FullModelcR2'); 

h1=figure; 
for i=1:6
%plot contribution for grabs only as a function of contrast 
contrastLabels=[0 2 5 10 20 50 100]; 
contribut=cell2mat(cellfun(@(x) x(i),RegressOutput.contribution,'UniformOutput',false));
contribut=contribut'; 
meanCont=nanmean(contribut); 
semCont=nanstd(contribut)./sqrt(size(contribut,1)); 
subplot(3,2,i);errorbar(meanCont,semCont);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('RelativeContribution'); 
end 

h2=figure; 
for i=1:6
%plot single model R2 for grabs only as a function of contrast 
contrastLabels=[0 2 5 10 20 50 100]; 
singleR2=cell2mat(cellfun(@(x) x(i),RegressOutput.cR2_single,'UniformOutput',false));
singleR2=singleR2'; 
meanCont=nanmean(singleR2); 
semCont=nanstd(singleR2)./sqrt(size(singleR2,1)); 
subplot(3,2,i);errorbar(meanCont,semCont);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('SingleModelR2'); 
end 


h3=figure; 
for i=1:6
%plot beta for grabs only as a function of contrast
Beta=cell2mat(cellfun(@(x) x(i),RegressOutput.lassoBeta,'UniformOutput',false));
Beta=Beta'; 
meanB=nanmean(Beta); 
semB=nanstd(Beta)./sqrt(size(Beta,1)); 
subplot(3,2,i);errorbar(meanB,semB);xticks(1:length(contrastLabels)); xticklabels(num2cell(contrastLabels)); xlabel('Contrast%'); ylabel('Beta'); 
end 