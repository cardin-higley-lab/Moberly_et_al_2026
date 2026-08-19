%% This script analyzes visual data and performs ridge regression to determine the contribution of mean GRAbs cholinergic and behavioral variable activity during the trial to visual response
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
params.baselineWin=[0 2]; %baseline window for nromalization 
params.uniqContrasts=[2 5 10 20 50 100]; % all contrasts presented 
params.preAnalyze=[-2 0];%pre stim window for analysis
params.postAnalyze=[0 2]; %post stim window for analysis 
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
numAnimals=length(EEG); 

for an=1:numAnimals 
for i=1:length(params.uniqContrasts)
       Contrastidx=params.uniqContrasts(i);
       combinedBlue=cell2mat(Comb_BlueTrials.viscontrast_NonNorm_maxV1DFF(an,Contrastidx)');
       combinedGreen=cell2mat(Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF(an,Contrastidx)');             
       %contrast as timeseries 
       contrasts=zeros(size(combinedBlue,1),size(combinedBlue,2)); 
       contrasts(postStimFrames,:)=log10(Contrastidx);%take a log of contrasts 
       frames=[preStimFrames,postStimFrames];
       contrasts=contrasts(frames,:);
       [~,postFrames]=intersect(frames,postStimFrames);
      
       %blue and green imaging data 
       combinedBlue=fillmissing(combinedBlue,'linear',1,'EndValues','nearest');      
       combinedGreen =fillmissing(combinedGreen,'linear',1,'EndValues','nearest');
       frames=[preStimFrames,postStimFrames]; 
       combinedBlue=combinedBlue(frames,:); 
       frames=[preStimFrames,postStimFrames]; 
       combinedGreen=combinedGreen(frames,:); 
       numTrials=size(combinedGreen,2);
        imaging_time=frames/params.fsimaging; 
           
       
       %get pre post run speeds 
       tmp=runSpeed{an}; 
       currIdx=Spike2Out.contrastId{an,Contrastidx};
       allSpeed=tmp(:,currIdx); clear tmp
       allSpeed = fillmissing(allSpeed,'linear',1,'EndValues','nearest');
       frames=[preRunFrames,postRunFrames]; 
       allSpeed=allSpeed(frames,:); 
       allSpeed_time=frames/params.fsspike2;       
       allSpeed_interp=interp1(allSpeed_time,allSpeed,imaging_time); 
       
       %get pre post pupil area
       tmp=pupil{an}; 
       allPupil=tmp(:,currIdx); clear tmp     
       allPupil = fillmissing(allPupil,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       allPupil=allPupil(frames,:);  
       
       %get pre post face PC1 energy 
       tmp=facePC1{an}; 
       allFace=tmp(:,currIdx); clear tmp
       allFace= fillmissing(allFace,'linear',1,'EndValues','nearest');
       frames=[prePupilFrames,postPupilFrames]; 
       allFace=allFace(frames,:); 
       
       %get EEG power in low and high fequencies replace bad eeg trials with the
       %median EEG 
       tmp=EEG{an}; 
       allEEG=tmp(:,currIdx); clear tmp
       [S1,t,f]=mtspecgramc(allEEG,movingwin,eegparams);    
       LowPower=squeeze(nanmean(S1(:,f>1 & f<10,:),2)); 
       HighPower=squeeze(nanmean(S1(:,f>30 & f<100,:),2));      
       allEEGHigh_interp=interp1(t,HighPower,imaging_time,'linear','extrap'); 
       allEEGLow_interp=interp1(t,LowPower,imaging_time,'linear','extrap'); 
       
       %replace bad trials with median across trials 
       goodTrials=cleanIdxEEG{an}; 
       goodTrials=goodTrials(currIdx);      
       trialEEGLowPower=allEEGLow_interp;  
       trialEEGLowPower(:,goodTrials==0)=repmat(median(trialEEGLowPower(:,goodTrials==1),2),1,sum(goodTrials==0));      
       trialEEGHighPower=allEEGHigh_interp; 
       trialEEGHighPower(:,goodTrials==0)=repmat(median(trialEEGHighPower(:,goodTrials==1),2),1,sum(goodTrials==0)); 
       %% set up regressors 
       y{i}=combinedGreen;
       x0{i}=contrasts; 
       x1{i}=combinedBlue; 
       x2{i}=allSpeed_interp; 
       x3{i}=allPupil;
       x4{i}=allFace;
       x5{i}=trialEEGLowPower; 
       x6{i}=trialEEGHighPower;  
      
end 

%include contrast in the linear model but exclude interaction with contrast for model simplicity 
% combine data across all contrasts 
y1=normalize(cell2mat(y)); 
xa0=(cell2mat(x0)); %contrast
xa1=normalize(cell2mat(x1)); %grabs
xa2=normalize(cell2mat(x2)); %speed
xa3=normalize(cell2mat(x3)); %pupil
xa4=normalize(cell2mat(x4)); %face
xa5=normalize(cell2mat(x5)); %EEG low
xa6=normalize(cell2mat(x6)); %EEG high 

%add visual stim event kernel as timeshifted pulses 
xt=zeros(size(xa0,1),size(xa2,2),length(postFrames));
for j=1:length(postFrames)
    t=postFrames(j);
    xt(t,:,j) =1;
end
       
% build a linear regression model including contrast term,grabs pre and post,
% behavioral variables pre and post, and pre post interaction (general
% linear regression). Exclude EEG from the model for animals that are really bad
Y=reshape(y1,1,size(y1,1),size(y1,2));  
if ismember(an,EEGRemove)
X=cat(3,xa0,xa1,xa2,xa3,xa4,xt);
X=permute(X,[3,1,2]);
predictors_labels =horzcat( [ 1 2 3 4 5],repmat(6,1,length(postFrames))); 
%RegressOutput.Linmdl{an} = fitlm(X,Y); 
else
X=cat(3,xa0,xa1,xa2,xa3,xa4,xt,xa5,xa6); 
X=permute(X,[3,1,2]);
predictors_labels = horzcat( [ 1 2 3 4 5],repmat(6,1,length(postFrames)),[7,8]); 
%RegressOutput.Linmdl{an} = fitlm(X,Y); 
end 
%% fit model with lasso and do 10fold cross validation 
foldsNum = 10; % this is only to make the demo fast. Please use higher, 5 or 10
[res_test, res_train, model_partial_x, model_partial_x0, model_full_x, modelfull_x0] = ...
    LASSO_modeling_trials_data(X, Y, predictors_labels, foldsNum);

RegressOutput.cR2_Full(an)=squeeze(mean(res_test.R2full, 2)); 
RegressOutput.cR2_partial{an}=squeeze(mean(res_test.R2partial, 3));
contribution= max(1 -(RegressOutput.cR2_partial{an}./RegressOutput.cR2_Full(an)), 0);
if ismember(an,EEGRemove)
    RegressOutput.contribution{an}=[contribution,NaN,NaN]; 
     RegressOutput.lassoBeta{an}=[squeeze(nanmean(model_full_x,3)); NaN; NaN];
else 
    RegressOutput.contribution{an}=contribution;
    RegressOutput.lassoBeta{an}=squeeze(nanmean(model_full_x,3));
end 

clearvars x* y*
end 
% %make box plot of cross valideated R2 

allVars_UniqueModel=cell2mat(RegressOutput.contribution'); 
h2=figure; boxplot(allVars_UniqueModel,'whisker', 2); xticklabels([{'Contrast'},{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'time'},{'EEGLow'},{'EEGHigh'}]);xtickangle(90);ylabel('PartialContr (CV)'); title('UniqueContibution'); 
%significance testing
data=allVars_UniqueModel'; 
[ptstat_all,pdiff_all]=permutePairedTest(data(:,2:end), 10000); 

allVars_Beta=cell2mat(RegressOutput.lassoBeta); 
h3=figure; boxplot(allVars_Beta','whisker', 2); xticklabels([{'Contrast'},{'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'},{'t1'},{'t2'},{'t3'},{'t4'},{'t5'},{'t6'},{'t7'},{'t8'},...
    {'t9'},{'t10'},{'t11'},{'t12'},{'t13'},{'t14'},{'t15'},{'t16'},{'t17'},{'t18'},{'t19'},{'t20'},{'EEGLow'},{'EEGHigh'}]);xtickangle(90);ylabel('Beta'); title('Betas'); 
%significance testing
data=allVars_UniqueModel'; 
[ptstat_all,pdiff_all]=permutePairedTest(data(:,2:end), 10000);

figure;hist(RegressOutput.cR2_Full);
xlabel('cR2_Full'); ylabel('count')


