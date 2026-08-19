clear all; close all; clc;
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master\chronux_2_12'));                                  % add filepath for chronux functions
% load data 
session='SL234_estim\Spont_Day3'
load(fullfile('Z:\GRABS_Data\Analyzed_SVDMethodPatch14\eStim\',session,'smrx_signals.mat'))
load(fullfile('Z:\GRABS_Data\Analyzed_SVDMethodPatch14\eStim\',session,'BlueTrials.mat'))
outputPath=fullfile('Z:\GRABS_Data\Analyzed_SVDMethodPatch14\Figures\EEGCheck\',session);  
if ~exist(outputPath,'dir'), mkdir(outputPath); end 
if isfield(BlueTrials,'wheelOn')
%get spectrogram of running trials only
eegTrials=BlueTrials.wheelOn.EEG;
win=0.5; step=0.05;
movingwin=[win step]; % set the moving window params
params.Fs=5000; % sampling frequency
params.fpass=[1 100]; % frequencies of
params.tapers=[3 5]; % tapers
params.trialave=0; % average over trials
data=eegTrials; % data
[S1,t,f]=mtspecgramc(data,movingwin,params);
S1norm=(S1-mean(S1(1:2/step,:,:),1))./std(S1(1:2/step,:,:),0,1); 
%S1norm=(S1-mean(S1,1))./std(S1,0,1);
%figure;imagesc(-5:1/5000:(5-1/5000),f,S1norm(:,:,1)'); axis xy
%caxis([-1 1])
numTrials=size(eegTrials,2);
xval=-5:step:5-step;
for i=1:numTrials
h(i)=figure; subplot(2,1,1);plot(-5:1/5000:(5-1/5000),eegTrials(:,i)); box off 
subplot(2,1,2);imagesc(xval,f,S1norm(:,:,i)'); axis xy
caxis([-1 1]);
saveas(h(i),fullfile(outputPath,strcat('WheelOnTrial#',num2str(i))))
end 

%take a mean across all trials 
meanS=mean(S1norm,3); 
ha=figure;imagesc(xval,f,meanS'); axis xy
caxis([-1 1]); 
saveas(ha,fullfile(outputPath,'trialAverageLocOn')); 
end 

if isfield(BlueTrials,'airpuff')
%get spectrogram of running trials only
eegTrials=BlueTrials.airpuff.EEG;
win=0.5; step=0.05;
movingwin=[win step]; % set the moving window params
params.Fs=5000; % sampling frequency
params.fpass=[1 100]; % frequencies of
params.tapers=[3 5]; % tapers
params.trialave=0; % average over trials
data=eegTrials; % data
[S1,t,f]=mtspecgramc(data,movingwin,params);
S1norm=(S1-mean(S1(1:2/step,:,:),1))./std(S1(1:2/step,:,:),0,1); %normalize to data in the first 1 second of preevent 
%S1norm=(S1-mean(S1,1))./std(S1,0,1);
%figure;imagesc(-5:1/5000:(5-1/5000),f,S1norm(:,:,1)'); axis xy
%caxis([-1 1])
numTrials=size(eegTrials,2);
xval=-2:step:5-step;
for i=1:numTrials
h(i)=figure; subplot(2,1,1);plot(-2:1/5000:(5-1/5000),eegTrials(:,i)); box off 
subplot(2,1,2);imagesc(xval,f,S1norm(:,:,i)'); axis xy
caxis([-1 1]);
saveas(h(i),fullfile(outputPath,strcat('airpuffTrial#',num2str(i))))
end 

%take a mean across all trials 
meanS=mean(S1norm,3); 
ha=figure;imagesc(xval,f,meanS'); axis xy
caxis([-1 1]); 
saveas(ha,fullfile(outputPath,'trialAverageAirpuff')); 
end 


%get spectrogram of whole session and plot it 
params.Fs = 5000;
params.fpass = [0 100];                                            
params.tapers = [7 13];
movingwin=[4 2];
[S,t,f]=mtspecgramc(channels_data.EEG,movingwin,params); 
S1norm=(S-mean(S,1))./std(S,0,1); 
figure;imagesc(t,f,S1norm);axis xy
caxis([-1 1])