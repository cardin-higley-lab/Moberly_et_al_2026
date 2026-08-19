clear all; close all ; 
outputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\';
addpath(genpath('Z:/GRABS_Data/Code/meso_processing-master'));
%MiceAnalyze=[{'grabAM05\imaging with 575 excitation\'},{'grabAM06\imaging with 575 excitation\'},{'grabAM07\imaging with 575 excitation\'},{'grabAM08\imaging with 575 excitation\'},{'grabAM09\imaging with 575 excitation\'},{'grabAM10\imaging with 575 excitation\'}]; 
MiceAnalyze=[{'eStim\SL229_estim'},{'eStim\SL233_estim'},{'eStim\SL234_estim'}];
for z=1:length(MiceAnalyze)
clearvars -except outputFolder z MiceAnalyze 
mainDir1 =fullfile(outputFolder,MiceAnalyze{z});     
folders=dir(mainDir1); 
dirFlags = [folders.isdir] & ~strcmp({folders.name},'.') & ~strcmp({folders.name},'..');
DirFolders= folders(dirFlags);
Flag=~contains({DirFolders.name},'Extra','IgnoreCase',true);
DirFolders=DirFolders(Flag);   
for i =1: length(DirFolders)   
clearvars -except outputFolder z MiceAnalyze mainDir1 folders dirFlags DirFolders Flag DirFolders i 
currfolder=fullfile(mainDir1, DirFolders(i).name);
%% This code adjusts the proc outputs for all sessions, flipping the face whisker PC1 signs based on skewness sign 
%and normalizes whisker PC1, face PC1 and pupil 
load(fullfile(currfolder,'BlueTrials.mat'))
load(fullfile(currfolder,'smrx_signals.mat'))
pupilCamTimes=(timing.pupilcamstart+timing.pupilcamend)./2; 
fspupilcam=10; 
files=dir(currfolder); 
s=0;
for t=1:length(files)
if contains(files(t).name,'proc','IgnoreCase',true)
 files=files(t);s=1;break; 
end 
end 
if s==0, continue, end; %if proc doesn't exist continue 
load(fullfile(currfolder,files.name))
if isfield(proc,'output')
    if isfield(BlueTrials,'airpuff')
     preEventWin=2; postEventWin=5; 
     timestamps.airpuff=timestamps.airpuff(timestamps.airpuff>timestamps.timaging(1)+preEventWin & timestamps.airpuff<timestamps.timaging(end)+postEventWin); %only get airpuff events during imaging 
     eventTS=timestamps.airpuff; 
     [BlueTrials.airpuff.pupilNorm,~]= TrialTimeArrangeDff(proc.output.pupilNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.airpuff.facePC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.facePC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.airpuff.whiskerPC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.whiskerPC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
    end
    if isfield(BlueTrials,'wheelOn')
      preEventWin=5; postEventWin=5; 
      timestamps.wheelOn=timestamps.wheelOn(timestamps.wheelOn>timestamps.timaging(1)+preEventWin & timestamps.wheelOn<timestamps.timaging(end)+postEventWin); %only get wheel on events during imaging 
      eventTS=timestamps.wheelOn; 
     [BlueTrials.wheelOn.pupilNorm,~]= TrialTimeArrangeDff(proc.output.pupilNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.wheelOn.facePC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.facePC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.wheelOn.whiskerPC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.whiskerPC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);  
    end 
    if isfield(BlueTrials,'visStim') 
         preEventWin=2; postEventWin=5; 
      eventTS=timestamps.visStim; 
     [BlueTrials.visStim.pupilNorm,~]= TrialTimeArrangeDff(proc.output.pupilNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.visStim.facePC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.facePC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);
     [BlueTrials.visStim.whiskerPC1CorrNorm,~]= TrialTimeArrangeDff(proc.output.whiskerPC1CorrNorm',pupilCamTimes,fspupilcam,preEventWin,eventTS(:)',postEventWin);  
    end 
    save(fullfile(currfolder, 'BlueTrials.mat'), 'BlueTrials','R','C','-v7.3'); close all;
end 

end 
end 
