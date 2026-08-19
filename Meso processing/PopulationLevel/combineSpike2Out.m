function [Spike2Out]= combineSpike2Out(OverallDir,MiceAnalyze,Condition)
%This function combines data across sessions for each mouse and pools 
% acroos mice 
filename='smrx_signals'; 
%loop through each mouse 
for z=1:length(MiceAnalyze)
mainDir =fullfile(OverallDir,MiceAnalyze{z});     
folders=dir(mainDir); 
dirFlags = [folders.isdir] & ~strcmp({folders.name},'.') & ~strcmp({folders.name},'..');
DirFolders= folders(dirFlags);
noDrugFlag=~contains({DirFolders.name},'postDrug','IgnoreCase',true)&~contains({DirFolders.name},'Extra','IgnoreCase',true);
preDrugFlag=contains({DirFolders.name},'preDrug','IgnoreCase',true);
postDrugFlag=contains({DirFolders.name},'postDrug','IgnoreCase',true);
switch Condition
    case 'NoDrug'
        DirFolders=DirFolders(noDrugFlag);
    case 'PreDrug'
        DirFolders=DirFolders(preDrugFlag);
    case 'PostDrug'
        DirFolders=DirFolders(postDrugFlag);
end
if isempty(DirFolders),continue, end 
% go through each folder and load all the trials. mat and subsequent data 
for i =1: length(DirFolders)   
    currfolder=fullfile(mainDir, DirFolders(i).name);
    matFiles=(dir(fullfile(currfolder, '*.mat')));
    FileFlags=contains({matFiles.name},filename,'IgnoreCase',true);
    if sum(FileFlags)==0, Comb=[]; continue; end
        files=matFiles(FileFlags);
        load(fullfile(currfolder,files.name))
        if exist('uniqContrasts','var')
             for r=1:length(contrast_Idx)
                if ~isempty( contrast_Idx{1, r})
                   contrastId{i,r}=contrast_Idx{1,r};
                   contrastsTimes{i,r}=timestamps.contrasts{1,r}; 
                end 
             end 
                   
        end 
            Spike2Out.allwheelOnTimes{z,i}=timing.allwheelon; % all locomotion on times
            Spike2Out.allwheelOffTimes{z,i}=timing.allwheeloff; %all locomotion off times 
            Spike2Out.pupilOnTimes{z,i}=timing.pupilcamstart;
            Spike2Out.pupilOffTimes{z,i}=timing.pupilcamend; 
            Spike2Out.stimstartTimes{z,i}=timestamps.visStim;
            Spike2Out.imagingTimes{z,i}=timestamps.timaging;
            Spike2Out.airpuffOnTimes{z,i}=timestamps.airpuff; % airpufss where animal is not moving 
            Spike2Out.wheelOnCriterionTimes{z,i}=timing.wheelOn; %locomotion on that falls within a criterion, times may be outside the imaging period, timestapms.wheelOn has times within the imaging period only
            Spike2Out.wheelOffCriterionTimes{z,i}=timing.wheelOff; %these times may be outside the imaging period  
            Spike2Out.wheelOnCriteriontimes1{z,i}=timestamps.wheelOn; %locomotion on that falls within a criterion and is within in the imaging period 
            clear channels_data uniqContrasts timestamps timing contrast_Idx
             
end 
%%concantenate contasts data across sessions 
for r=1:size(contrastId,2)
        Spike2Out.contrastId{z,r}=cell2mat(contrastId(:,r));
        Spike2Out.contrastTimes{z,r}=cell2mat(contrastsTimes(:,r));
end
end 
