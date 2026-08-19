%% This script calculates population averages that are event triggered (airpuff and locomotion), make sure you select the correct mice, corrrect output folder and the signal extraction as 'blueuv' or 'RCaMP_AC'
inputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\';
figuresFolder=fullfile(inputFolder,'Figures\PopulationAverageNew\DualMice');
MiceAnalyze=[{'DualMice\grabAM10\imaging with 575 excitation'},{'DualMice\grabAM09\imaging with 575 excitation'},{'DualMice\grabAM08\imaging with 575 excitation'},{'DualMice\grabAM07\imaging with 575 excitation'},{'DualMice\grabAM06\imaging with 575 excitation'},{'DualMice\grabAM05\imaging with 575 excitation'}];
%MiceAnalyze=[{'DualMice\grabAM09\imaging with 575 excitation'},{'DualMice\grabAM08\imaging with 575 excitation'},{'GRABSOnly\SL209'},{'GRABSOnly\SL231'},{'GRABSOnly\SL232'}];%grabs only seession pre drug /postdrug
%MiceAnalyze=[{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'}];%dual grabs/rcamp sessions pre drug/post drug
%MiceAnalyze=[{'GFP\SL224_egfp'},{'GFP\SL225_egfp'},{'GFP\EGFPcontrol'}]; % gfp control sessions
%MiceAnalyze=[{'mCherry\SL223_mcherry'},{'mCherry\grabAM11_mcherry'}]; % mcherry control sessions
%MiceAnalyze=[{'eStim\SL229_estim\'},{'eStim\SL233_estim'},{'eStim\SL234_estim'}]; % estim sessions in blue only
%MiceAnalyze=[{'eStim\SL229_estim\ExtraRightFrontal'},{'eStim\SL233_estim'},{'eStim\SL234_estim'}]; %% estim sessions in blue only (only animals/sessionw ehre right frontal is imageable)
Condition='NoDrug'; %'NoDrug','PreDrug','PostDrug'
%% user-selected input parameters
params.fsspike2=5000;%spike2 sampling frequency
params.fsimaging=10;%imaging sampling frequency
params.fspupilcam=10;%pupil cam sampling frequency
params.signalsExtraction.sigs = 'RCaMP_AC'; % 'blueuv' or 'RCaMP_AC'
%run params
params.minRunDuration=5; %minimum run duration for locomotion trials in seconds
params.minSitDuration=10;%minimum pre-run sit duration for locomotion trials in seconds
%analysis window for events (airpuff and visstim)
params.preEventWin=5;%pre event window for airpuff in seconds
params.LocpreEventWin=5;%pre event window for locomotion in seconds
params.postEventWin=5;%post-event window for airpuff and locomotion in seconds
params.baselineWin=[-2 0]; %use this period to calculate baseline during within trial normalization for airpuff
params.LocbaselineWin=[-5 -3];%%use this period to calculate baseline during within trial normalization for locomotion
params.statWin=1; %calculate summary stats such as mean or max in this moving window in seconds 
params.statTime=0; %calculate statistical differences and significance at this time window post event start 
params.wheelDownsSampleFactor=100;%down sample wheel by this rate
%EEG parameters
params.win=1; params.step=0.05;%window and step size
params.Fs=5000; % sampling frequency
params.fpass=[1 100]; % frequencies of interest
params.tapers=[2 3]; % tapers
params.trialave=0; % average over trials
%BrainRegions
params.Regions=[{'LeftV1'}; {'LeftS1b'};{'LeftM2'}];
params.RegionColor=[{[0.9 0.19 0.2]},{[1 0.55 0.1]},{[0.82 0 1]}];
%params.Regions=[{'LeftV1DFF'}; {'LeftS1DFF'};{'LeftM2DFF'};{'RightM2DFF'}];
%params.RegionColor=[{'g'},{[0.5 0 0.5]},{[0.5 0.5 0.5]},{[0.7 0.7 0.3]}];
%example mouse and session
params.Mouse=1; params.Session=3; %example mouse and session for representative colro maps/videos
%% add path for functions
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end

%% combine data across mice
tic
if ~exist(fullfile(figuresFolder,'SpontCombinedVars.mat'))
    [Comb,DataS]= combineData_spont(inputFolder,MiceAnalyze,params,Condition);
    save(fullfile(figuresFolder,'SpontCombinedVars'),'Comb','-v7.3');
    save(fullfile(figuresFolder,'SpontSessionVars'),'DataS','-v7.3');
elseif ~(exist('Comb','var') && exist('DataS','var'))
    load(fullfile(figuresFolder,'SpontCombinedVars'),'Comb');
    load(fullfile(figuresFolder,'SpontSessionVars'),'DataS');
end
toc

%% make videos and extract trial average brain maps for one example mouse
timepoint1_airpuff=-4; timepoint2_airpuff=0.3; %timepoints for plotting brain activity maps for locomotion trials
timepoint1_wheelOn=-4;  timepoint2_wheelOn=1; %timepoints for plotting brain activity maps for locomotion trials
load('parcells_updated121519.mat');parcells=parcells_new.indicators; %load parcells
R=256; C=256;

[h1]= makeExampleFrames(timepoint1_airpuff,timepoint2_airpuff,params.preEventWin,params.fsimaging,DataS.blue{params.Mouse}.airpuff.ZNorm_pixelsDFF(params.Session),R,C, parcells,'BlueAirpuff',figuresFolder,[-3 3]);
[h2]= makeExampleFrames(timepoint1_wheelOn,timepoint2_wheelOn,params.LocpreEventWin,params.fsimaging,DataS.blue{params.Mouse}.wheelOn.ZNorm_pixelsDFF(params.Session),R,C,parcells,'BlueWheelOn',figuresFolder,[-1.5 1.5]);

if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
    [h3]= makeExampleFrames(timepoint1_airpuff,timepoint2_airpuff,params.preEventWin,params.fsimaging,DataS.green{params.Mouse}.airpuff.ZNorm_pixelsDFF(params.Session),R,C,parcells,'GreenAirpuff',figuresFolder,[-3 3]);
    [h4]= makeExampleFrames(timepoint1_wheelOn,timepoint2_wheelOn,params.LocpreEventWin,params.fsimaging,DataS.green{params.Mouse}.wheelOn.ZNorm_pixelsDFF(params.Session),R,C,parcells,'GreenWheelOn',figuresFolder,[-1.5 1.5]);
end

saveas(h1,fullfile(figuresFolder,'ExampleTimeBlueAirpuff')); saveas(h1,fullfile(figuresFolder,'ExampleTimeBlueAirpuff.pdf'));
saveas(h2,fullfile(figuresFolder,'ExampleTimeBlueWheelOn')); saveas(h2,fullfile(figuresFolder,'ExampleTimeBlueWheelOn.pdf'));
saveas(h3,fullfile(figuresFolder,'ExampleTimeGreenAirpuff')); saveas(h3,fullfile(figuresFolder,'ExampleTimeGreenAirpuff.pdf'));
saveas(h4,fullfile(figuresFolder,'ExampleTimeGreenWheelOn')); saveas(h4,fullfile(figuresFolder,'ExampleTimeGreenWheelOn.pdf'));

%% make population averages for locomotion and airpuff and simultaneous run speed, pupil, face,EEG
% also make trial averages for example mouse 
%% blue imaging airpuff 
Blue=[]; Green=[];
h1=figure; h2=figure;color='Blue';  eventName='airpuff';NormType='ZNorm'; ylab='ZScore';ylimit=[-2 8];
for i=1:length(params.Regions)
    currRegion=params.Regions{i};
    [Blue]=makePopAverages(Blue,Comb.blue, eventName,NormType,currRegion,params);
    [h1,h2,handle(i),handle1(i),Blue]=plotPopAverage(h1,h2,Blue,eventName,NormType,currRegion,params.fsimaging,params.preEventWin, params.postEventWin,ylab,ylimit,color,params.RegionColor{i});
end
%draw mean+/-sem plot
set(0, 'CurrentFigure', h1);line([0,0],ylim,'linestyle','--','Color','r');legend([handle(1:end)],params.Regions); legend boxoff; hold off
saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals')));saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals.pdf')));
set(0, 'CurrentFigure', h2);line([0,0],ylim,'linestyle','--','Color','r');legend([handle1(1:end)],params.Regions); legend boxoff; hold off
saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleAnimal-Trials')));saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleAnimal-Trials.pdf')));

%do stats on max response at specified time window from airpuff onset
frame=((params.preEventWin+params.statTime)*params.statWin+1);
peakStats=[];
for i=1:length(params.Regions)
    currRegion=params.Regions{i};
    peakStats=cat(2,peakStats,Blue.airpuff.ZNorm.(strcat(currRegion,'_MaxWin'))(:,frame));
end
Blue.airpuff.PeakStats=peakStats; 
h3=figure;plot(Blue.airpuff.PeakStats','-ko','MarkerFaceColor','k');ylim([0 15]); ylabel(ylab); xticks([1 2 3]); xticklabels(params.Regions); title(strcat('PairedPlot',eventName,color));  box off; hold on; 
for i=1:length(params.Regions)
    currMedian=median(Blue.airpuff.PeakStats(:,i)); 
    hLine=plot(i,currMedian,'+'); hLine.MarkerEdgeColor = params.RegionColor{i};  %draw horizontal bars at median 
end 
hold off; 
saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals')));saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals.pdf')));
[Blue.airpuff.PermPVal,~]=  permutePairedTest(Blue.airpuff.PeakStats); %do multiple comparison corrected paired permuation test between brain regions

%% green imaging airpuff 
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')  
    h1=figure; h2=figure; color='Green';  eventName='airpuff';NormType='ZNorm'; ylab='ZScore';ylimit=[-2 12];
    for i=1:length(params.Regions)
        currRegion=params.Regions{i};
        [Green]=makePopAverages(Green,Comb.green, eventName,NormType,currRegion,params);
        [h1,h2,handle(i),handle1(i),Green]=plotPopAverage(h1,h2,Green,eventName,NormType,currRegion,params.fsimaging,params.preEventWin, params.postEventWin,ylab,ylimit,color,params.RegionColor{i});
    end
    set(0, 'CurrentFigure', h1);line([0,0],ylim,'linestyle','--','Color','r');legend([handle(1:end)],params.Regions); legend boxoff; hold off
    saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals')));saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals.pdf')));
    set(0, 'CurrentFigure', h2);line([0,0],ylim,'linestyle','--','Color','r');legend([handle1(1:end)],params.Regions); legend boxoff; hold off
    saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleAnimal-Trials')));saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleAnimal-Trials.pdf')));
 
    %do stats on the max response at 0 to 1s from airpurf onset
    frame=((params.preEventWin+params.statTime)*params.statWin+1);
    peakStats=[];
    for i=1:length(params.Regions)
        currRegion=params.Regions{i};
        peakStats=cat(2,peakStats,Green.airpuff.ZNorm.(strcat(currRegion,'_MaxWin'))(:,frame));
    end
    Green.airpuff.PeakStats=peakStats; 
    h3=figure;plot(Green.airpuff.PeakStats','-ko','MarkerFaceColor','k');ylim([0 15]); ylabel(ylab); xticks([1  2 3]); xticklabels(params.Regions); title(strcat('PairedPlot',eventName,color));box off;hold on; 
    for i=1:length(params.Regions)
    currMedian=median(Green.airpuff.PeakStats(:,i)); 
    hLine=plot(i,currMedian,'+'); hLine.MarkerEdgeColor = params.RegionColor{i};%draw horizontal bars at median 
    end 
    hold off; 
    saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals')));saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals.pdf')));
    [Green.airpuff.PermPVal,~]= permutePairedTest(Green.airpuff.PeakStats); %do multiple comparison corrected paired permuation test between brain regions
end

%% process locomotion data if they exist (exclude post drug physostigmine data because mouse doesn't run after this drug) 
if ~strcmp(Condition,'PostDrug')&& isfield(Comb.blue.wheelOn,'RunSpeed')
 %% blue imaging wheelOn 
    h1=figure; h2=figure;color='Blue';  eventName='wheelOn';NormType='ZNorm'; ylab='ZScore';ylimit=[-2 8];
    for i=1:length(params.Regions)
        currRegion=params.Regions{i};
        [Blue]=makePopAverages(Blue,Comb.blue, eventName,NormType,currRegion,params);
        [h1,h2,handle(i),handle1(i),Blue]=plotPopAverage(h1,h2,Blue,eventName,NormType,currRegion,params.fsimaging,params.LocpreEventWin, params.postEventWin,ylab,ylimit,color,params.RegionColor{i});
    end
    set(0, 'CurrentFigure', h1);line([0,0],ylim,'linestyle','--','Color','r');legend([handle(1:end)],params.Regions); legend boxoff; hold off
    saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals')));saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals.pdf')));
    set(0, 'CurrentFigure', h2);line([0,0],ylim,'linestyle','--','Color','r');legend([handle1(1:end)],params.Regions); legend boxoff; hold off
    saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleMouse-Trials')));saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleMouse-Trials.pdf')));
    %do stats on the max response at 0 to 1s from airpurf onset
    frame=((params.LocpreEventWin+params.statTime)*params.statWin+1);
    peakStats=[];
    for i=1:length(params.Regions)
        currRegion=params.Regions{i};
        peakStats=cat(2,peakStats,Blue.wheelOn.ZNorm.(strcat(currRegion,'_MaxWin'))(:,frame));
    end
    Blue.wheelOn.PeakStats=peakStats; 
    h3=figure;plot(Blue.wheelOn.PeakStats','-ko','MarkerFaceColor','k');ylim([0 15]);ylabel(ylab); xticks([1  2 3]); xticklabels(params.Regions); title(strcat('PairedPlot',eventName,color)); box off;hold on; 
    for i=1:length(params.Regions)
    currMedian=median(Blue.wheelOn.PeakStats(:,i)); 
    hLine=plot(i,currMedian,'+'); hLine.MarkerEdgeColor = params.RegionColor{i}; %draw horizontal bars at median 
    end 
    hold off;     
    saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals')));saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals.pdf')));   
    [Blue.wheelOn.PermPVal,~]=  permutePairedTest(Blue.wheelOn.PeakStats); %do multiple comparison corrected paired permuation test between brain regions
 %% green imaging wheelOn   
    if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
        h1=figure; h2=figure; color='Green';  eventName='wheelOn';NormType='ZNorm'; ylab='ZScore';ylimit=[-2 12];
        for i=1:length(params.Regions)
            currRegion=params.Regions{i};
            [Green]=makePopAverages(Green,Comb.green, eventName,NormType,currRegion,params);
            [h1,h2,handle(i),handle1(i),Green]=plotPopAverage(h1,h2,Green,eventName,NormType,currRegion,params.fsimaging,params.LocpreEventWin, params.postEventWin,ylab,ylimit,color,params.RegionColor{i});
        end
        set(0, 'CurrentFigure', h1);line([0,0],ylim,'linestyle','--','Color','r');legend([handle(1:end)],params.Regions); legend boxoff; hold off
        saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals')));saveas (h1,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-Animals.pdf')));
        set(0, 'CurrentFigure', h2);line([0,0],ylim,'linestyle','--','Color','r');legend([handle1(1:end)],params.Regions); legend boxoff; hold off
        saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleMouse-Trials')));saveas (h2,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-ExampleMouse-Trials.pdf')));
        
        %do stats on the max response at 0 to 1s from airpurf onset
        frame=((params.LocpreEventWin+params.statTime)*params.statWin+1);
        peakStats=[];
        for i=1:length(params.Regions)
            currRegion=params.Regions{i};
            peakStats=cat(2,peakStats,Green.wheelOn.ZNorm.(strcat(currRegion,'_MaxWin'))(:,frame));
        end
        Green.wheelOn.PeakStats=peakStats; 
        h3=figure;plot(Green.wheelOn.PeakStats','-ko','MarkerFaceColor','k');ylim([0 15]); ylabel(ylab); xticks([1  2 3]); xticklabels(params.Regions); title(strcat('PairedPlot',eventName,color));box off;hold on;
        for i=1:length(params.Regions)
            currMedian=median(Green.wheelOn.PeakStats(:,i));
            hLine=plot(i,currMedian,'+'); hLine.MarkerEdgeColor = params.RegionColor{i};%draw horizontal bars at median
        end
        hold off;
        saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals')));saveas (h3,fullfile(figuresFolder,strcat(color,'-',eventName,'-','ZNorm','-PopAverage-PairedDataAnimals.pdf')));     
        [Green.wheelOn.PermPVal,~]= permutePairedTest(Green.wheelOn.PeakStats); %do multiple comparison corrected paired permuation test between brain regions
        
    end
end
save(fullfile(figuresFolder,'summaryData.mat'),'Blue','Green'); %save all the summary data including stats 
%% plot behavioral results
% plot airpuff run speed , pupil, face and EEG
eventName='airpuff'; preEventWin=params.preEventWin;
[h3,h4]=plotBehaviorAverage(Comb,eventName,preEventWin,params);
saveas (h3,fullfile(figuresFolder,strcat('Behavior-',eventName,'-AnimalAve')));saveas (h3,fullfile(figuresFolder,strcat('Behavior-',eventName,'-AnimalAve.pdf')));
saveas (h4,fullfile(figuresFolder,strcat('Behavior-',eventName,'-ExampleMouseTrialAve')));saveas (h4,fullfile(figuresFolder,strcat('Behavior-',eventName,'-ExampleMouseTrialAve.pdf')));

% plot locomotion run speed, pupil, face and EEG
eventName='wheelOn'; preEventWin=params.LocpreEventWin;
[h5,h6]=plotBehaviorAverage(Comb,eventName,preEventWin,params);
saveas (h5,fullfile(figuresFolder,strcat('Behavior-',eventName,'-AnimalAve')));saveas (h5,fullfile(figuresFolder,strcat('Behavior-',eventName,'-AnimalAve.pdf')));
saveas (h6,fullfile(figuresFolder,strcat('Behavior-',eventName,'-ExampleMouseTrialAve')));saveas (h6,fullfile(figuresFolder,strcat('Behavior-',eventName,'-ExampleMouseTrialAve.pdf')));


%% functions
    function[h1]= makeExampleFrames(timepoint1,timepoint2,preEventWin,fsimaging,Data,R,C,parcells,eventName,figuresFolder,climit)
  % function to make xample brain maps and videos
        frame1=round((timepoint1+preEventWin)*fsimaging);
        frame2=round((timepoint2+preEventWin)*fsimaging);
        AveVideo=squeeze(nanmean(cell2mat(Data),2));
        AveVideo1=AveVideo(frame1,:)'; cmap = [ 1 1 1 ; parula(200) ];
        ReshapedVideo1=reshape(AveVideo1,R,C);
        %image frame at timepoint1
        h1=figure;subplot(2,1,1);imagesc(ReshapedVideo1); colormap(cmap); caxis(climit);colorbar;axis off; box off; title(strcat(eventName,num2str(timepoint1),'s'))
        %plot parcell boundaries for all parcells except superior/inferiorcolliculi and cingulate/prelimbic cortex
        hold on;
        parcells=parcells(:,:,[1:22,27:52]);
        for k=1:size(parcells,3)
            E=parcells(:,:,k);
            [B,~] = bwboundaries(E);hold on;
            for k = 1:length(B)
                boundary = B{k};
                plot(boundary(:,2), boundary(:,1), 'k', 'LineWidth', 0.1)
            end
        end
        hold off;
        
        %image frame at timepoint1
        AveVideo2=AveVideo(frame2,:)';
        ReshapedVideo2=reshape(AveVideo2,R,C);
        subplot(2,1,2);imagesc(ReshapedVideo2); colormap(cmap); caxis(climit);colorbar;axis off; box off;  title(strcat(eventName,num2str(timepoint2),'s'))
        hold on;
        for k=1:size(parcells,3)
            E=parcells(:,:,k);
            [B,~] = bwboundaries(E);hold on;
            for k = 1:length(B)
                boundary = B{k};
                plot(boundary(:,2), boundary(:,1), 'k', 'LineWidth', 0.1)
            end
        end
        hold off;
        
        %make event movie
        videoName=fullfile(figuresFolder,eventName);
        video=AveVideo';
        finvideo=reshape(video,R,C,size(video,2));
        makeMovie(videoName,finvideo,climit,fsimaging);
    end

    function[h3,h4]=plotBehaviorAverage(Comb,eventName,preEventWin,params)
    %organize behavior data and plot as mean+/- sem     
        %this function plots behavior mean+/sem around events
        h3=figure; set(gcf,'position',[10,10,400,900]);ax1=subplot(4,1,1); ax2=subplot(4,1,2); ax3=subplot(4,1,3); ax4=subplot(4,1,4);
        h4=figure; set(gcf,'position',[10,10,400,900]);ax5=subplot(4,1,1); ax6=subplot(4,1,2); ax7=subplot(4,1,3); ax8=subplot(4,1,4);
        %run speed
        %combine across animals 
        runSpeed=Comb.blue.(eventName).RunSpeed;
        tstamps=((-preEventWin+1/(params.fsspike2/params.wheelDownsSampleFactor)):1/(params.fsspike2/params.wheelDownsSampleFactor):params.postEventWin)';
        RunSpeed_animals=cell2mat(cellfun(@(x) nanmean(x,2),runSpeed,'UniformOutput',false));
        RunSpeed_animals=(RunSpeed_animals)*100;%convert to cm
        RunSpeed_animals=downsample(RunSpeed_animals,params.wheelDownsSampleFactor); % downsample
        plotBehavior(RunSpeed_animals,tstamps,h3,ax1);title(strcat(eventName,'-RunSpeed-Animals')); ylim([-5 20]); ylabel('cm/s');xlabel('Time(s)');xticks(-preEventWin:1:params.postEventWin);
        %combine across trials of example mouse 
        RunSpeed_extrials=Comb.blue.(eventName).RunSpeed{params.Mouse};
        RunSpeed_extrials=(RunSpeed_extrials)*100;%convert to cm
        RunSpeed_extrials=downsample(RunSpeed_extrials,params.wheelDownsSampleFactor); % downsample
        plotBehavior(RunSpeed_extrials,tstamps,h4,ax5);title(strcat(eventName,'-RunSpeed-ExampleMouseTrials')); ylim([-5 20]); ylabel('cm/s');xlabel('Time(s)');xticks(-preEventWin:1:params.postEventWin);
        
        %pupil
        if isfield(Comb.blue.(eventName),'pupilNorm')
            %combine across animals 
            pupilNorm=Comb.blue.(eventName).pupilNorm;
            tstamps=((-preEventWin+1/(params.fspupilcam)):1/(params.fspupilcam):params.postEventWin)';
            pupil_animals=cell2mat(cellfun(@(x) nanmean(x,2),pupilNorm,'UniformOutput',false));
            plotBehavior(pupil_animals,tstamps,h3,ax2);title(strcat(eventName,'-pupil-Animals')); ylabel('Z-Score(PupilDiameter)');xlabel('Time(s)');xticks(-preEventWin:1:params.postEventWin);
            
            %combine across trials of example mouse
            pupil_extrials=Comb.blue.(eventName).pupilNorm{params.Mouse}; 
            plotBehavior(pupil_extrials,tstamps,h4,ax6);title(strcat(eventName,'-pupil-ExampleMouseTrials')); ylabel('Z-Score(PupilDiameter)');xlabel('Time(s)');  xticks(-preEventWin:1:params.postEventWin);    
        end
        
        %face PC1
        if isfield(Comb.blue.(eventName),'facePC1CorrNorm')
            %combine across animals 
            faceNorm=Comb.blue.(eventName).facePC1CorrNorm;
            tstamps=((-preEventWin+1/(params.fspupilcam)):1/(params.fspupilcam):params.postEventWin)';
            face_animals=cell2mat(cellfun(@(x) nanmean(x,2),faceNorm,'UniformOutput',false));
            plotBehavior(face_animals,tstamps,h3,ax3);title(strcat(eventName,'-face-Animals')); ylabel('Z-Score(facePixels)');xlabel('Time(s)');xticks(-preEventWin:1:params.postEventWin);
        
           %combine across trials of example mouse
            face_extrials=Comb.blue.(eventName).facePC1CorrNorm{params.Mouse}; 
            plotBehavior(face_extrials,tstamps,h4,ax7);title(strcat(eventName,'-face-ExampleMouseTrials')); ylabel('Z-Score(facePixels)');xlabel('Time(s)');  xticks(-preEventWin:1:params.postEventWin); 
        end
        
        %EEG
        if isfield(Comb.blue.(eventName),'EEG')
            EEG=Comb.blue.(eventName).EEG;
            % clean up trials, make spectrogram, and calculate bandpower in high and low freqs
            zThresh1=2; zThresh2=5; %Z-score thresholds for removing trials with artifacts
            EventDurAn=[preEventWin params.postEventWin];%determine whether EEG is good or bad only during this time interval around event;
            [cleanEEG,cleanIdxEEG]= cleanupEEG(EEG,zThresh1,zThresh2,EventDurAn,preEventWin);
            movingwin=[params.win params.step]; % set the moving window params
            for z=1:size(cleanEEG,2)
                tmp=EEG{z};
                data=tmp(:,logical(cleanIdxEEG{z}));
                [S1,t,f]=mtspecgramc(data,movingwin,params);
                baseS1=mean(S1,1); stdS1=std(S1,0,1);  %normalize to activity in the first 1 s
                S1norm=(S1-baseS1)./stdS1;
                tmp1=mean(S1norm,3);
                meanS{z}=tmp1;
                lowPower{z}=mean(tmp1(:,f<10),2);
                highPower{z}=mean(tmp1(:,f>30),2);
                
                if z==params.Mouse  %extract data for the example mouse 
                lowpower_extrials=squeeze(mean(S1norm(:,f<10,:),2));
                highpower_extrials=squeeze(mean(S1norm(:,f>30,:),2));
                end 
                   
            end
            %take a mean across all animals
            %extract low and high frequency bandpower
            lowpower_animal=cat(2,lowPower{:});
            timestamps=(t-preEventWin)'; 
            ab1=plotBehavior(lowpower_animal,timestamps,h3,ax4,'b'); ylim([-1 1]); hold on;
            highpower_animal=cat(2,highPower{:});
            ab2=plotBehavior(highpower_animal,timestamps,h3,ax4,'k'); ylabel('Z-score (Power)'); xticks(-preEventWin:1:params.postEventWin); xlabel('Time (s)');
            legend([ab1,ab2],[{'Low'},{'High'}]); title(strcat(eventName,'-EEG-Animals'));
            
            %take a mean across all trials of example mouse 
            ab1=plotBehavior(lowpower_extrials,timestamps,h4,ax8,'b'); ylim([-1 1]); hold on;
            ab2=plotBehavior(highpower_extrials,timestamps,h4,ax8,'k'); ylabel('Z-score (Power)');xticks(-preEventWin:1:params.postEventWin); xlabel('Time (s)');
            legend([ab1,ab2],[{'Low'},{'High'}]); title(strcat(eventName,'-EEG-ExampleMouseTrials'));
        end
    end


    function [ab]= plotBehavior(Behavior_animals,tstamps,h,ax,color)
    %plot behavior data 
        if nargin==5, c=color; else, c = 'k'; end
        meanPop_Behavior_animals=nanmean(Behavior_animals,2);
        numAnimals=size(Behavior_animals,2);
        stdPop_Behavior_animals=nanstd(Behavior_animals,0,2);
        semPop_Behavior_animals=stdPop_Behavior_animals./sqrt(numAnimals);
        upperSEM=meanPop_Behavior_animals+semPop_Behavior_animals;
        lowerSEM=meanPop_Behavior_animals-semPop_Behavior_animals;
        set(0, 'CurrentFigure', h);
        set(gcf,'CurrentAxes',ax)
        plot(tstamps,meanPop_Behavior_animals,'k');box off;hold on;
        xfill=[tstamps; flipud(tstamps)];
        yfill=[lowerSEM;flipud(upperSEM)];
        ab=fill(xfill,yfill,c,'EdgeColor','None','facealpha',.5) ;

    end

    function [Color_data]=makePopAverages(Color_data,Comb_Color_dataTrials, eventName,NormType,BrainReg,params)
   %summarize data and do stats       
    Color_data.(eventName).(NormType).(BrainReg)=cell2mat(cellfun(@(x) nanmean(x,2),Comb_Color_dataTrials.(eventName).(strcat(NormType,'_',BrainReg,'_dffIntp')),'UniformOutput',false));
        %take mean in moving window do stats (animals)
        numAnimals=size(Color_data.(eventName).(NormType).(BrainReg),2); frameWin=params.fsimaging*params.statWin; numFrames=size(Color_data.(eventName).(NormType).(BrainReg),1)/frameWin;
        maxout=zeros(numAnimals,numFrames);
        meanout=zeros(numAnimals,numFrames);
        for j=1:numAnimals
            x=Color_data.(eventName).(NormType).(BrainReg)(:,j);
            maxout(j,:) = accumarray(ceil((1:size(x,1))/frameWin)',x(:),[],@max);
            meanout(j,:) = accumarray(ceil((1:size(x,1))/frameWin)',x(:),[],@mean);
        end
        Color_data.(eventName).(NormType).(strcat(BrainReg,'_MeanWin'))=meanout;
        Color_data.(eventName).(NormType).(strcat(BrainReg,'_MaxWin'))=maxout;
        %get trials for one example mouse only 
        Color_data.(eventName).(NormType).(strcat(BrainReg,'_ExampleMouse'))=Comb_Color_dataTrials.(eventName).(strcat(NormType,'_',BrainReg,'_dffIntp')){params.Mouse};
    end

    function[h1,h2,handl1,handl2,Color_data]= plotPopAverage(h1,h2,Color_data,eventName, NormType,BrainReg,fsimaging,preEventWin, postEventWin,ylab,ylimit,color,figurecolor)
     %plot mean +/-sem plots    
        % mean and sem across animals
        numAnimals=size(Color_data.(eventName).(NormType).(BrainReg),2);
        Color_data.(eventName).meanPop.(NormType).(BrainReg)=nanmean(Color_data.(eventName).(NormType).(BrainReg),2);
        Color_data.(eventName).stdPop.(NormType).(BrainReg)=nanstd(Color_data.(eventName).(NormType).(BrainReg),0,2);
        Color_data.(eventName).semPop.(NormType).(BrainReg)=Color_data.(eventName).stdPop.(NormType).(BrainReg)./sqrt(numAnimals);
        upperSEM_animals=Color_data.(eventName).meanPop.(NormType).(BrainReg)+Color_data.(eventName).semPop.(NormType).(BrainReg);
        lowerSEM_animals=Color_data.(eventName).meanPop.(NormType).(BrainReg)-Color_data.(eventName).semPop.(NormType).(BrainReg);
        %mean and sem across trials of example mouse 
        numTrials=size(Color_data.(eventName).(NormType).(strcat(BrainReg,'_ExampleMouse')),2);
        Color_data.(eventName).meanPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))=nanmean(Color_data.(eventName).(NormType).(strcat(BrainReg,'_ExampleMouse')),2);
        Color_data.(eventName).stdPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))=nanstd(Color_data.(eventName).(NormType).(strcat(BrainReg,'_ExampleMouse')),0,2);
        Color_data.(eventName).semPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))=Color_data.(eventName).stdPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))./sqrt(numTrials);
        upperSEM_extrials=Color_data.(eventName).meanPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))+Color_data.(eventName).semPop.(NormType).(strcat(BrainReg,'_ExampleMouse'));
        lowerSEM_extrials=Color_data.(eventName).meanPop.(NormType).(strcat(BrainReg,'_ExampleMouse'))-Color_data.(eventName).semPop.(NormType).(strcat(BrainReg,'_ExampleMouse'));
        
        %plot figures;
        %plot average +/- sem across animals
        tstamps=((-preEventWin+1/fsimaging):1/fsimaging:(postEventWin))';
        set(0, 'CurrentFigure', h1);handl1=plot(tstamps,Color_data.(eventName).meanPop.(NormType).(BrainReg),'Color',figurecolor,'LineWidth',2);box off;hold on;
        xfill=[tstamps; flipud(tstamps)];
        yfill=[lowerSEM_animals;flipud(upperSEM_animals)];
        fill(xfill,yfill,'k','EdgeColor','None','facealpha',.5) ;
        title(strcat(color,'-',eventName,'-Animals')); ylim(ylimit); ylabel(ylab);xlabel('Time(s)');
        
        %plot average +/- sem across trials of example mouse 
        set(0, 'CurrentFigure', h2);handl2=plot(tstamps,Color_data.(eventName).meanPop.(NormType).(strcat(BrainReg,'_ExampleMouse')),'Color',figurecolor,'LineWidth',2);box off;hold on;
        xfill=[tstamps; flipud(tstamps)];
        yfill=[lowerSEM_extrials;flipud(upperSEM_extrials)];
        fill(xfill,yfill,'k','EdgeColor','None','facealpha',.5) ;
        title(strcat(color,'-',eventName,'-ExampleAnimalTrials')); ylim(ylimit); ylabel(ylab);xlabel('Time(s)');
    end

