%% This script analyzes visual data and produces contrast response functions and relationship between the blue (cholinergic) and green (RCaMP) data during visual stimulation 
clear all; 
%% input folders 
outputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\VisControl\DualMiceNewMaxV1DFFVisStimControlSpont';%where the preprocessed trial delimited data are 
figuresFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\Figures\VisualStimResponse'; %where you want to save the figures 
% input mice folder names 
MiceAnalyze=[{'grabAM10\imaging with 575 excitation'},{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'},{'grabAM07\imaging with 575 excitation'},{'grabAM06\imaging with 575 excitation'},{'grabAM05\imaging with 575 excitation'}];
Condition='NoDrug'; 
EEGRemove=[1]; % animal idx if you want to remove all EEG for this animal 
%% parameters 
params.fsspike2=5000; %spike2 sampling rate 
params.fsimaging=10; %imaging sampling rate
params.fspupilcam=10; %pupil cam sampling rate 
params.visDur=2;%visual stim duration in s
params.visITI=5; %visual stim iti in s 
params.signalsExtraction.sigs = 'RCaMP_AC';% 'blueuv' or 'RCaMP_AC'
%parameters classify visual trials as run vs sit 
params.runSpeedThresSit=0.02; %speed threshold in m/s
params.runSpeedThresRun=0.02; %speed threshold in m/s 
params.minRunSitTrialDuration=10; %minimum buffer time in s between wheelOnset/WheelOffset and visual stimulus times 
%parameters for analysis window for events (airpuff and visstim)
params.preEventWin=2; %pre event window in seconds 
params.baselineWin=[0 2]; %use this period to calculate baseline during within trial normalization 
params.postEventWin=5;%post event window in seconds 
params.visAnalyze=1;%analyze visual stim during this period upon stim start 
params.visPlotData=[-1 2]; %plot visual in seconds before and after 
params.uniqContrasts=[2 5 10 20 50 100]; % all contrasts presented 
params.wheelDownsSampleFactor=100; %downsampling factor for wheel speed for plotting purposes
params.preAnalyze=[-2 0];%pre stim window for GRABs/behavior
params.postAnalyze=[0 2]; %post stim window for GRABs/behavior 
params.postAnalyze1=[0 1]; %post stim window for RCaMP

%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end 


%% combine data across mice 
[Comb_BlueTrials]= combineData_vis('Blue',outputFolder,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials]= combineData_vis('Green',outputFolder,MiceAnalyze,Condition,params);
end 
[Spike2Out]= combineSpike2Out(outputFolder,MiceAnalyze,Condition); %extract spike2 outputs 
%% make contrast response functions in maxV1 (top 20% of pixesl in V1) for all colors 
%average across all trials of within an animal and do population averages for each contrast across animals
Blue_viscont_znorm_animals=cellfun(@(x) nanmean(x,2),Comb_BlueTrials.viscontrast_ZNorm_maxV1DFF,'UniformOutput',false); 
Green_viscont_znorm_animals=cellfun(@(x) nanmean(x,2),Comb_GreenTrials.viscontrast_ZNorm_maxV1DFF,'UniformOutput',false); 

Green_viscont_znorm_allAnimals=nan(length(Green_viscont_znorm_animals{1,100}), size(Green_viscont_znorm_animals,1), size(Green_viscont_znorm_animals,2)); 
Blue_viscont_znorm_allAnimals=nan(length(Blue_viscont_znorm_animals{1,100}), size(Blue_viscont_znorm_animals,1), size(Blue_viscont_znorm_animals,2)); 

tstamps=((-params.preEventWin+1/params.fsimaging):1/params.fsimaging:(params.postEventWin))'; 
uniqContrasts=params.uniqContrasts; 
%population averages across animals for each ontrast 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       startPlotRange=(params.visPlotData(1)+params.preEventWin)*params.fsimaging;
       endPlotRange=(params.visPlotData(2)+params.preEventWin)*params.fsimaging;
       %% green traces 
       tmp1=cell2mat(Green_viscont_znorm_animals(:,Contrastidx)'); 
       Green_viscont_znorm_allAnimals(:,:,Contrastidx)= tmp1;  
       %mean and std of time traces across animals and plot sem traces
       Mean_Green=nanmean(tmp1,2);
       std_Green=nanstd(tmp1,0,2);
       sem_Green=std_Green./sqrt(size(tmp1,2)); 
       loSEM_Green=Mean_Green-sem_Green;
       upSEM_Green=Mean_Green+sem_Green; 
       
       h(i) = figure; subplot(2,1,1); 
       plot(tstamps(startPlotRange:endPlotRange),Mean_Green(startPlotRange:endPlotRange),'k'); box off;hold on; 
       xfill=[tstamps(startPlotRange:endPlotRange); flipud(tstamps(startPlotRange:endPlotRange))];
       yfill=[loSEM_Green(startPlotRange:endPlotRange);flipud(upSEM_Green(startPlotRange:endPlotRange))];
       fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5) ; xlim([params.visPlotData])
       title(strcat('VisStim',num2str(Contrastidx),'%-Animals')); ylim([-1 4]); ylabel('ZScore');
       ylim ([-0.5 2.5]);xlabel('Time (s)'); box off; hold on; 
        
       %mean and std of activity during time period specified by params.visAnalyze(1s) of vis stim 
       startVisFrame=params.preEventWin*params.fsimaging;
       endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
       tmp2=nanmean(tmp1(startVisFrame:endVisFrame,:),1);
       Green_viscont_AveZnorm_stimPeriod(i,:)=tmp2; 
       Mean_visGreen(i)=nanmean(tmp2); 
       std_visGreen(i)=nanstd(tmp2);
       sem_visGreen(i)=std_visGreen(i)./sqrt(length(tmp2)); 
       loSEM_visGreen(i)=Mean_visGreen(i)-sem_visGreen(i);
       upSEM_visGreen(i)=Mean_visGreen(i)+sem_visGreen(i); 
  
       %% blue traces 
       tmp1=cell2mat(Blue_viscont_znorm_animals(:,Contrastidx)'); 
       Blue_viscont_znorm_allAnimals(:,:,Contrastidx)= tmp1;  
       %mean and std of time traces across animals and plot sem traces
       Mean_Blue=nanmean(tmp1,2);
       std_Blue=nanstd(tmp1,0,2);
       sem_Blue=std_Blue./sqrt(size(tmp1,2)); 
       loSEM_Blue=Mean_Blue-sem_Blue;
       upSEM_Blue=Mean_Blue+sem_Blue; 
  
       subplot(2,1,2) 
       plot(tstamps(startPlotRange:endPlotRange),Mean_Blue(startPlotRange:endPlotRange),'k');box off; hold on; 
       xfill=[tstamps(startPlotRange:endPlotRange); flipud(tstamps(startPlotRange:endPlotRange))];
       yfill=[loSEM_Blue(startPlotRange:endPlotRange);flipud(upSEM_Blue(startPlotRange:endPlotRange))];
       fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5) ;xlim([params.visPlotData])
       title(strcat('VisStim',num2str(Contrastidx),'%-Animals')); ylim([-1 4]); ylabel('Zscore')
       ylim ([-0.5 2.5]); xlabel('Time (s)');box off; 
       saveas(h(i),fullfile(figuresFolder,strcat('VisualStim_PopAverageTrials-',num2str(Contrastidx),'%-Animals'))); 
       
       %mean and std of activity during time period specified by params.visAnalyze(1s) of vis stim 
       startVisFrame=params.preEventWin*params.fsimaging;
       endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
       tmp2=nanmean(tmp1(startVisFrame:endVisFrame,:),1);
       Blue_viscont_AveZnorm_stimPeriod(i,:)=tmp2; 
       Mean_visBlue(i)=nanmean(tmp2); 
       std_visBlue(i)=nanstd(tmp2);
       sem_visBlue(i)=std_visBlue(i)./sqrt(length(tmp2)); 
       loSEM_visBlue(i)=Mean_visBlue(i)-sem_visBlue(i);
       upSEM_visBlue(i)=Mean_visBlue(i)+sem_visBlue(i);   
   
end       

%% make contrast response functions on population data averaged across animals 
h2=figure;handle=errorbar(log10(uniqContrasts),Mean_visGreen,sem_visGreen,'r'); xlabel('Log contrast'); ylabel('ZScore');
title('Zscore-1sStim-Green'); box off; hold on; 
%if you want to fit  polynomial 
p = polyfit(log10(uniqContrasts),Mean_visGreen,2);
y1 = polyval(p,log10(uniqContrasts));
plot(log10(uniqContrasts),y1);
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]); 

saveas(h2,fullfile(figuresFolder,'GreenContrastResponseFunction_PopulationAveragewithFit')); 

h3=figure;errorbar(log10(uniqContrasts),Mean_visBlue,sem_visBlue,'g'); box off; xlabel('Log contrast');
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]);ylabel('ZScore');title('Zscore-1sStim-Blue');ylim([-0.5 1]) 
saveas(h3,fullfile(figuresFolder,'BlueContrastResponseFunction_PopulationAverage')); 

set(0,'CurrentFigure',h2), hold on; handle1=errorbar(log10(uniqContrasts),Mean_visBlue,sem_visBlue,'g');
legend([handle handle1],[{'RCaMP','GRABs'}]);
saveas(h2,fullfile(figuresFolder,'CombinedBlueGreenVisualContrastResponseFunction')); 


%% plot trial averaged data for each animal and each contrast
h1=figure;h2=figure;j=1;
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       tmp1=cell2mat(Green_viscont_znorm_animals(:,Contrastidx)'); 
       set(0, 'CurrentFigure', h1);subplot(length(uniqContrasts),1,j); plot(tstamps,tmp1); ylim([-1 2.5]); ylabel('ZScore')
       title(strcat('GreenVisStim ',num2str(Contrastidx),'%')); box off 
       if i==length(uniqContrasts)
         xlabel('Time(s)'); 
       end     
       
       tmp2=cell2mat(Blue_viscont_znorm_animals(:,Contrastidx)');
       set(0, 'CurrentFigure', h2);subplot(length(uniqContrasts),1,j); plot(tstamps,tmp2);  ylim([-1 2.5]); ylabel('ZScore')
       title(strcat('BlueVisStim ',num2str(Contrastidx),'%')); box off 
       if i==length(uniqContrasts)
         xlabel('Time(s)'); 
       end 
       j=j+1;
end       
 saveas(h1,fullfile(figuresFolder,'GreenVisualStim-IndividualAnimalTrace-TrialAveraged'))
 saveas(h2,fullfile(figuresFolder,'BlueVisualStim-IndividualAnimalTrace-TrialAveraged'))
%% plot changes in responses to visual stim over time in a session for 100% contrast and all contrasts
% typically the first five trials of a session get removed due to filtering
% plot 100% contrast trials by trial order for each animal
contrast100=Comb_BlueTrials.viscontrast_ZNorm_maxV1DFF(:,2); 
for k=1:length(contrast100)
    currAnimalData=contrast100{k}; 
    startVisFrame=params.preEventWin*params.fsimaging;
    endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
    stimData=nanmean(currAnimalData(startVisFrame:endVisFrame,:),1);
    figure;plot(stimData); 
end 

%plot all trials by trial order for each animal (up to the first 100) 
allContrasts=Comb_BlueTrials.viscontrast_ZNorm_maxV1DFF;
for k=1:size(allContrasts,1)
    currAnimalData=cell2mat(allContrasts(k,:)); 
    currIdx=cell2mat(Spike2Out.contrastId(k,:)'); 
    [~,SortedIdx]=sort(currIdx); 
    currAnimalData_Sort=currAnimalData(:,SortedIdx); 
    startVisFrame=params.preEventWin*params.fsimaging;
    endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
    stimData=nanmean(currAnimalData_Sort(startVisFrame:endVisFrame,:),1);
    figure;plot(stimData(1:100)); 
end 

 
%% determine the relationship between cholinergic activity in blue and visual response to different contrastss
%divide up data by median of mean GRABs response into two halves and plot RCaMP CRFs for high/low data 
postStimFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fsimaging)); %post stimulus acetylcholine window 
ColorBAnalyzeFrames=(((params.postAnalyze1(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze1(2)+params.preEventWin)*params.fsimaging)); %post stimulus RCaMP window 
preStimFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fsimaging)); %pre stimulus acetylcholine window 

ColorATrials=Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp;
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis'; 
ColorBTrials=Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF;
ColorB='green'; ColorBResponseType='ZNorm'; ColorBRegion='maxV1'; methodDesc='median';
[h,output]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder);

saveas(h,fullfile(figuresFolder,strcat('GRABsHighLow-RCaMPCRF-GRABsDividedby',methodDesc))); 

ColorATrials=Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp;
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis'; 
ColorBTrials=Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF;
ColorB='green'; ColorBResponseType='ZNorm'; ColorBRegion='maxV1'; methodDesc='quartile';
[h1,output]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder);

saveas(h1,fullfile(figuresFolder,strcat('GRABsHighLow-RCaMPCRF-GRABsDividedby',methodDesc))); 
%% scatter plot and correlation values for all trials withour sepration into quartiles
%correlation between averaged pre-stim or post-stim cholinergic response and  averaged post-stim RCaMP response  
postStimFrames=20:30; %post -stimulus window for deteectign acetylcholine levels , in frames
preStimFrames=10:19;%pre stimulus window for detecting acetylcholine levels ,  in frames
ColorBAnalyzeFrames=20:30; %analyze color b (green) in this time period , in frames 
h1=figure; suptitle('PreBluevsPostGreen (allTrialsallAnimals)'); h2=figure; suptitle('PostBluevsPostGreen (allTrialsallAnimals)'); 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       combinedBlue=cell2mat(Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp(:,Contrastidx)');
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
        
       combinedGreen=cell2mat(Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF(:,Contrastidx)'); 
       postStimGreen=nanmean(combinedGreen(ColorBAnalyzeFrames,:),1); 
       
       corrCont1(i,:)=corr(preStimBlue',postStimGreen'); 
       set(0, 'CurrentFigure', h1);subplot(3,2,i);scatter(preStimBlue,postStimGreen); title(strcat('Contrast',num2str(Contrastidx),'% corrvalue:',num2str(corrCont1(i,:))));
       ylabel('ChangeDFF-PostStimGreen');xlabel('DFF-PreStimBlue'); hold on; 
       lsline; %add a least squares lines  
       
       corrCont2(i,:)=corr(postStimBlue',postStimGreen'); 
       set(0, 'CurrentFigure', h2);subplot(3,2,i); scatter(postStimBlue,postStimGreen); title(strcat('Contrast',num2str(Contrastidx),'% corrvalue:',num2str(corrCont2(i,:)))); hold on; 
       ylabel('ChangeDFF-PostStimGreen');xlabel('DFF-PostStimBlue'); hold on; 
       lsline; %add a least squares line 
       
   
end 
saveas(h1,fullfile(figuresFolder,'PreBluevsPostGreenScatter-ChangeDFF')); 
saveas(h2,fullfile(figuresFolder,'PostBluevsPostGreenScatter-ChangeDFF')); 

%correlation between averaged pre-stim or post-stim cholinergic response and  slope of post-stim RCaMP response
postStimFrames=20:30; %post -stimulus window for deteectign acetylcholine levels , in frames
preStimFrames=10:19;%pre stimulus window for detecting acetylcholine levels ,  in frames
ColorBAnalyzeFrames=21:26; %analyze color b (green) in this time period , in frames 
h1=figure; suptitle('PreBluevsPostGreen (allTrialsallAnimals)'); h2=figure; suptitle('PostBluevsPostGreen (allTrialsallAnimals)');  
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       combinedBlue=cell2mat(Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp(:,Contrastidx)');
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
        
       combinedGreen=cell2mat(Comb_GreenTrials.viscontrast_NonNorm_maxV1DFF(:,Contrastidx)'); 
       combinedGreen=fillmissing(combinedGreen,'linear',1); 
       for r=1:size(combinedGreen,2)          
          constants=polyfit(ColorBAnalyzeFrames',combinedGreen(ColorBAnalyzeFrames,r),1); %extract slope from the time trace
          slope(r)=constants(1); %extract slope from the time trace 
       end 
       postStimGreen=slope;clear slope; 
       
       corrCont1(i,:)=corr(preStimBlue',postStimGreen'); 
       set(0, 'CurrentFigure', h1);subplot(3,2,i); scatter(preStimBlue,postStimGreen); title(strcat('Contrast',num2str(Contrastidx),'% corrvalue:',num2str(corrCont1(i,:)))); hold on; 
       ylabel('Slope-PostStimGreen');xlabel('DFF-PreStimBlue'); hold on; 
       lsline; %add a least squares lines  
       
       corrCont2(i,:)=corr(postStimBlue',postStimGreen'); 
       set(0, 'CurrentFigure', h2);subplot(3,2,i);  scatter(postStimBlue,postStimGreen); title(strcat('Contrast',num2str(Contrastidx),'% corrvalue:',num2str(corrCont2(i,:)))); hold on; 
       ylabel('Slope-PostStimGreen');xlabel('DFF-PostStimBlue'); hold on; 
       lsline; %add a least squares line 
end
saveas(h1,fullfile(figuresFolder,'PreBluevsPostGreenScatter-SlopeDFF')); 
saveas(h2,fullfile(figuresFolder,'PostBluevsPostGreenScatter-SlopeDFF')); 


%% separate lcoomotion and quiescence trials (by threshold of running speed) and determine the relationship between blue and green visual responses 
%find run/sit trials by threshold of speed during the trial

preStimFrames=1:2*params.fsspike2; 
postStimFrames=(2*params.fsspike2+1):4*params.fsspike2; 
runSpeed=Comb_BlueTrials.visStim_RunSpeed; 
for k=1:length(runSpeed) % for each mouse
   currData=runSpeed{1,k}([preStimFrames postStimFrames],:);
   for i=1:size(currData,2)% for each trial 
    runTrials{k}(i)=sum(currData(:,i)>params.runSpeedThresRun)==size(currData,1); %identify run trials as those where speed at every time point iwthin the specified window exceeds the run threshold 
    sitTrials{k}(i)=sum(currData(:,i)<abs(params.runSpeedThresSit))==size(currData,1); %identify run trials as those where speed at every time point iwthin the specified window exceeds the run threshold 
   end 
   for r=params.uniqContrasts
        currIdx=Spike2Out.contrastId{k,r};
        runTrialsContrasts{k,r}=runTrials{k}(currIdx);
        sitTrialsContrasts{k,r}=sitTrials{k}(currIdx);
    end
end   

%find run trials based on wheel on wheel off points 
for r=1:size(Spike2Out.stimstartTimes,1)
    for s=1:size(Spike2Out.stimstartTimes,2)
        stimTimes=Spike2Out.stimstartTimes{r,s};
        wheelOnTimes=Spike2Out.allwheelOnTimes{r,s};
        wheelOffTimes=Spike2Out.allwheelOffTimes{r,s};
        sitOnTimes=wheelOffTimes(1:end-1);
        sitOffTimes=wheelOnTimes(2:end);
        if isempty(stimTimes), continue; end ;
        for t=1:length(stimTimes)
            currStim=stimTimes(t);
            RunTrials{s}(t)=0; SitTrials{s}(t)=0;
            % find running  trials that fall between wheelOnTimes and wheelOffTimes with some offset
            tmp=find(wheelOnTimes<=(currStim-params.minRunSitTrialDuration) & wheelOffTimes>=(currStim+params.minRunSitTrialDuration));
            if ~isempty(tmp),RunTrials{s}(t)=1;end
            % find sitting trials
            if currStim<wheelOnTimes(1) %if the visual stim occurs before the first wheel onset when mouse is sitting
                SitTrials{s}(t)=currStim+params.minRunSitTrialDuration<=wheelOnTimes(1);
            elseif currStim>wheelOffTimes(end) %if the visual stim occurs after the last wheel offset when mouse is sitting
                SitTrials{s}(t)=currStim>=params.minRunSitTrialDuration+wheelOffTimes(end);
            else %for other trials find that fall between sitOntimes and sitOffTimes with some offset
                tmp1=find(sitOnTimes<=(currStim-params.minRunSitTrialDuration) & sitOffTimes>=(currStim+params.minRunSitTrialDuration));
                if ~isempty(tmp1),SitTrials{s}(t)=1; end
            end
        end
    end
    %combine across sessions within a mouse
    RunTrialsFinal{r}=logical(cell2mat(RunTrials)); SitTrialsFinal{r}=logical(cell2mat(SitTrials));
    clear RunTrials SitTrials
    
    for k=params.uniqContrasts
        currIdx=Spike2Out.contrastId{r,k};
        runTrialsContrastsFinal{r,k}=RunTrialsFinal{r}(currIdx);
        sitTrialsContrastsFinal{r,k}=SitTrialsFinal{r}(currIdx);
    end
end

%run trials 
postStimFrames=20:30; %post -stimulus window for deteectign acetylcholine levels 
preStimFrames=10:19;%pre stimulus window for detecting acetylcholine levels 
ColorBAnalyzeFrames=20:30; %analyze color b (RCaMP visual) in this time period 
AllTrials_ColorA=Comb_BlueTrials.viscontrast_NonNorm_LeftVis_dffIntp;
AllTrials_ColorB=Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF;
for k=1:length(runSpeed) % for each mouse
    for r=params.uniqContrasts
        runTrials_ColorA{k,r}=AllTrials_ColorA{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_ColorA{k,r}=AllTrials_ColorA{k,r}(:,sitTrialsContrastsFinal{k,r}); 
        runTrials_ColorB{k,r}=AllTrials_ColorB{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_ColorB{k,r}=AllTrials_ColorB{k,r}(:,sitTrialsContrastsFinal{k,r}); 
    end   
end
%% siting trials 
ColorATrials =sitTrials_ColorA; 
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis-Sit'; 
ColorBTrials=sitTrials_ColorB; 
ColorB='green'; ColorBResponseType='ChangeDFF'; ColorBRegion='maxV1-Sit'; metricO='mean'; 
bluegreenRelateQuartile(ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion,metricO,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder)

%% run trials 
ColorATrials =runTrials_ColorA; 
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis-Run'; 
ColorBTrials=runTrials_ColorB; 
ColorB='green'; ColorBResponseType='ChangeDFF'; ColorBRegion='maxV1-Run'; metricO='mean'; 
bluegreenRelateQuartile(ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion,metricO,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder)

%% run vs sit contrast response funciton RCaMP, including all trials  
visTrials_Green=Comb_GreenTrials.viscontrast_ZNorm_maxV1DFF;
visTrials_Blue=Comb_BlueTrials.viscontrast_ZNorm_maxV1DFF;
for k=1:length(runSpeed) % for each mouse
    for r=params.uniqContrasts
        runTrials_visGreen{k,r}=visTrials_Green{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_visGreen{k,r}=visTrials_Green{k,r}(:,sitTrialsContrastsFinal{k,r}); 
        runTrials_visBlue{k,r}=visTrials_Blue{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_visBlue{k,r}=visTrials_Blue{k,r}(:,sitTrialsContrastsFinal{k,r}); 
    end   
end
i=1;
for j=uniqContrasts
    startVisFrame=params.preEventWin*params.fsimaging;
    endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
    sitTrialscontrastGreen{i}=cell2mat(sitTrials_visGreen(:,j)'); 
    tmp=nanmean(sitTrialscontrastGreen{i}(startVisFrame:endVisFrame,:),1); 
    meanSitGreen(i)=mean(tmp); 
    semSitGreen(i)=std(tmp)./sqrt(length(tmp)); 
    
   
    runTrialscontrastGreen{i}=cell2mat(runTrials_visGreen(:,j)'); 
    tmp=nanmean(runTrialscontrastGreen{i}(startVisFrame:endVisFrame,:),1); 
    meanRunGreen(i)=mean(tmp); 
    semRunGreen(i)=std(tmp)./sqrt(length(tmp)); 
    
    
     sitTrialscontrastBlue{i}=cell2mat(sitTrials_visBlue(:,j)'); 
    tmp=nanmean(sitTrialscontrastBlue{i}(startVisFrame:endVisFrame,:),1); 
    meanSitBlue(i)=mean(tmp); 
    semSitBlue(i)=std(tmp)./sqrt(length(tmp)); 
    
   
    runTrialscontrastBlue{i}=cell2mat(runTrials_visBlue(:,j)'); 
    tmp=nanmean(runTrialscontrastBlue{i}(startVisFrame:endVisFrame,:),1); 
    meanRunBlue(i)=mean(tmp); 
    semRunBlue(i)=std(tmp)./sqrt(length(tmp)); 
    
    i=i+1;
    
end 


h1=figure;errorbar(log10(uniqContrasts),meanRunGreen,semRunGreen,'b'); xlabel('Log contrast'); ylabel('ZScore');hold on; 
errorbar(log10(uniqContrasts),meanSitGreen,semSitGreen,'g'); xlabel('Log contrast'); ylabel('ZScore');
title('Zscore-1sStim-Green'); box off; hold on; legend('Run','Sit'); 
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]); 

h2=figure;errorbar(log10(uniqContrasts),meanRunBlue,semRunBlue,'b'); xlabel('Log contrast'); ylabel('ZScore');hold on; 
errorbar(log10(uniqContrasts),meanSitBlue,semSitBlue,'g'); xlabel('Log contrast'); ylabel('ZScore');
title('Zscore-1sStim-Blue'); box off; hold on; legend('Run','Sit'); 
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]); 


%% run vs sit contrast response funciton RCaMP, including equal number of run and sit trials by downsampling sit trials 
visTrials_Green=Comb_GreenTrials.viscontrast_ZNorm_maxV1DFF;
visTrials_Blue=Comb_BlueTrials.viscontrast_ZNorm_maxV1DFF;
for k=1:length(runSpeed) % for each mouse
    for r=params.uniqContrasts
        runTrials_visGreen{k,r}=visTrials_Green{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_visGreen{k,r}=visTrials_Green{k,r}(:,sitTrialsContrastsFinal{k,r}); 
        runTrials_visBlue{k,r}=visTrials_Blue{k,r}(:,runTrialsContrastsFinal{k,r}); 
        sitTrials_visBlue{k,r}=visTrials_Blue{k,r}(:,sitTrialsContrastsFinal{k,r}); 
    end   
end
i=1;
for j=uniqContrasts
    runTrialscontrastGreen{i}=cell2mat(runTrials_visGreen(:,j)'); 
    tmp=nanmean(runTrialscontrastGreen{i}(startVisFrame:endVisFrame,:),1);
    numSamples=length(tmp); 
    meanRunGreen(i)=mean(tmp); 
    semRunGreen(i)=std(tmp)./sqrt(numSamples); 
    
    startVisFrame=params.preEventWin*params.fsimaging;
    endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
    sitTrialscontrastGreen{i}=cell2mat(sitTrials_visGreen(:,j)'); 
    tmp=nanmean(sitTrialscontrastGreen{i}(startVisFrame:endVisFrame,:),1); 
    numSamples1=length(tmp);
    subSamples=randsample(numSamples1,numSamples); 
    meanSitGreen(i)=mean(tmp(subSamples)); 
    semSitGreen(i)=std(tmp(subSamples))./sqrt(numSamples); 
    
    runTrialscontrastBlue{i}=cell2mat(runTrials_visBlue(:,j)'); 
    tmp=nanmean(runTrialscontrastBlue{i}(startVisFrame:endVisFrame,:),1);
    numSamples=length(tmp); 
    meanRunBlue(i)=mean(tmp); 
    semRunBlue(i)=std(tmp)./sqrt(numSamples); 
    
    startVisFrame=params.preEventWin*params.fsimaging;
    endVisFrame=startVisFrame+params.visAnalyze*params.fsimaging;
    sitTrialscontrastBlue{i}=cell2mat(sitTrials_visBlue(:,j)'); 
    tmp=nanmean(sitTrialscontrastBlue{i}(startVisFrame:endVisFrame,:),1); 
    numSamples1=length(tmp);
    subSamples=randsample(numSamples1,numSamples); 
    meanSitBlue(i)=mean(tmp(subSamples)); 
    semSitBlue(i)=std(tmp(subSamples))./sqrt(numSamples); 
    
    i=i+1;
    
end 

h3=figure;errorbar(log10(uniqContrasts),meanRunGreen,semRunGreen,'b'); xlabel('Log contrast'); ylabel('ZScore');hold on; 
errorbar(log10(uniqContrasts),meanSitGreen,semSitGreen,'g'); xlabel('Log contrast'); ylabel('ZScore');
title('Zscore-1sStim-Green'); box off; hold on; legend('Run','Sit'); 
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]); 

h4=figure;errorbar(log10(uniqContrasts),meanRunBlue,semRunBlue,'b'); xlabel('Log contrast'); ylabel('ZScore');hold on; 
errorbar(log10(uniqContrasts),meanSitBlue,semSitBlue,'g'); xlabel('Log contrast'); ylabel('ZScore');
title('Zscore-1sStim-Blue'); box off; hold on; legend('Run','Sit'); 
xticks([log10(2),log10(5),log10(10),log10(20),log10(50),log10(100)]);
xticklabels([{'2','5','10','20','50','100'}]); 
