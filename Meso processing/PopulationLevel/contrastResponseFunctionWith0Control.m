%% This script analyzes visual data and produces contrast response functions and relationship between the blue (cholinergic) and green (RCaMP) data during visual stimulation 
clear all; 
%% input folders 
outputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\DualMiceNewMaxV1DFF(1s)';
outputFolder1='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\VisControl\DualMiceNewMaxV1DFFVisStimControlSpont';%where the preprocessed trial delimited data are 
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
params.preAnalyze=[-1 0];%pre stim window for GRABs/behavior
params.postAnalyze=[0 1]; %post stim window for GRABs/behavior 
params.postAnalyze1=[0 1]; %post stim window for RCaMP

%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end 


%% combine data across mice 
[Comb_BlueTrials]= combineData_vis_old('Blue',outputFolder,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials]= combineData_vis_old('Green',outputFolder,MiceAnalyze,Condition,params);
end 
%[Spike2Out]= combineSpike2Out(outputFolder,MiceAnalyze,Condition); %extract spike2 outputs 

%combine control data across mice 
[Comb_BlueTrials1]= combineData_vis_old('Blue',outputFolder1,MiceAnalyze,Condition,params);
if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
[Comb_GreenTrials1]= combineData_vis_old('Green',outputFolder1,MiceAnalyze,Condition,params);
end 
%[Spike2Out1]= combineSpike2Out(outputFolder1,MiceAnalyze,Condition); %extract spike2 outputs 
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
uniqContrasts=[1 2 5 10 20 50 100]; %1%contrast is actually 0% 
contrastLabels=[0 2 5 10 20 50 100]; 
%tmp=Comb_BlueTrials1.viscontrast_NonNorm_maxV1DFF;
data=Comb_BlueTrials1.viscontrast_NonNorm_parcellsDFF;
for r=1:size(data,1)
    for j=1:size(data,2); 
    if ~isempty(data{r,j})
        to=data{r,j};
        tmp{r,j}=to(:,:,2); 
    end 
    end 
end 
tmp1=Comb_GreenTrials1.viscontrast_DiffNorm_maxV1DFF;
%extract the bottom 3 pseudo contrast trials from the spont session 
for i=1:size(tmp,1)
    currData=cell2mat(tmp(i,:));
    currData1=cell2mat(tmp1(i,:));
    controlDataBlue{i}=currData(:,1:100); 
    controlDataGreen{i}=currData1(:,1:100); 
end 
%ColorATrials=Comb_BlueTrials.viscontrast_NonNorm_maxV1DFF;
data=Comb_BlueTrials.viscontrast_NonNorm_parcellsDFF;
for r=1:size(data,1)
    for j=1:size(data,2); 
    if ~isempty(data{r,j})
        to=data{r,j};
        ColorATrials{r,j}=to(:,:,2); 
    end 
    end 
end 
ColorATrials(:,1)=controlDataBlue; %add the 0% pseudo trial data from spontaneous sessions 
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis'; 
ColorBTrials=Comb_GreenTrials.viscontrast_DiffNorm_maxV1DFF;
ColorBTrials(:,1)=controlDataGreen; %add the 0% pseudo trial data from spontaneous sessions 
ColorB='green'; ColorBResponseType='DiffF'; ColorBRegion='maxV1'; methodDesc='median';
[h,output,output_full]=bluegreenRelateMedian_old(methodDesc,ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder);
xticklabels(contrastLabels); 

ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftVis'; 
ColorB='green'; ColorBResponseType='DiffF'; ColorBRegion='maxV1'; methodDesc='quartile';
[h,output,output_full]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder);
xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); 
diffMat=output.high-output.low;
meanMat=mean(diffMat,2);
semMat=std(diffMat,0,2)./6;
figure;errorbar(log10(uniqContrasts),meanMat,semMat);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('DifferenceHigh-Low-DividedbyQuartile'); 

[ptstat,pdiff,otstat,omeanDiff]=  permutePairedTestV2(output.high',output.low',10000)

saveas(h1,fullfile(figuresFolder,strcat('GRABsHighLow-RCaMPCRF-GRABsDividedby',methodDesc)));


%normalize by subractivng out respone to 0% contrast 
diffMat_H=output.high-output.high(1,:); 
diffMat_L=output.low-output.low(1,:); 
mean_H=mean(diffMat_H,2); 
mean_L=mean(diffMat_L,2); 
semMat_H=std(diffMat_H,0,2)./size(output.high,2);
semMat_L=std(diffMat_L,0,2)./size(output.high,2);
figure;errorbar(log10(uniqContrasts),mean_H,semMat_H);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('Normalized(Subtracted)by0%contrasts-DividedbyMedian'); 
hold on; errorbar(log10(uniqContrasts),mean_L,semMat_L);


figure;plot(log10(uniqContrasts),diffMat_H);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('HighGRABsTrials'); 

figure;plot(log10(uniqContrasts),diffMat_L);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('LowGRABsTrials'); 

%get positive area under the curve for high and low trials 
tmp1=diffMat_H;
tmp1(tmp1<0)=0; 
area_H=trapz(tmp1); 

tmp1=diffMat_L;
tmp1(tmp1<0)=0; 
area_L=trapz(tmp1);

[h,p]=ttest(area_H,area_L); 

%get slope and linear change points 
ho1=figure;plot(log10(uniqContrasts),diffMat_H);title('High-GRABs-data');xticks(log10(uniqContrasts)); xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('RCaMP-DiffF');
ho2=figure;plot(log10(uniqContrasts),diffMat_L);title('Low-GRABs-data');xticks(log10(uniqContrasts)); xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('RCaMP-DiffF');



%% bootstrap output data 
bootstrapTimes=1000; 
for r=1:size(output_full.high,1)
      for s=1:size(output_full.high,2)
           currDataH=output_full.high{r,s}; 
           num_H=numel(currDataH); 
           currMean.randH=zeros(bootstrapTimes);
           currDataL=output_full.low{r,s}; 
           num_L=numel(currDataL);
           currMean.randL=zeros(bootstrapTimes);
           for t=1:bootstrapTimes
           currData_H=datasample(currDataH',num_H); %resample with replacement
           currMean_randH(t)=nanmean(currData_H);            
           currData_L=datasample(currDataL,num_L); %resample with replacement 
           currMean_randL(t)=nanmean(currData_L); 
           end 
           output_B.high(r,s)=nanmean(currMean_randH); 
           output_B.low(r,s)=nanmean(currMean_randL); 
      end 
end 

%% iteraitely get slope and linear change points on non bootstrapped averaged CRF per animal 
diffMat_H=output.high; 
diffMat_L=output.low; 
uniqContrasts=[0.01 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 
h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 

for i=1:size(diffMat_H,2)
currData=diffMat_H(:,i);
xfit=(linspace(log10(uniqContrasts(1)),log10(100),500));
currData=interp1(log10(uniqContrasts),currData',xfit);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end),currData(j:end),1); 
        slope(j)=fitline(1);         
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));         
        meanerror(j)=immse(currData',fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_H1(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_H1(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_H=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h1);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_H,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

currData=diffMat_L(:,i);
xfit=(linspace(log10(uniqContrasts(1)),log10(100),500));
currData=interp1(log10(uniqContrasts),currData',xfit);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end),currData(j:end),1); 
        slope(j)=fitline(1);     
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));        
        meanerror(j)=immse(currData',fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_L1(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_L1(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_L=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h2);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_L,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));    
end 

%% iteraitely get slope and linear change points on non bootstrapped averaged CRF per animal (without inerpolating) on non-bootstrapped data
diffMat_H=output.high; 
diffMat_L=output.low; 
uniqContrasts=[0.01 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 
h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 
for i=1:size(diffMat_H,2)
currData=diffMat_H(:,i);
xfit=log10(uniqContrasts);
fittedline=zeros(length(xfit),length(currData)-2); 
slope=zeros(1,length(currData)-2); 
meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end)',currData(j:end),1); 
        slope(j)=fitline(1); 
        yintercept(j)=fitline(2)' ;
        xintercept(j)=-yintercept(j)/slope(j);%where line crosses x at o 
        xthreshold(j)=(firstMean-yintercept(j))./slope(j);        %where line crosses baseline 
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));         
        meanerror(j)=immse(currData,fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_H2(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_H2(i)=slope(find(meanerror==min(meanerror))); 
    xintercept_H2(i)=10^(xintercept(find(meanerror==min(meanerror)))); 
    xthreshold_H2(i)=10^(xthreshold(find(meanerror==min(meanerror)))); 
    finalfit_H=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h1);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_H,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

currData=diffMat_L(:,i);
xfit=log10(uniqContrasts);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end)',currData(j:end),1); 
        slope(j)=fitline(1);  
        yintercept(j)=fitline(2)'; 
        xintercept(j)=-yintercept(j)/slope(j);%where line crosses x at o 
        xthreshold(j)=(firstMean-yintercept(j))./slope(j);        %where line crosses baseline 
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));        
        meanerror(j)=immse(currData,fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_L2(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_L2(i)=slope(find(meanerror==min(meanerror))); 
    xintercept_L2(i)=10^(xintercept(find(meanerror==min(meanerror)))); 
    xthreshold_L2(i)=10^(xthreshold(find(meanerror==min(meanerror)))); 
    finalfit_L=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h2);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_L,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));    
end 

%% get threshold and slope iteratitley using bootstrapped data 
diffMat_H=output_B.high; 
diffMat_L=output_B.low; 
uniqContrasts=[0.01 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 
h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 

for i=1:size(diffMat_H,2)
currData=diffMat_H(:,i);
xfit=(linspace(log10(uniqContrasts(1)),log10(100),500));
currData=interp1(log10(uniqContrasts),currData',xfit);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end),currData(j:end),1); 
        slope(j)=fitline(1);         
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));         
        meanerror(j)=immse(currData',fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_H3(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_H3(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_H=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h1);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_H,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

currData=diffMat_L(:,i);
xfit=(linspace(log10(uniqContrasts(1)),log10(100),500));
currData=interp1(log10(uniqContrasts),currData',xfit);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end),currData(j:end),1); 
        slope(j)=fitline(1);     
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));        
        meanerror(j)=immse(currData',fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_L3(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_L3(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_L=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h2);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_L,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));    
end 

%% iteraitely get slope and linear change points on non bootstrapped averaged CRF per animal (without inerpolating)
diffMat_H=output_B.high; 
diffMat_L=output_B.low; 
uniqContrasts=[0.01 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 
h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 
for i=1:size(diffMat_H,2)
currData=diffMat_H(:,i);
xfit=log10(uniqContrasts);
fittedline=zeros(length(xfit),length(currData)-2); 
slope=zeros(1,length(currData)-2); 
meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end)',currData(j:end),1); 
        slope(j)=fitline(1);     
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));         
        meanerror(j)=immse(currData,fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_H4(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_H4(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_H=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h1);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_H,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

currData=diffMat_L(:,i);
xfit=log10(uniqContrasts);
fittedline=zeros(length(xfit),length(currData)-2); 
    slope=zeros(1,length(currData)-2); 
    meanerror=zeros(1,length(currData)-2);
    for j=1:length(currData)-2
        firstMean=mean(currData(1:j)); 
        fitline=polyfit(xfit(j:end)',currData(j:end),1); 
        slope(j)=fitline(1);     
        fittedline(xfit<=xfit(j),j)=firstMean; 
        remainingx=setdiff(1:length(xfit),find(xfit<=xfit(j))); 
        fittedline(remainingx,j)=polyval(fitline,xfit(remainingx));        
        meanerror(j)=immse(currData,fittedline(:,j)); 
        %figure;plot(xfit,currData_interp); hold on; plot(xfit,fittedline(:,j),'k'); title(num2str(meanerror(j))); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
    end 
    threshold_L4(i)=10^(xfit(find(meanerror==min(meanerror)))); 
    slope_L4(i)=slope(find(meanerror==min(meanerror))); 
    finalfit_L=fittedline(:,find(meanerror==min(meanerror))); 
    set(0,'CurrentFigure',h2);
    subplot(3,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_L,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));    
end 





%% fit a model with threshold and slope on averaged CRF 

diffMat_H=output.high;
diffMat_L=output.low; 
uniqContrasts=[1 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 

h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 
for i=1:size(diffMat_H,2)
offset=diffMat_H(1,i); %response at 0% contrast    
fnPolySq=@(p1,p2,x) offset+((log10(x))*p1.*(x>p2));
[fitted]=fit(uniqContrasts', diffMat_H(:,i),fnPolySq);
slope_h(i)=fitted.p1; 
thresh_h(i)=fitted.p2;
fitContrasts=linspace(1,100,100); 
y_fitted=feval(fitted,fitContrasts); 
set(0,'CurrentFigure',h1);
subplot(3,2,i);plot(log10(uniqContrasts),diffMat_H(:,i));
 hold on; plot(log10(fitContrasts),y_fitted,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

 data=diffMat_H(:,i)-diffMat_H(1,i);
 linfitted=polyfit(uniqContrasts(2:end)',data(2:end),1);
 slope_lin_h(i)=linfitted(1); 
 
 
offset=diffMat_L(1,i); %response at 0% contrast    
fnPolySq=@(p1,p2,x) offset+((p1*log10(x)).*(x>p2));
[fitted]=fit(uniqContrasts', diffMat_L(:,i),fnPolySq);
slope_l(i)=fitted.p1; 
thresh_l(i)=fitted.p2;
fitContrasts=linspace(1,100,100); 
y_fitted=feval(fitted,fitContrasts); 
set(0,'CurrentFigure',h2);
subplot(3,2,i);plot(log10(uniqContrasts),diffMat_L(:,i));
 hold on; plot(log10(fitContrasts),y_fitted,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
 
  data=diffMat_L(:,i)-diffMat_L(1,i);
 linfitted=polyfit(uniqContrasts(2:end)',data(2:end),1);
 slope_lin_l(i)=linfitted(1); 
end 


%% fit a model with trial CRFs to get threshold and linear slope 
diffMat_H=output_full.high;
diffMat_L=output_full.low; 
uniqContrasts=[0.01 2 5 10 20 50 100]; 
contrastLabels=[0 2 5 10 20 50 100]; 

diffMat_H_M=output.high; 
diffMat_L_M=output.low; 

h1=figure;suptitle('High-GRABs');hold on; h2=figure; suptitle('Low-GRABs');hold on; 
for i=1:size(diffMat_H,2)
 for j=1:size(diffMat_H,1)
     contrasts_H{j,i}=repmat(uniqContrasts(j),1,length(diffMat_H{j,i}));
 end         
offset=diffMat_H_M(1,i); %response at 0% contrast    
fnPolySq=@(p1,p2,x) offset+((log10(x))*p1.*(x>p2));
[fitted]=fit(cell2mat(contrasts_H(:,i)')', (cell2mat(diffMat_H(:,i)'))',fnPolySq);
slope_h(i)=fitted.p1; 
thresh_h(i)=fitted.p2;
fitContrasts=linspace(0.01,100,100); 
y_fitted=feval(fitted,fitContrasts); 
set(0,'CurrentFigure',h1);
subplot(3,2,i);plot(log10(uniqContrasts),diffMat_H_M(:,i));
 hold on; plot(log10(fitContrasts),y_fitted,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));

for j=1:size(diffMat_H,1)
     contrasts_L{j,i}=repmat(uniqContrasts(j),1,length(diffMat_L{j,i}));
 end    
offset=diffMat_L_M(1,i); %response at 0% contrast    
fnPolySq=@(p1,p2,x) offset+((p1*log10(x)).*(x>p2));
[fitted]=fit(cell2mat(contrasts_L(:,i)')', (cell2mat(diffMat_L(:,i)'))',fnPolySq);
slope_l(i)=fitted.p1; 
thresh_l(i)=fitted.p2;
fitContrasts=linspace(0.01,100,100); 
y_fitted=feval(fitted,fitContrasts); 
set(0,'CurrentFigure',h2);
subplot(3,2,i);plot(log10(uniqContrasts),diffMat_L_M(:,i));
 hold on; plot(log10(fitContrasts),y_fitted,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));
end 







figure;errorbar(log10(uniqContrasts),meanMat,semMat);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('DifferenceHigh-Low-DividedbyMedian'); 
[ptstat,pdiff,otstat,omeanDiff]=  permutePairedTestV2(output.high',output.low',10000)
saveas(h,fullfile(figuresFolder,strcat('GRABsHighLow-RCaMPCRF-GRABsDividedby',methodDesc))); 



[output]=bluegreenRelateMedianQuartile(ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder);
% combine data across animals and get statistics 
%average across animals and make a matrix 
ColorB_animalAve=squeeze(nanmean(output,2)); 
ColorB_subO=ColorB_animalAve-ColorB_animalAve(1,:); 


figure; imagesc(ColorB_subO'); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel('Quartile10%');   


xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); 


 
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
