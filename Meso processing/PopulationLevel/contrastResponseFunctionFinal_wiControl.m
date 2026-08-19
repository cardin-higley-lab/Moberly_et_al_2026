%% This script analyzes visual data and produces contrast response functions and relationship between the blue (cholinergic) and green (RCaMP) data during visual stimulation 
clear all; 
%% input folders 
inputFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\DualMiceNewMaxV1DFF(1s)';%where the preprocessed contrast data are 
inputFolder1='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\VisControl\DualMiceNewMaxV1DFFVisStimControlSpont';%where the preprocessed 0% control data are 
figuresFolder='Z:\GRABS_Data\Analyzed_SVDMethodPatch14\Figures\VisualStimResponse'; %where you want to save the output results and  figures 
% input mice folder names 
MiceAnalyze=[{'grabAM10\imaging with 575 excitation'},{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'},{'grabAM07\imaging with 575 excitation'},{'grabAM06\imaging with 575 excitation'},{'grabAM05\imaging with 575 excitation'}];
EEGRemove=[1]; % animal idx if you want to remove all EEG for this animal 
%% input parameters 
params.fsspike2=5000; %spike2 sampling rate 
params.fsimaging=10; %imaging sampling rate
params.fspupilcam=10; %pupil cam sampling rate 
params.visDur=2;%visual stim duration in s
params.visITI=5; %visual stim iti in s 
params.signalsExtraction.sigs = 'RCaMP_AC';% 'blueuv' or 'RCaMP_AC'
%parameters to classify visual trials as run vs sit 
params.runSpeedThresSit=0.02; %speed threshold in m/s
params.runSpeedThresRun=0.02; %speed threshold in m/s 
params.minRunSitTrialDuration=10; %minimum sit or run duration 
%parameters for for events (visstim)
params.maxPixels=0.2; %extract area of maximal V1 activity (ROI in V1) as the top % pixels specfified here 
params.preEventWin=2; %pre event window in seconds 
params.baselineWin=[-2 0]; %use this period to calculate baseline during within trial normalization 
params.postEventWin=5;%post event window in seconds 
params.visAnalyze=[0 1];%analyze visual stim during this period upon stim start 
params.visPlotData=[-1 2]; %plot visual in seconds before and after 
params.uniqContrasts=[2 5 10 20 50 100]; % all contrasts presented 
params.wheelDownsSampleFactor=100; %downsampling factor for wheel speed for plotting purposes
params.preAnalyze=[-1 0];%pre stim window for GRABs/behavior
params.postAnalyze=[0 1]; %post stim window for GRABs/behavior 
params.postAnalyze1=[0 1]; %post stim window for RCaMP

%% load functions and create figures folder 
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
if ~exist(figuresFolder),mkdir(figuresFolder); end 

%% extract visual trial data, and combine across mice
load('parcells_updated121519.mat');parcells=parcells_new; %load parcells 
%combine visual contrast data across mice 
tic
if ~exist(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars')))
[Comb,DataS,allVisPixels]= combineData_vis(inputFolder,figuresFolder,MiceAnalyze,params,parcells,0);
save(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars')),'Comb','allVisPixels','-v7.3'); 
save(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%SessionVars')),'DataS','-v7.3'); 
else
load(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars')),'Comb','allVisPixels');
load(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%SessionVars')),'DataS');
end 
toc
%[Spike2Out]= combineSpike2Out(inputFolder,MiceAnalyze,Condition); %extract spike2 outputs 

%combine control data across mice and extract activity in max pixels from experimental mice above
if ~exist(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars1')))
[Comb1,DataS1]= combineData_vis(inputFolder1,figuresFolder,MiceAnalyze,params,parcells,1);
save(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars1')),'Comb1','-v7.3'); 
save(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%SessionVars1')),'DataS1','-v7.3'); 
else
load(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%CombinedVars1')),'Comb1');
load(fullfile(figuresFolder,strcat('Top',num2str(100*params.maxPixels),'%SessionVars1')),'DataS1');
end
%[Spike2Out1]= combineSpike2Out(inputFolder1,MiceAnalyze,Condition); %extract spike2 outputs 
%% make contrast response functions in maxV1 (top % pixesls in V1) for all colors 
uniqContrasts=params.uniqContrasts; 
contrastLabels=[2 5 10 20 50 100]; 

%average across all trials for each contrast within an animal 
Blue_viscont_znorm_animals=cellfun(@(x) nanmean(x,2),Comb.blue.viscontrast_DiffNorm_maxV1DFF,'UniformOutput',false); 
Green_viscont_znorm_animals=cellfun(@(x) nanmean(x,2),Comb.green.viscontrast_DiffNorm_maxV1DFF,'UniformOutput',false); 
%get CRFs
[h1,h2,h3,h4,Green_viscont_allAnimals,Blue_viscont_allAnimals,Green_viscont_aveStimTrace,Blue_viscont_aveStimTrace]= makeCRFs(Green_viscont_znorm_animals,...
    Blue_viscont_znorm_animals,{'RCaMP'},{'GRABs'},'DiffDFF',[-0.001 0.01],params,uniqContrasts, contrastLabels);

saveas(h1,fullfile(figuresFolder,'CombinedBlueGreenVisualContrastAveragedTraceDiffNorm.fig')); saveas(h1,fullfile(figuresFolder,'CombinedBlueGreenVisualContrastAveragedTraceDiffNorm.pdf')); 
saveas(h4,fullfile(figuresFolder,'CombinedBlueGreenVisualContrastResponseFunctionDiffNorm.fig')); saveas(h4,fullfile(figuresFolder,'CombinedBlueGreenVisualContrastResponseFunctionDiffNorm.pdf')); 

saveas(h2,fullfile(figuresFolder,'GreenVisualStim-IndividualAnimalTrace-TrialAveragedDiffNorm'));
saveas(h3,fullfile(figuresFolder,'BlueVisualStim-IndividualAnimalTrace-TrialAveragedDiffNorm'));

%% determine the relationship between cholinergic activity in blue and visual response to different contrastss
%divide up data by median of mean GRABs response into two halves and plot RCaMP CRFs for high/low data 
postStimFrames=(((params.postAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze(2)+params.preEventWin)*params.fsimaging)); %post stimulus window for GRABs
ColorBAnalyzeFrames=(((params.postAnalyze1(1)+params.preEventWin)*params.fsimaging)+1):(((params.postAnalyze1(2)+params.preEventWin)*params.fsimaging)); %post stimulus RCaMP window 
preStimFrames=(((params.preAnalyze(1)+params.preEventWin)*params.fsimaging)+1):(((params.preAnalyze(2)+params.preEventWin)*params.fsimaging)); %pre stimulus window for GRABs

%combine spontaneous  control data (as 0% contrast trials) with visual contrast data 
uniqContrasts=[1 2 5 10 20 50 100]; %0.1 here is 0%, so that taking log wouldn't reuslt in inf value
contrastLabels=[0 2 5 10 20 50 100];% contrast labels for plotting  

%extract control data where pseudo trials are created using the visual stim timing and contrast info from the corresponding visual session 
tmp=Comb1.blue.viscontrast_NonNorm_LeftV1_dffIntp;
tmp1=Comb1.green.viscontrast_DiffNorm_maxV1DFF;
%extract 100 pseudo trials (all trials are technically pseudo 0% contrast because no stimulus was presented)
for i=1:size(tmp,1)
    currData=cell2mat(tmp(i,:));
    currData1=cell2mat(tmp1(i,:));
    controlDataBlue{i}=currData(:,1:100); 
    controlDataGreen{i}=currData1(:,1:100); 
end 
 
%combine control 0% contrast data and visual contrast data 
ColorATrials=Comb.blue.viscontrast_NonNorm_LeftV1_dffIntp;
ColorATrials=cat(2,controlDataBlue',ColorATrials); %add the 0% pseudo trial data from spontaneous sessions 
ColorBTrials=Comb.green.viscontrast_DiffNorm_maxV1DFF;
ColorBTrials=cat(2,controlDataGreen',ColorBTrials); %add the 0% pseudo trial data from spontaneous sessions 

%get CRFs for high grabs and low grabs trials, grabs high/low level determined by median of the grabs distribution 
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftV1'; 
ColorB='green'; ColorBResponseType='DiffF'; ColorBRegion='V1'; methodDesc='median';
[h,output,output_full]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorARegion,ColorBTrials,ColorB,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames);
xticklabels(contrastLabels); 
%saveas(h,fullfile(figuresFolder,strcat('PreStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'AnimalsMeth2')));

%normalize by subractivng out respone to 0% contrast 
diffMat_H=output.high-output.high(1,:); 
diffMat_L=output.low-output.low(1,:); 
mean_H=mean(diffMat_H,2); 
mean_L=mean(diffMat_L,2); 
semMat_H=std(diffMat_H,0,2)./size(output.high,2);
semMat_L=std(diffMat_L,0,2)./size(output.high,2);
%figure;errorbar(log10(uniqContrasts),mean_H,semMat_H);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('Normalized(Subtracted)by0%contrasts-DividedbyMedian'); 
%hold on; errorbar(log10(uniqContrasts),mean_L,semMat_L);

%get positive area under the curve for high and low trials 
tmp1=diffMat_H;
tmp1(tmp1<0)=0; 
area_H=trapz(tmp1); 

tmp1=diffMat_L;
tmp1(tmp1<0)=0; 
area_L=trapz(tmp1);

diffAUC=mean(area_H-area_L); 
[h,p]=ttest(area_H,area_L);
[ptstat,pdiff]=permutePairedTestV2(area_H',area_L')

%%AUC cruve output permuation p =0.035, ttest p=0.04,diffAUC =0.0065 



%% analyze threshold data session by session 
uniqContrasts=[2 5 10 20 50 100]; %0.1 here is 0%, so that taking log wouldn't reuslt in inf value
contrastLabels=[2 5 10 20 50 100];% contrast labels for plotting  
currData=cell(12,6); j=1;
for an=1:length(DataS.green)
blueDataV1(j:j+1,:)=DataS.blue{1,an}.viscontrast_NonNorm_LeftV1_dffIntp; 
greenDataV1(j:j+1,:)=DataS.green{1,an}.viscontrast_DiffNorm_maxV1DFF;
j=j+2; 
end

ColorATrials=blueDataV1; ColorBTrials=greenDataV1; 
[h,output,output_full]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorARegion,ColorBTrials,ColorB,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames);
xticklabels(contrastLabels); 

%% iteraitely get slope and linear change points on non bootstrapped averaged CRF per animal (without inerpolating) on non-bootstrapped data
diffMat_H=output.high; 
diffMat_L=output.low; 
uniqContrasts=[2 5 10 20 50 100]; 
contrastLabels=[2 5 10 20 50 100]; 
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
    subplot(6,2,i);plot(xfit,currData);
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
    subplot(6,2,i);plot(xfit,currData);
    hold on; plot(xfit,finalfit_L,'k'); xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));    
end 






for parcellIdx=1:52
%extract control data where pseudo trials are created using the visual stim timing and contrast info from the corresponding visual session 
%tmp=Comb1.blue.viscontrast_NonNorm_maxV1DFF;
tmp=cellfun(@(x) nanmean(x(:,:,parcellIdx),3), Comb1.blue.viscontrast_NonNorm_parcellsDFF,'UniformOutput',false); 
%tmp1=Comb1.green.viscontrast_DiffNorm_maxV1DFF;
tmp1=cellfun(@(x) nanmean(x(:,:,parcellIdx),3), Comb1.green.viscontrast_ZNorm_parcellsDFF,'UniformOutput',false); 
%extract 100 pseudo trials (all trials are technically pseudo 0% contrast because no stimulus was presented)
for i=1:size(tmp,1)
    currData=cell2mat(tmp(i,:));
    currData1=cell2mat(tmp1(i,:));
    controlDataBlue{i}=currData(:,1:100); 
    controlDataGreen{i}=currData1(:,1:100); 
end 
 
%combine control 0% contrast data and visual contrast data 
%ColorATrials=Comb.blue.viscontrast_NonNorm_maxV1DFF;
ColorATrials=cellfun(@(x) nanmean(x(:,:,parcellIdx),3), Comb.blue.viscontrast_NonNorm_parcellsDFF,'UniformOutput',false); 
ColorATrials=cat(2,controlDataBlue',ColorATrials); %add the 0% pseudo trial data from spontaneous sessions 
ColorBTrials=cellfun(@(x) nanmean(x(:,:,parcellIdx),3), Comb.green.viscontrast_ZNorm_parcellsDFF,'UniformOutput',false); 
%ColorBTrials=Comb.green.viscontrast_DiffNorm_maxV1DFF;
ColorBTrials=cat(2,controlDataGreen',ColorBTrials); %add the 0% pseudo trial data from spontaneous sessions 

%get CRFs for high grabs and low grabs trials, grabs high/low level determined by median of the grabs distribution 
ColorA='blue'; ColorAResponseType='DFF'; ColorARegion='LeftV1'; 
ColorB='green'; ColorBResponseType='DiffF'; ColorBRegion='V1'; methodDesc='median';
[h,output,output_full]=bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorARegion,ColorBTrials,ColorB,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames);
xticklabels(contrastLabels); 
%saveas(h,fullfile(figuresFolder,strcat('PreStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'AnimalsMeth2')));

%normalize by subractivng out respone to 0% contrast 
diffMat_H=output.high-output.high(1,:); 
diffMat_L=output.low-output.low(1,:); 
mean_H=mean(diffMat_H,2); 
mean_L=mean(diffMat_L,2); 
semMat_H=std(diffMat_H,0,2)./size(output.high,2);
semMat_L=std(diffMat_L,0,2)./size(output.high,2);
%figure;errorbar(log10(uniqContrasts),mean_H,semMat_H);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('Normalized(Subtracted)by0%contrasts-DividedbyMedian'); 
hold on; errorbar(log10(uniqContrasts),mean_L,semMat_L);


%figure;plot(log10(uniqContrasts),diffMat_H);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('HighGRABsTrials'); 

%figure;plot(log10(uniqContrasts),diffMat_L);xticks(log10(uniqContrasts));xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('DiffF'); title('LowGRABsTrials'); 

%get positive area under the curve for high and low trials 
tmp1=diffMat_H;
tmp1(tmp1<0)=0; 
area_H=trapz(tmp1); 

tmp1=diffMat_L;
tmp1(tmp1<0)=0; 
area_L=trapz(tmp1);

diffAUC(parcellIdx)=nanmean(area_H-area_L);
if ~isnan(diffAUC(parcellIdx))
[ho(parcellIdx),p(parcellIdx)]=ttest(area_H,area_L);

currParcell=parcells.indicators(:,:,parcellIdx);
currParcell(currParcell>0)=diffAUC(parcellIdx); 
finalParcell(:,:,parcellIdx)=currParcell; 
else
ho(parcellIdx)=NaN;
p(parcellIdx)=NaN;
currParcell=parcells.indicators(:,:,parcellIdx);
currParcell(currParcell>0)=0; 
finalParcell(:,:,parcellIdx)=currParcell; 
end 
clear area_H area_L tmp1 


end 
parcellDraw=sum(finalParcell,3); 
figure;imagesc(parcellDraw);caxis([0 1.5]);colormap('jet')

%get slope and linear change points 
ho1=figure;plot(log10(uniqContrasts),diffMat_H);title('High-GRABs-data');xticks(log10(uniqContrasts)); xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('RCaMP-DiffF');
ho2=figure;plot(log10(uniqContrasts),diffMat_L);title('Low-GRABs-data');xticks(log10(uniqContrasts)); xticklabels(num2cell(contrastLabels));xlabel('Contrast(%)'); ylabel('RCaMP-DiffF');


%determine the relationship between GRABs and RCaMP on a pixel by pixl
%basis
zThresh=0.5; 
currData=cell(12,6); j=1;
for an=1:length(DataS.green)
blueData(j:j+1,:)=DataS.blue{1,an}.viscontrast_NonNorm_pixelsDFF;
blueDataV1(j:j+1,:)=DataS.blue{1,an}.viscontrast_NonNorm_LeftV1_dffIntp; 
greenData(j:j+1,:)=DataS.green{1,an}.viscontrast_DiffNorm_pixelsDFF;
greenDataZNorm(j:j+1,:)=DataS.green{1,an}.viscontrast_ZNorm_pixelsDFF;
j=j+2; 
end 

%find pixels that are active in V1 
uniqContrasts=[2 5 10 20 50 100]; 
for contrasts=1:length(uniqContrasts)
   for sess=1:size(greenDataZNorm,1)
      currData= (greenDataZNorm{sess,contrasts});
      currData1{sess,contrasts}=squeeze(nanmean(currData(postStimFrames,:,:),1)); 
   end 
    
end 

%find high low trials for each session based on grabs actvity in the entire
%visual area 
method=1
QuartileProbs=[0.25,0.5,0.75];
ColorATrials=blueDataV1; ColorBTrials=currData1; 
for k=1:size(ColorATrials,1) % for each mouse
allStimColorA=[];
%get a distribution of ColorA (as mean response in the window [preStimFrame postStimFrame]) for all trials (all contrasts) within each mouse 
for i=1:length(uniqContrasts)
       combinedColorA=cell2mat(ColorATrials(k,i)');
       allStimColorA=cat(2,allStimColorA,(nanmean(combinedColorA([preStimFrames,postStimFrames],:),1)));
end 

y = quantile(allStimColorA,QuartileProbs); 
LowerC = y(1); MidC=y(2); UpperC = y(3);

%loop through each contrast
for i=1:length(uniqContrasts) 
       %extract trial indices for high, low, mid-range(low/high) ColorA trials 
       Contrastidx=uniqContrasts(i);
       combinedColorA_an=cell2mat(ColorATrials(k,i)');
      
       meanStimColorA=(nanmean(combinedColorA_an([preStimFrames,postStimFrames],:),1)); 
       if method==1
           HighIdx=find(meanStimColorA>=MidC);%uppper half
           LowIdx=find(meanStimColorA<MidC);%lower half
       elseif method==2
           HighIdx=find(meanStimColorA>=UpperC);
           LowIdx=find(meanStimColorA<=LowerC);
           MidUIdx=find(meanStimColorA>=MidC & meanStimColorA<UpperC);
           MidLIdx=find(meanStimColorA<MidC & meanStimColorA>LowerC);
       end
       
       combinedColorB_an=cell2mat(ColorBTrials(k,i)');
      
       High_an1_ColorBVis{k,i}=nanmean(combinedColorB_an(HighIdx,:),1);
       Low_an1_ColorBVis{k,i}=nanmean(combinedColorB_an(LowIdx,:),1); 
       High_pixelsActive{k,i}=find(High_an1_ColorBVis{k,i}>zThresh); %find pixels with z-score greater than 1
       HighnumPixelsActive(k,i)=numel(High_pixelsActive{k,i}); 
       Low_pixelsActive{k,i}=find(Low_an1_ColorBVis{k,i}>zThresh); %find pixels with z-score greater than 1
       LownumPixelsActive(k,i)=numel((Low_pixelsActive{k,i})); 
end 
end 
%average data across sessions fore ach mouse 
j=1; 
for r=1:6
    Highnum(r,:)=mean(HighnumPixelsActive(j:j+1,:),1); 
    Lownum(r,:)=mean(LownumPixelsActive(j:j+1,:),1); 
    j=j+2; 
end 

% do summary and auc stats across animals (mean across sessions)
 meanHighNum=mean(Highnum); 
 semHighNum=std(Highnum)./sqrt(6); 
 meanLowNum=mean(Lownum); 
 semLowNum=std(Lownum)./sqrt(6); 
 figure;errorbar(log10(uniqContrasts),meanHighNum,semHighNum); hold on; errorbar(log10(uniqContrasts),meanLowNum,semLowNum); 
 xticks(log10(uniqContrasts)); xticklabels(uniqContrasts); ylabel('NumActivePixels'); title(strcat(num2str(zThresh),'ZThresh','animalAve')); 
 
%get positive area under the curve for high and low trials 
area_H=trapz(Highnum(:,1:6)'); 
area_L=trapz(Lownum(:,1:6)');

diffAUC=nanmean(area_H-area_L);
[h,p]=ttest(area_H',area_L')
[ptstat,pdiff]=permutePairedTestV2(area_H',area_L')
for i=1:6 
 [h,po(i)]=ttest((Highnum(:,i)),(Lownum(:,i)));
 [po1(i),h]=signrank((Highnum(:,i)),Lownum(:,i));
ptstat(i)=permutePairedTestV2(Highnum(:,i),Lownum(:,i)) ;
end 
po 
po1
ptstat

% do summary and auc stats across sessions (mean across sessions)
 meanHighNum=mean(HighnumPixelsActive); 
 semHighNum=std(HighnumPixelsActive)./sqrt(12); 
 meanLowNum=mean(LownumPixelsActive); 
 semLowNum=std(LownumPixelsActive)./sqrt(12); 
 figure;errorbar(log10(uniqContrasts),meanHighNum,semHighNum); hold on; errorbar(log10(uniqContrasts),meanLowNum,semLowNum); 
 xticks(log10(uniqContrasts)); xticklabels(uniqContrasts); ylabel('NumActivePixels'); title(strcat(num2str(zThresh),'ZThresh','allSessionsAve'));
 
%get positive area under the curve for high and low trials 
area_H=trapz(HighnumPixelsActive(:,1:6)'); 
area_L=trapz(LownumPixelsActive(:,1:6)');

diffAUC=nanmean(area_H-area_L);
[h,p]=ttest(area_H',area_L')
[ptstat,pdiff]=permutePairedTestV2(area_H',area_L')

for i=1:6 
 [h,poo(i)]=ttest(HighnumPixelsActive(:,i),LownumPixelsActive(:,i)) ;
 [pop1(i),h]=signrank(HighnumPixelsActive(:,i),LownumPixelsActive(:,i)) ;
ptstat(i)=permutePairedTestV2(HighnumPixelsActive(:,i),LownumPixelsActive(:,i)) ;
end 
poo
pop1
ptstat
 %draw maps for an example session 
 image=zeros(256*256,1); 
 h1=figure;suptitle('High'); h2=figure;suptitle('Low'); h3=figure;suptitle('High'); h4=figure; suptitle('Low'); 
for k=1:size(High_an1_ColorBVis,2) 
    contrast=uniqContrasts(k); 
   %currData_H(:,k)=nanmean(cell2mat(High_an1_ColorBVis(:,k))); 
   %currData_L(:,k)=nanmean(cell2mat(Low_an1_ColorBVis(:,k))); 
   
   currData_H(:,k)=cell2mat(High_an1_ColorBVis(1,k)); 
   currData_L(:,k)=cell2mat(Low_an1_ColorBVis(1,k));
    
   currImage_H=image;
   currImage_L=image; 
   cmap = [ 1 1 1 ; parula(500) ];
   currImage_H(allVisPixels)=currData_H(:,k); 
   set(0,'CurrentFigure',h1);subplot(3,2,k); imagesc(reshape(currImage_H,256,256)); title(strcat(num2str(contrast),'%'));colormap(cmap); caxis([0 1]); box off; axis off; 
   %overlay parcell boundaries
   E=parcells.indicators(:,:,2);
   [B,~] = bwboundaries(E);hold on;
   for t = 1:length(B)
       boundary = B{t};
       plot(boundary(:,2), boundary(:,1),'b', 'LineWidth', 0.1)
   end
   E=parcells.indicators(:,:,32);
   [B,~] = bwboundaries(E);hold on;
   for t= 1:length(B)
       boundary = B{t};
       plot(boundary(:,2), boundary(:,1),'b', 'LineWidth', 0.1)
   end
   hold off;box off; axis off; 
        
   currImage_L(allVisPixels)=currData_L(:,k); 
   set(0,'CurrentFigure',h2);subplot(3,2,k);imagesc(reshape(currImage_L,256,256));title(strcat(num2str(contrast),'%')); colormap(cmap);caxis([0 1]);box off; axis off; 
   %overlay parcell boundaries
   E=parcells.indicators(:,:,2);
   [B,~] = bwboundaries(E);hold on;
   for t = 1:length(B)
       boundary = B{t};
       plot(boundary(:,2), boundary(:,1),'b', 'LineWidth', 0.1)
   end
   E=parcells.indicators(:,:,32);
   [B,~] = bwboundaries(E);hold on;
   for t= 1:length(B)
       boundary = B{t};
       plot(boundary(:,2), boundary(:,1),'b', 'LineWidth', 0.1)
   end
   hold off;
   
   % example session 
 highPixels=allVisPixels(High_pixelsActive{1,k}); 
 currImage_H=image; 
 currImage_H(highPixels)=1000; 
 set(0,'CurrentFigure',h3);subplot(3,2,k); imagesc(reshape(currImage_H,256,256)); colormap(cmap);title(strcat(num2str(contrast),'%')); colormap(cmap); caxis([0 1])
 box off; axis off; 
  
 lowPixels=allVisPixels(Low_pixelsActive{1,k}); 
 currImage_L=image; 
 currImage_L(lowPixels)=1000; 
 set(0,'CurrentFigure',h4);subplot(3,2,k); imagesc(reshape(currImage_L,256,256)); colormap(cmap);title(strcat(num2str(contrast),'%')); colormap(cmap); caxis([0 1]) 
 box off; axis off 
end 
 
 
   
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
       combinedBlue=cell2mat(Comb.blue.viscontrast_NonNorm_LeftVis_dffIntp(:,Contrastidx)');
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
        
       combinedGreen=cell2mat(Comb.green.viscontrast_DiffNorm_maxV1DFF(:,Contrastidx)'); 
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
       combinedBlue=cell2mat(Comb.blue.viscontrast_NonNorm_LeftVis_dffIntp(:,Contrastidx)');
       preStimBlue=(nanmean(combinedBlue(preStimFrames,:),1)); 
       postStimBlue=(nanmean(combinedBlue(postStimFrames,:),1)); 
        
       combinedGreen=cell2mat(Comb.green.viscontrast_NonNorm_maxV1DFF(:,Contrastidx)'); 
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
runSpeed=Comb.blue.visStim_RunSpeed; 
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
AllTrials_ColorA=Comb.blue.viscontrast_NonNorm_LeftVis_dffIntp;
AllTrials_ColorB=Comb.green.viscontrast_DiffNorm_maxV1DFF;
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
visTrials_Green=Comb.green.viscontrast_ZNorm_maxV1DFF;
visTrials_Blue=Comb.blue.viscontrast_ZNorm_maxV1DFF;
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
visTrials_Green=Comb.green.viscontrast_ZNorm_maxV1DFF;
visTrials_Blue=Comb.blue.viscontrast_ZNorm_maxV1DFF;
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
