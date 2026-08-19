clear all;
addpath(genpath('Z:\GRABS_Data\Code\meso_processing-master'));
outputFolder='Z:/GRABS_Data/Analyzed_SVDMethodPatch14/';
global figuresFolder;
figuresFolder=fullfile(outputFolder,'Figures\EventNoiseCorrelations\DualMice\TrialMean-Window1s-DiffNormExtendedTrialsNormalized-6to-4minSitDuration15sminRunDuration5s');
if ~exist(figuresFolder),mkdir(figuresFolder); end

MiceAnalyze=[{'DualMice\grabAM10\imaging with 575 excitation'},{'DualMice\grabAM09\imaging with 575 excitation'},{'DualMice\grabAM08\imaging with 575 excitation'},{'DualMice\grabAM07\imaging with 575 excitation'},{'DualMice\grabAM06\imaging with 575 excitation'},{'DualMice\grabAM05\imaging with 575 excitation'}];
%MiceAnalyze=[{'DualMice\grabAM09\imaging with 575 excitation'},{'DualMice\grabAM08\imaging with 575 excitation'},{'GRABSOnly\SL209'},{'GRABSOnly\SL231'},{'GRABSOnly\SL232'}];%grabs only seession pre drug /postdrug
%MiceAnalyze=[{'grabAM09\imaging with 575 excitation'},{'grabAM08\imaging with 575 excitation'}];%dual grabs/rcamp sessions pre drug/post drug
%MiceAnalyze=[{'GFP\SL224_egfp'},{'GFP\SL225_egfp'},{'GFP\EGFPcontrol'}]; % gfp control sessions
%MiceAnalyze=[{'mCherry\SL223_mcherry'},{'mCherry\grabAM11_mcherry'}]; % mcherry control sessions
%MiceAnalyze=[{'eStim\SL229_estim\'},{'eStim\SL233_estim'},{'eStim\SL234_estim'}]; % estim sessions in blue only
%MiceAnalyze=[{'eStim\SL229_estim\ExtraRightFrontal'},{'eStim\SL233_estim'},{'eStim\SL234_estim'}]; %% estim sessions in blue only (only animals/sessionw ehre right frontal is imageable)
Condition='NoDrug'; %'NoDrug','PreDrug','PostDrug'ol'}]; % whethere it's a drug or drug free session

%% user-selected input parameters
params.fsspike2=5000;
params.fsimaging=10;
params.signalsExtraction.sigs = 'RCaMP_AC';% 'blueuv' or 'RCaMP_AC'
%analysis window for events
params.preEventWin=10;
params.postEventWin=5;
params.puffbaselineWin=[-6 -4]; %use this period to calculate baseline during within trial normalization
params.locbaselineWin=[-6 -4]; %use this period to calculate baseline during within trial normalization

params.noiseCorrWindow=1; %window length for calculating noise correlations
params.meanmax='mean'; %option to use mean or max as data point for each trial
params.subtractZMean=0; %subtrack trial average before doing correlations
params.subtractBaseCorr=0; %subtract out baseline correaltions in the trial
params.minSitDuration=15;%minimum sit period before locomotion onset
params.minRunDuration=5;%minimum run duration for locomotin trials 
params.ITITime=20; %dead time after events

%% get a subset of parcells idx for the left hemisphere, ignore other parcell indices
load('parcells_updated121519.mat'); parcells=parcells_new;
%Idx.visual=[2:2:8];%remove very small visual parcells
Idx.visuallarge=2:2:16; %include all visual parcells, including the small ones when combinging to make one large visual parcell
Idx.PosteriorParietal=32;
Idx.RSL_AgL=[18,20];
Idx.Somat=34:2:48;
Idx.FrontalMotor=50:2:52;
Idx.auditory=[28,30];
CombinedParcellIdx=[Idx.visuallarge,Idx.RSL_AgL,Idx.auditory,Idx.PosteriorParietal,Idx.Somat,Idx.FrontalMotor ];
row=size(parcells.indicators,1); col=size(parcells.indicators,2);
pixelSizeParcell=sum(reshape(parcells.indicators(:,:,CombinedParcellIdx),row*col,length(CombinedParcellIdx)),1); %get the size of each parcell
totalBrainPixels=sum(pixelSizeParcell);
pixelpropSizeParcell=pixelSizeParcell/totalBrainPixels;
global parcellnames; parcellnames=parcells.names(CombinedParcellIdx);
numAnimals=length(MiceAnalyze);
V1Idx=1; S1bIdx=14; M2Idx=23;
%% get parcell Idx for the left hemisphere

%% for each mouse, load spont and airpuff folders,excluding drug condition
for r=1:numAnimals %for each animal
    mainDir1 =fullfile(outputFolder,MiceAnalyze{r});
    folders=dir(mainDir1);
    dirFlags = [folders.isdir] & ~strcmp({folders.name},'.') & ~strcmp({folders.name},'..');
    DirFolders= folders(dirFlags);
    
    noDrugFlag=~contains({DirFolders.name},'postDrug','IgnoreCase',true)&~contains({DirFolders.name},'Extra','IgnoreCase',true)& ~contains({DirFolders.name},'vis','IgnoreCase',true) ;
    preDrugFlag=contains({DirFolders.name},'preDrug','IgnoreCase',true)&~contains({DirFolders.name},'Extra','IgnoreCase',true)& ~contains({DirFolders.name},'vis','IgnoreCase',true) ;
    postDrugFlag=contains({DirFolders.name},'postDrug','IgnoreCase',true)&~contains({DirFolders.name},'Extra','IgnoreCase',true)& ~contains({DirFolders.name},'vis','IgnoreCase',true) ;
    switch Condition
        case 'NoDrug'
            DirFolders=DirFolders(noDrugFlag);
        case 'PreDrug'
            DirFolders=DirFolders(preDrugFlag);
        case 'PostDrug'
            DirFolders=DirFolders(postDrugFlag);
    end
    
    if isempty(DirFolders),continue, end
    %for each subfolder
    j=0;j1=0;j2=0;
    for f =1: length(DirFolders)
        
        currfolder=fullfile(mainDir1, DirFolders(f).name);
        %load imaging time series
        load(fullfile(currfolder,'final_dFoF_parcels.mat'),'dFoF_parcells');
        
        % load spike2 and pupil/face data
        load(fullfile(currfolder,'smrx_signals.mat'),'channels_data','timestamps','timing')
        
        
        %% get locomotion on/off times taht are of a specific duration and occur after  a certain period of quiescence
        wheelOn=timing.allwheelon(:)'; wheelOff=timing.allwheeloff(:)';       
        idx=(wheelOn>timing.mesostart(1)+params.minSitDuration); 
        wheelOn_t1=wheelOn(idx); 
        wheelOff_t1=wheelOff(idx); 
        idx1=find((wheelOff_t1-wheelOn_t1)>=params.minRunDuration);
        newWheelOnTimes=wheelOn_t1(2:end);
        newWheelOffTimes=wheelOff_t1(1:end-1);
        idx2=(find((newWheelOnTimes-newWheelOffTimes)>=params.minSitDuration))+1;
        idx3=intersect(idx1,idx2);
        
        wheelOn_int=wheelOn_t1(1,idx3);
        wheelOff_int=wheelOff_t1(1,idx3);
        
        %find wheel on times when airpuff/stim  is not given
        allEvts=[timing.stimstart; timing.allairpuffstart];
        if ~isempty(allEvts)
            allEvts=sort(allEvts,'ascend');
            index=cell(1,length(allEvts)); 
            for i=1:length(allEvts)
                if i==1 && length(allEvts)==1
                    index{i}=[(find(wheelOn_int<(allEvts(i)-params.minRunDuration))), (find(wheelOn_int>(allEvts(i)+params.ITITime)))];
                elseif i==1
                    index{i}=[(find(wheelOn_int<(allEvts(i)-params.minRunDuration))), (find(wheelOn_int>(allEvts(i)+params.ITITime) & wheelOn_int<(allEvts(i+1)-params.minRunDuration)))];
                elseif i>1 && i<length(allEvts)
                    index{i}=find(wheelOn_int>(allEvts(i)+params.ITITime) & wheelOn_int<(allEvts(i+1)-params.minRunDuration));
                elseif i==length(allEvts)
                    index{i}=find(wheelOn_int>allEvts(i)+params.ITITime);
                end
            end
            Indices=cell2mat(index);
            wheelOn_final=wheelOn_int(Indices);
            wheelOff_final=wheelOff_int(Indices);
        else
            wheelOn_final=wheelOn_int;
            wheelOff_final=wheelOff_int;
        end
        timing.wheelOn=wheelOn_final(:); timing.wheelOff=wheelOff_final(:); %locomotion onset and offset times in seconds
        timestamps.wheelOn=timing.wheelOn(timing.wheelOn>(timestamps.timaging(1)+ params.minSitDuration) & timing.wheelOn<(timestamps.timaging(end)-params.minRunDuration));%remove events if they occur outside imaging period
        timestamps.wheelOff=timing.wheelOff(timing.wheelOn>(timestamps.timaging(1)+ params.minSitDuration) & timing.wheelOn<(timestamps.timaging(end)-params.minRunDuration));%remove events if they occur outside imaging period
        
        %% get airpuff times taht are within imaging time period
        timestamps.airpuff=timing.airpuffstart(timing.airpuffstart>(timestamps.timaging(1)+ params.preEventWin) & timing.airpuffstart<(timestamps.timaging(end)-params.postEventWin));%remove events if they occur outside imaging period
        %% extract imaging data and airpuff/lcomotion trials
        names=fieldnames(dFoF_parcells); 
        for i=1:length(names)
            Trial.(names{i})=[]; %clear any exisiting fields 
            if ~isempty(timestamps.airpuff)
                eventTS=timestamps.airpuff(:)';
                [Trial.(names{i}).airpuff.NonNorm.parcellsDFF,Trial.(names{i}).airpuff.parcellstimeStamps]= TrialTimeArrangeDff(dFoF_parcells.(names{i}),timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);%do parcells only
                %normalize by baseline before event
                firstTimeStamp=Trial.(names{i}).airpuff.parcellstimeStamps(1,1);
                BaselineIdx=Trial.(names{i}).airpuff.parcellstimeStamps(:,1)>=(params.puffbaselineWin(1)) & Trial.(names{i}).airpuff.parcellstimeStamps(:,1)<(params.puffbaselineWin(2));
                Baseline_Parcells=Trial.(names{i}).airpuff.NonNorm.parcellsDFF(BaselineIdx,:,:);
                MeanBaseline_P=nanmean(Baseline_Parcells,1); %normalize with each trialmean
                StdBaseline_P=nanstd(Baseline_Parcells,0,1);%sample standard deviation
                Trial.(names{i}).airpuff.DiffNorm.parcellsDFF=(Trial.(names{i}).airpuff.NonNorm.parcellsDFF-MeanBaseline_P);
                Trial.(names{i}).airpuff.ZNorm.parcellsDFF=(Trial.(names{i}).airpuff.NonNorm.parcellsDFF-MeanBaseline_P)./StdBaseline_P;
            end
            
            if ~isempty(timestamps.wheelOn)
                eventTS=timestamps.wheelOn(:)';
                [Trial.(names{i}).wheelOn.NonNorm.parcellsDFF,Trial.(names{i}).wheelOn.parcellstimeStamps]= TrialTimeArrangeDff(dFoF_parcells.(names{i}),timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);%do parcells only
                %normalize by baseline before event
                firstTimeStamp=Trial.(names{i}).wheelOn.parcellstimeStamps(1,1);
                BaselineIdx=Trial.(names{i}).wheelOn.parcellstimeStamps(:,1)>=params.locbaselineWin(1) & Trial.(names{i}).wheelOn.parcellstimeStamps(:,1)<(params.locbaselineWin(2));
                Baseline_Parcells=Trial.(names{i}).wheelOn.NonNorm.parcellsDFF(BaselineIdx,:,:);
                MeanBaseline_P=nanmean(Baseline_Parcells,1); %normalize with each trialmean
                StdBaseline_P=nanstd(Baseline_Parcells,0,1);%sample standard deviation
                Trial.(names{i}).wheelOn.DiffNorm.parcellsDFF=(Trial.(names{i}).wheelOn.NonNorm.parcellsDFF-MeanBaseline_P)
                Trial.(names{i}).wheelOn.ZNorm.parcellsDFF=(Trial.(names{i}).wheelOn.NonNorm.parcellsDFF-MeanBaseline_P)./StdBaseline_P;
            end
            
        end
        
        if isfield(Trial.blue,'wheelOn')
            currDataWheel_Blue=Trial.blue.wheelOn.ZNorm.parcellsDFF;
            currData_blueP=currDataWheel_Blue(:,:,CombinedParcellIdx);%only pick parcells on the left side
            if params.subtractZMean, currData_blueP=currData_blueP-nanmean(currData_blueP,2);end;
            currDataWheel_UV=Trial.uv.wheelOn.ZNorm.parcellsDFF;
            currData_uvP=currDataWheel_UV(:,:,CombinedParcellIdx);
            if params.subtractZMean, currData_uvP=currData_uvP-nanmean(currData_uvP,2);end;
            if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                currDataWheel_Green=Trial.green.wheelOn.ZNorm.parcellsDFF;
                currData_greenP=currDataWheel_Green(:,:,CombinedParcellIdx);%only pick parcells on the left side
                if params.subtractZMean, currData_greenP=currData_greenP-nanmean(currData_greenP,2);end;
            end
            locTrialNum=size(currDataWheel_Blue,2);
            randLocIdx=1:locTrialNum;
        end
        
        if isfield(Trial.blue,'airpuff')
            currDataAirpuff_Blue=Trial.blue.airpuff.ZNorm.parcellsDFF;
            currDataAirpuff_blueP=currDataAirpuff_Blue(:,:,CombinedParcellIdx);
            if params.subtractZMean, currDataAirpuff_blueP=currDataAirpuff_blueP-nanmean(currDataAirpuff_blueP,2);end;
            currDataAirpuff_UV=Trial.uv.airpuff.ZNorm.parcellsDFF;
            currDataAirpuff_uvP=currDataAirpuff_UV(:,:,CombinedParcellIdx);%only pick parcells on the left side
            if params.subtractZMean, currDataAirpuff_uvP=currDataAirpuff_uvP-nanmean(currDataAirpuff_uvP,2);end;
            if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                currDataAirpuff_Green=Trial.green.airpuff.ZNorm.parcellsDFF;
                currDataAirpuff_greenP=currDataAirpuff_Green(:,:,CombinedParcellIdx);%only pick parcells on the left side
                if params.subtractZMean, currDataAirpuff_greenP=currDataAirpuff_greenP-nanmean(currDataAirpuff_greenP,2);end;
            end
            airpuffTrialNum=size(currDataAirpuff_Blue,2);
            randPuffIdx=1:airpuffTrialNum;
        end
        
        %extract locomotion data in increments of some time interval and do correlations within each interval
        if isfield(Trial.blue,'wheelOn')%if wheelOn data exist
            if locTrialNum > 1 %only run if there are more than one trials
                j=1;
                for frames=0:params.noiseCorrWindow:(params.preEventWin+params.postEventWin-params.noiseCorrWindow)
                    runFrames=((frames*params.fsimaging)+1):((frames+params.noiseCorrWindow)*params.fsimaging);
                    runData.Blue{r,f,j}=nan(locTrialNum,length(parcellnames)); runData.UV{r,f,j}=nan(locTrialNum,length(parcellnames));
                    if strcmp(params.meanmax,'mean')
                        runData.Blue{r,f,j}=squeeze(nanmean(currData_blueP(runFrames,randLocIdx,:),1));
                        runData.UV{r,f,j}=squeeze(nanmean(currData_uvP(runFrames,randLocIdx,:),1));
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            runData.Green{r,f,j}=nan(locTrialNum,length(parcellnames));
                            runData.Green{r,f,j}=squeeze(nanmean(currData_greenP(runFrames,randLocIdx,:),1));
                        end
                    elseif strcmp(params.meanmax,'max')
                        runData.Blue{r,f,j}=squeeze(nanmax(currData_blueP(runFrames,randLocIdx,:),[],1));
                        runData.UV{r,f,j}=squeeze(nanmax(currData_uvP(runFrames,randLocIdx,:),[],1));
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            runData.Green{r,f,j}=nan(locTrialNum,length(parcellnames));
                            runData.Green{r,f,j}=squeeze(nanmax(currData_greenP(runFrames,randLocIdx,:),[],1));
                        end
                    end
                    %run a shuffle control by shuffling the trial order separately for each parcell and each color
                    randIdx=zeros(numel(parcellnames),locTrialNum);
                    for z=1: numel(parcellnames)
                        randIdx(z,:)=randperm(locTrialNum);
                    end
                    runData.Blue_shuffled{r,f,j}=(runData.Blue{r,f,j}(randIdx))';
                    for z=1: numel(parcellnames)
                        randIdx(z,:)=randperm(locTrialNum);
                    end
                    runData.UV_shuffled{r,f,j}=(runData.UV{r,f,j}(randIdx))';
                    if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                        for z=1: numel(parcellnames)
                            randIdx(z,:)=randperm(locTrialNum);
                        end
                        runData.Green_shuffled{r,f,j}=(runData.Green{r,f,j}(randIdx))';
                    end
                    if locTrialNum > 6 %only run corelations if there are more than six trials
                        %do trial by trial correlations
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            [Run.CorrMatrix]=corrMatrixColorCombination(runData.Blue{r,f,j},runData.UV{r,f,j},runData.Green{r,f,j});
                            FullCorr.Blue{r,f}(:,:,j)=Run.CorrMatrix.BB;
                            FullCorr.Green{r,f}(:,:,j)=Run.CorrMatrix.GG;
                            FullCorr.BlueGreen{r,f}(:,:,j)=Run.CorrMatrix.BG;
                            FullCorr.diagBlueGreen{r,f}(:,:,j)=diag(FullCorr.BlueGreen{r,f}(:,:,j)); %extract the diagonal elements only of the correlation matrix
                            
                            [Run.CorrMatrix_shuffled]=corrMatrixColorCombination(runData.Blue_shuffled{r,f,j},runData.UV_shuffled{r,f,j},runData.Green_shuffled{r,f,j});
                            FullCorr.Blue_shuffled{r,f}(:,:,j)=Run.CorrMatrix_shuffled.BB;
                            FullCorr.Green_shuffled{r,f}(:,:,j)=Run.CorrMatrix_shuffled.GG;
                            FullCorr.BlueGreen_shuffled{r,f}(:,:,j)=Run.CorrMatrix_shuffled.BG;
                            FullCorr.diagBlueGreen_shuffled{r,f}(:,:,j)=diag(FullCorr.BlueGreen_shuffled{r,f}(:,:,j)); %extract the diagonal elements only of the correlation matrix
                        else
                            [Run.CorrMatrix]=corrMatrixColorCombination(runData.Blue{r,f,j},runData.UV{r,f,j});
                            FullCorr.Blue{r,f}(:,:,j)=Run.CorrMatrix.BB;
                            
                            [Run.CorrMatrix_shuffled]=corrMatrixColorCombination(runData.Blue_shuffled{r,f,j},runData.UV_shuffled{r,f,j},runData.Green_shuffled{r,f,j});
                            FullCorr.Blue_shuffled{r,f}(:,:,j)=Run.CorrMatrix_shuffled.BB;
                        end
                    end
                    j=j+1;
                end
            end
        end
        
        %% extract airpuff data in increments of some time interval and do correlations within each interval
        if isfield(Trial.blue,'airpuff') %if airpuff data exist
            if airpuffTrialNum >1 %only run if there are more than one trials
                j=1;
                for frames=0:params.noiseCorrWindow:(params.preEventWin+params.postEventWin-params.noiseCorrWindow)
                    airpuffPostFrames=((frames*params.fsimaging)+1):((frames+params.noiseCorrWindow)*params.fsimaging);
                    airpuff.Blue{r,f,j}=nan(airpuffTrialNum,length(parcellnames)); airpuffData.UV{r,f,j}=nan(airpuffTrialNum,length(parcellnames));
                    if strcmp(params.meanmax,'mean')
                        postPuffData.Blue{r,f,j}=squeeze(nanmean(currDataAirpuff_blueP(airpuffPostFrames,randPuffIdx,:),1));
                        postPuffData.UV{r,f,j}=squeeze(nanmean(currDataAirpuff_uvP(airpuffPostFrames,randPuffIdx,:),1));
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            airpuffData.green{r,f,j}=nan(airpuffTrialNum,length(parcellnames));
                            postPuffData.Green{r,f,j}=squeeze(nanmean(currDataAirpuff_greenP(airpuffPostFrames,randPuffIdx,:),1));
                        end
                    elseif strcmp(params.meanmax,'max')
                        postPuffData.Blue{r,f,j}=squeeze(nanmax(currDataAirpuff_blueP(airpuffPostFrames,randPuffIdx,:),[],1));
                        postPuffData.UV{r,f,j}=squeeze(nanmax(currDataAirpuff_uvP(airpuffPostFrames,randPuffIdx,:),[],1));
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            airpuffData.green{r,f,j}=nan(airpuffTrialNum,length(parcellnames));
                            postPuffData.Green{r,f,j}=squeeze(nanmax(currDataAirpuff_greenP(airpuffPostFrames,randPuffIdx,:),[],1));
                        end
                    end
                    %run a shuffle control by shuffling the trial order separately for each parcell and each color
                    randIdx=zeros(numel(parcellnames),airpuffTrialNum);
                    for z=1: numel(parcellnames)
                        randIdx(z,:)=randperm(airpuffTrialNum);
                    end
                    postPuffData.Blue_shuffled{r,f,j}=(postPuffData.Blue{r,f,j}(randIdx))';
                    for z=1: numel(parcellnames)
                        randIdx(z,:)=randperm(airpuffTrialNum);
                    end
                    postPuffData.UV_shuffled{r,f,j}=(postPuffData.UV{r,f,j}(randIdx))';
                    if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                        for z=1: numel(parcellnames)
                            randIdx(z,:)=randperm(airpuffTrialNum);
                        end
                        postPuffData.Green_shuffled{r,f,j}=(postPuffData.Green{r,f,j}(randIdx))';
                    end
                    if airpuffTrialNum > 6 %only run corelations if there are more than six trials
                        %do trial by trial correlations
                        if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                            [PostAirPuff.CorrMatrix]=corrMatrixColorCombination(postPuffData.Blue{r,f,j},postPuffData.UV{r,f,j},postPuffData.Green{r,f,j});
                            FullCorrAirpuff.Blue{r,f}(:,:,j)=PostAirPuff.CorrMatrix.BB;
                            FullCorrAirpuff.Green{r,f}(:,:,j)=PostAirPuff.CorrMatrix.GG;
                            FullCorrAirpuff.BlueGreen{r,f}(:,:,j)=PostAirPuff.CorrMatrix.BG;
                            FullCorrAirpuff.diagBlueGreen{r,f}(:,:,j)=diag(FullCorrAirpuff.BlueGreen{r,f}(:,:,j)); %extract the diagonal elements only of the correlation matrix
                            
                            [PostAirPuff.CorrMatrix_shuffled]=corrMatrixColorCombination(postPuffData.Blue_shuffled{r,f,j},postPuffData.UV_shuffled{r,f,j},postPuffData.Green_shuffled{r,f,j});
                            FullCorrAirpuff.Blue_shuffled{r,f}(:,:,j)=PostAirPuff.CorrMatrix_shuffled.BB;
                            FullCorrAirpuff.Green_shuffled{r,f}(:,:,j)=PostAirPuff.CorrMatrix_shuffled.GG;
                            FullCorrAirpuff.BlueGreen_shuffled{r,f}(:,:,j)=PostAirPuff.CorrMatrix_shuffled.BG;
                            FullCorrAirpuff.diagBlueGreen_shuffled{r,f}(:,:,j)=diag(FullCorrAirpuff.BlueGreen_shuffled{r,f}(:,:,j)); %extract the diagonal elements only of the correlation matrix
                        else
                            [PostAirPuff.CorrMatrix]=corrMatrixColorCombination(postPuffData.Blue{r,f,j},postPuffData.UV{r,f,j});
                            FullCorrAirpuff.Blue{r,f}(:,:,j)=PostAirPuff.CorrMatrix.BB;
                            
                            [PostAirPuff.CorrMatrix_shuffled]=corrMatrixColorCombination(postPuffData.Blue_shuffled{r,f,j},postPuffData.UV_shuffled{r,f,j},postPuffData.Green_shuffled{r,f,j});
                            FullCorrAirpuff.Blue_shuffled{r,f}(:,:,j)=PostAirPuff.CorrMatrix_shuffled.BB;
                        end
                    end
                    j=j+1;
                end
            end
        end
    end
    %% combine data across sessions in an animal
    if exist('FullCorrAirpuff') && size(FullCorrAirpuff.Blue,1)==r %if airpuff trials exist for this animal
        %% method 1: convert correlation to z-score via Fisher's transform and average across sessions in an animal
        pufffieldnames=fieldnames(FullCorrAirpuff);
        for n=1:length(pufffieldnames)
            X=FullCorrAirpuff.(pufffieldnames{n})(r,:); Y = cat(4,X{:});
            FullCorrAirpuff_ZScoreAnimalAve.(pufffieldnames{n}){r}=mean(atanh(Y),4);
            if params.subtractBaseCorr
                FullCorrAirpuff_ZScoreAnimalAve.(pufffieldnames{n}){r}=FullCorrAirpuff_ZScoreAnimalAve.(pufffieldnames{n}){r}-FullCorrAirpuff_ZScoreAnimalAve.(pufffieldnames{n}){r}(:,:,1); %subtract out the baseline correlation in the first frame  end
            end
        end
        %% method 2: pool trials across all session and do correlation
        for frames=1:size(postPuffData.Blue,3)
            pufffieldnames=fieldnames(postPuffData);
            for n=1:length(pufffieldnames)
                X=squeeze(postPuffData.(pufffieldnames{n})(r,:,frames));
                postPuffDataPooled.(pufffieldnames{n}){r,frames}= cell2mat(X');
            end
            airpuffTrialNum=size(postPuffDataPooled.Blue{r,frames},1);
            if airpuffTrialNum > 6 %only run corelations if there are more than six trials
                %do trial by trial correlations
                if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                    [PostAirPuffPooled.CorrMatrix]=corrMatrixColorCombination(postPuffDataPooled.Blue{r,frames},postPuffDataPooled.UV{r,frames},postPuffDataPooled.Green{r,frames});
                    FullCorrAirpuffPooledZScore.Blue{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix.BB);
                    FullCorrAirpuffPooledZScore.Green{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix.GG);
                    FullCorrAirpuffPooledZScore.BlueGreen{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix.BG);
                    FullCorrAirpuffPooledZScore.diagBlueGreen{r}(:,:,frames)=diag(FullCorrAirpuffPooledZScore.BlueGreen{r}(:,:,frames)); %extract the diagonal elements only of the correlation matrix
                    
                    [PostAirPuffPooled.CorrMatrix_shuffled]=corrMatrixColorCombination(postPuffDataPooled.Blue_shuffled{r,frames},postPuffDataPooled.UV_shuffled{r,frames},postPuffDataPooled.Green_shuffled{r,frames});
                    FullCorrAirpuffPooledZScore.Blue_shuffled{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix_shuffled.BB);
                    FullCorrAirpuffPooledZScore.Green_shuffled{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix_shuffled.GG);
                    FullCorrAirpuffPooledZScore.BlueGreen_shuffled{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix_shuffled.BG);
                    FullCorrAirpuffPooledZScore.diagBlueGreen_shuffled{r}(:,:,frames)=diag(FullCorrAirpuffPooledZScore.BlueGreen_shuffled{r}(:,:,frames)); %extract the diagonal elements only of the correlation matrix
                    
                else
                    [PostAirPuffPooled.CorrMatrix]=corrMatrixColorCombination(postPuffDataPooled.Blue{r,frames},postPuffDataPooled.UV{r,frames},postPuffDataPooled.Green{r,frames});
                    FullCorrAirpuffPooledZScore.Blue{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix.BB);
                    [PostAirPuffPooled.CorrMatrix_shuffled]=corrMatrixColorCombination(postPuffDataPooled.Blue_shuffled{r,frames},postPuffDataPooled.UV_shuffled{r,frames},postPuffDataPooled.Green_shuffled{r,frames});
                    FullCorrAirpuffPooledZScore.Blue_shuffled{r}(:,:,frames)=atanh(PostAirPuffPooled.CorrMatrix_shuffled.BB);
                end
            end
        end
        pufffieldnames=fieldnames(FullCorrAirpuffPooledZScore);
        for n=1:length(pufffieldnames)
            if params.subtractBaseCorr
                FullCorrAirpuffPooledZScore.(pufffieldnames{n}){r}=FullCorrAirpuffPooledZScore.(pufffieldnames{n}){r}-FullCorrAirpuffPooledZScore.(pufffieldnames{n}){r}(:,:,1); %subtract out the baseline correlation in the first frame  end
            end
        end
        
    end
    %%
    if exist('FullCorr') && size(FullCorr.Blue,1)==r %if wheel on trials exist for this animal
        %% method 1: average correlation values across animals after doing fisher's z transformation
        locfieldnames=fieldnames(FullCorr);
        for n=1:length(locfieldnames)
            X=FullCorr.(locfieldnames{n})(r,:); Y = cat(4,X{:});
            FullCorr_ZScoreAnimalAve.(locfieldnames{n}){r}=mean(atanh(Y),4);
            
            if params.subtractBaseCorr
                FullCorr_ZScoreAnimalAve.(pufffieldnames{n}){r}=FullCorr_ZScoreAnimalAve.(pufffieldnames{n}){r}-FullCorr_ZScoreAnimalAve.(pufffieldnames{n}){r}(:,:,1); %subtract out the baseline correlation in the first frame  end
            end
        end
        %% method 2: pool trials across all session and do correlation
        for frames=1:size(runData.Blue,3)
            locfieldnames=fieldnames(runData);
            for n=1:length(locfieldnames)
                X=squeeze(runData.(locfieldnames{n})(r,:,frames));
                runDataPooled.(locfieldnames{n}){r,frames}= cell2mat(X');
            end
            locTrialNum=size(runDataPooled.Blue{r,frames},1);
            if locTrialNum > 6 %only run corelations if there are more than six trials
                %do trial by trial correlations
                if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
                    [RunPooled.CorrMatrix]=corrMatrixColorCombination(runDataPooled.Blue{r,frames},runDataPooled.UV{r,frames},runDataPooled.Green{r,frames});
                    FullCorrPooledZScore.Blue{r}(:,:,frames)=atanh(RunPooled.CorrMatrix.BB);
                    FullCorrPooledZScore.Green{r}(:,:,frames)=atanh(RunPooled.CorrMatrix.GG);
                    FullCorrPooledZScore.BlueGreen{r}(:,:,frames)=atanh(RunPooled.CorrMatrix.BG);
                    FullCorrPooledZScore.diagBlueGreen{r}(:,:,frames)=diag(FullCorrPooledZScore.BlueGreen{r}(:,:,frames)); %extract the diagonal elements only of the correlation matrix
                    
                    [RunPooled.CorrMatrix_shuffled]=corrMatrixColorCombination(runDataPooled.Blue_shuffled{r,frames},runDataPooled.UV_shuffled{r,frames},runDataPooled.Green_shuffled{r,frames});
                    FullCorrPooledZScore.Blue_shuffled{r}(:,:,frames)=atanh(RunPooled.CorrMatrix_shuffled.BB);
                    FullCorrPooledZScore.Green_shuffled{r}(:,:,frames)=atanh(RunPooled.CorrMatrix_shuffled.GG);
                    FullCorrPooledZScore.BlueGreen_shuffled{r}(:,:,frames)=atanh(RunPooled.CorrMatrix_shuffled.BG);
                    FullCorrPooledZScore.diagBlueGreen_shuffled{r}(:,:,frames)=diag(FullCorrPooledZScore.BlueGreen_shuffled{r}(:,:,frames)); %extract the diagonal elements only of the correlation matrix
                    
                else
                    [RunPooled.CorrMatrix]=corrMatrixColorCombination(runDataPooled.Blue{r,frames},runDataPooled.UV{r,frames},runDataPooled.Green{r,frames});
                    FullCorrPooledZScore.Blue{r}(:,:,frames)=atanh(RunPooled.CorrMatrix.BB);
                    [RunPooled.CorrMatrix_shuffled]=corrMatrixColorCombination(runDataPooled.Blue_shuffled{r,frames},runDataPooled.UV_shuffled{r,frames},runDataPooled.Green_shuffled{r,frames});
                    FullCorrPooledZScore.Blue_shuffled{r}(:,:,frames)=atanh(RunPooled.CorrMatrix_shuffled.BB);
                end
            end
        end
        locfieldnames=fieldnames(FullCorrPooledZScore);
        for n=1:length(locfieldnames)
            if params.subtractBaseCorr
                FullCorrPooledZScore.(pufffieldnames{n}){r}=FullCorrPooledZScore.(pufffieldnames{n}){r}-FullCorrPooledZScore.(pufffieldnames{n}){r}(:,:,1); %subtract out the baseline correlation in the first frame  end
            end
        end
    end
    
end

%% summarize across animals
%for airpuff
frameStimOnset_puff=(params.preEventWin/params.noiseCorrWindow)+1;
frameStimOnset_loc=(params.preEventWin/params.noiseCorrWindow)+3;
%for airpuff
tstamps=(-params.preEventWin:params.noiseCorrWindow:(params.postEventWin-params.noiseCorrWindow))';
[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset_puff,'Airpuff',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrAirpuff_ZScoreAnimalAve.Blue,FullCorrAirpuff_ZScoreAnimalAve.Green, FullCorrAirpuff_ZScoreAnimalAve.BlueGreen,FullCorrAirpuff_ZScoreAnimalAve.diagBlueGreen)%airpuff data for correlation of each session separatelty
[h1,h2,h3,h4,h5,h6,h7]=  combineNoiseCorrAnimals(frameStimOnset_puff,'Airpuff-Shuffled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrAirpuff_ZScoreAnimalAve.Blue_shuffled,FullCorrAirpuff_ZScoreAnimalAve.Green_shuffled, FullCorrAirpuff_ZScoreAnimalAve.BlueGreen_shuffled,FullCorrAirpuff_ZScoreAnimalAve.diagBlueGreen_shuffled);%airpuff data for correlation of each session separatelty (shuffled)
[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset_puff,'Airpuff-Pooled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrAirpuffPooledZScore.Blue,FullCorrAirpuffPooledZScore.Green, FullCorrAirpuffPooledZScore.BlueGreen,FullCorrAirpuffPooledZScore.diagBlueGreen);%airpuff data pooled across sessions before correlation
[h1,h2,h3,h4,h5,h6,h7]=  combineNoiseCorrAnimals(frameStimOnset_puff,'Airpuff-Pooled-Shuffled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrAirpuffPooledZScore.Blue_shuffled,FullCorrAirpuffPooledZScore.Green_shuffled, FullCorrAirpuffPooledZScore.BlueGreen_shuffled,FullCorrAirpuffPooledZScore.diagBlueGreen_shuffled); %airpuff data pooled across sessions before correlation (shuffled)

%for locomotion
tstamps=(-params.preEventWin:params.noiseCorrWindow:(params.postEventWin-params.noiseCorrWindow))';
[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset_loc,'Locomotion',tstamps,V1Idx,S1bIdx,M2Idx,FullCorr_ZScoreAnimalAve.Blue,FullCorr_ZScoreAnimalAve.Green, FullCorr_ZScoreAnimalAve.BlueGreen,FullCorr_ZScoreAnimalAve.diagBlueGreen)%airpuff data for correlation of each session separatelty
[h1,h2,h3,h4,h5,h6,h7]=  combineNoiseCorrAnimals(frameStimOnset_loc,'Locomotion-Shuffled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorr_ZScoreAnimalAve.Blue_shuffled,FullCorr_ZScoreAnimalAve.Green_shuffled, FullCorr_ZScoreAnimalAve.BlueGreen_shuffled,FullCorr_ZScoreAnimalAve.diagBlueGreen_shuffled);%airpuff data for correlation of each session separatelty (shuffled)
[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset_loc,'Locomotion-Pooled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrPooledZScore.Blue,FullCorrPooledZScore.Green, FullCorrPooledZScore.BlueGreen,FullCorrPooledZScore.diagBlueGreen);%airpuff data pooled across sessions before correlation
[h1,h2,h3,h4,h5,h6,h7]=  combineNoiseCorrAnimals(frameStimOnset_loc,'Locomotion-Pooled-Shuffled',tstamps,V1Idx,S1bIdx,M2Idx,FullCorrPooledZScore.Blue_shuffled,FullCorrPooledZScore.Green_shuffled, FullCorrPooledZScore.BlueGreen_shuffled,FullCorrPooledZScore.diagBlueGreen_shuffled); %airpuff data pooled across sessions before correlation (shuffled)


%% fumctions
function[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset,eventName,tstamps,V1Idx,S1bIdx,M2Idx,corrMatrix_Blue,corrMatrix_Green, corrMatrix_BlueGreen,corrMatrix_diagBlueGreen)
global parcellnames figuresFolder
CombinedAnimals=cat(4,corrMatrix_Blue{:});
meananimals=squeeze(mean(CombinedAnimals,4));
stdanimals=squeeze(std(CombinedAnimals,0,4));
semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
[h1]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'single',tstamps); title(strcat(eventName,'-Blue'));
h2=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]); xticks(1:length(parcellnames)); xticklabels(parcellnames);xtickangle(90);
yticks(1:length(parcellnames)); yticklabels(parcellnames);title(strcat(eventName,'-Blue'));
saveas(h1,fullfile(figuresFolder,strcat(eventName,'-Blue-timeTrace')));
saveas(h2,fullfile(figuresFolder,strcat(eventName,'-Blue-Matrix')));

if nargin>7
    CombinedAnimals=cat(4,corrMatrix_Green{:});
    meananimals=squeeze(mean(CombinedAnimals,4));
    stdanimals=squeeze(std(CombinedAnimals,0,4));
    semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
    [h3]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'single',tstamps); title(strcat(eventName,'-Green'));
    h4=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]);xticks(1:length(parcellnames));xticklabels(parcellnames);xtickangle(90);
    yticks(1:length(parcellnames)); yticklabels(parcellnames); title(strcat(eventName,'-Green'));
    saveas(h3,fullfile(figuresFolder,strcat(eventName,'-Green-timeTrace')));
    saveas(h4,fullfile(figuresFolder,strcat(eventName,'-Green-Matrix')));
    
    CombinedAnimals=cat(4,corrMatrix_BlueGreen{:});
    meananimals=squeeze(mean(CombinedAnimals,4));
    stdanimals=squeeze(std(CombinedAnimals,0,4));
    semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
    [h5]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'dual',tstamps); title(strcat(eventName,'-BlueGreen'));
    h6=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]);xticks(1:length(parcellnames));xticklabels(parcellnames);xtickangle(90);
    yticks(1:length(parcellnames)); yticklabels(parcellnames); title(strcat(eventName,'-BlueGreen'));
    saveas(h5,fullfile(figuresFolder,strcat(eventName,'-BlueGreen-timeTrace')));
    saveas(h6,fullfile(figuresFolder,strcat(eventName,'-BlueGreen-Matrix')));
    
    CombinedAnimals=cat(4,corrMatrix_diagBlueGreen{:});
    meananimals=squeeze(mean(CombinedAnimals,4));
    stdanimals=squeeze(std(CombinedAnimals,0,4));
    semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
    h7=figure;bar(ifisherz(meananimals(:,frameStimOnset))); hold on;
    er= errorbar(ifisherz(meananimals(:,frameStimOnset)),ifisherz(semanimals(:,frameStimOnset)));xticks(1:length(parcellnames)); xticklabels(parcellnames);xtickangle(90);er.LineStyle = 'none';
    title(strcat(eventName,'-BlueGreen'));
    saveas(h7,fullfile(figuresFolder,strcat(eventName,'-BlueGreen-WithinParcell')));
end
end

function [h1]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,color,tstamps)
h1=figure;
if strcmp(color,'single')
    mean_V1S1=squeeze((meananimals(V1Idx,S1bIdx,:))); sem_V1S1=squeeze((semanimals(V1Idx,S1bIdx,:))); uppersem_V1S1=ifisherz(mean_V1S1+sem_V1S1); lowersem_V1S1=ifisherz(mean_V1S1-sem_V1S1);
    mean_S1M2=squeeze((meananimals(M2Idx,S1bIdx,:))); sem_S1M2=squeeze((semanimals(M2Idx,S1bIdx,:))); uppersem_S1M2=ifisherz(mean_S1M2+sem_S1M2); lowersem_S1M2=ifisherz(mean_S1M2-sem_S1M2);
    mean_V1M2=squeeze((meananimals(V1Idx,M2Idx,:))); sem_V1M2=squeeze((semanimals(V1Idx,M2Idx,:))); uppersem_V1M2=ifisherz(mean_V1M2+sem_V1M2); lowersem_V1M2=ifisherz(mean_V1M2-sem_V1M2);
    plot(tstamps,ifisherz(mean_V1S1),'k');box off; hold on;
    xfill=([tstamps;flipud(tstamps)]);
    yfill=([lowersem_V1S1;flipud(uppersem_V1S1)]);
    xa1=fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_S1M2),'k');box off; hold on;
    yfill=([lowersem_S1M2;flipud(uppersem_S1M2)]);
    xa2=fill(xfill,yfill,'b','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_V1M2),'k');box off; hold on;
    yfill=([lowersem_V1M2;flipud(uppersem_V1M2)]);
    xa3=fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5); hold on;
    legend([xa1,xa2,xa3],[{'V1S1'},{'S1M2'},{'V1M2'}]);
    ylabel(' r');xlabel('Time (s)');box off;
elseif strcmp(color,'dual')
    mean_V1=squeeze((meananimals(V1Idx,V1Idx,:))); sem_V1=squeeze((semanimals(V1Idx,V1Idx,:))); uppersem_V1=ifisherz(mean_V1+sem_V1); lowersem_V1=ifisherz(mean_V1-sem_V1);
    mean_S1=squeeze((meananimals(S1bIdx,S1bIdx,:))); sem_S1=squeeze((semanimals(S1bIdx,S1bIdx,:))); uppersem_S1=ifisherz(mean_S1+sem_S1); lowersem_S1=ifisherz(mean_S1-sem_S1);
    mean_M2=squeeze((meananimals(M2Idx,M2Idx,:))); sem_M2=squeeze((semanimals(M2Idx,M2Idx,:))); uppersem_M2=ifisherz(mean_M2+sem_M2); lowersem_M2=ifisherz(mean_M2-sem_M2);
    plot(tstamps,ifisherz(mean_V1),'k');box off; hold on;
    xfill=([tstamps;flipud(tstamps)]);
    yfill=([lowersem_V1;flipud(uppersem_V1)]);
    xa1=fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_S1),'k');box off; hold on;
    yfill=([lowersem_S1;flipud(uppersem_S1)]);
    xa2=fill(xfill,yfill,'b','EdgeColor','None','facealpha',.5); hold on;
    plot(tstamps,ifisherz(mean_M2),'k');box off; hold on;
    yfill=([lowersem_M2;flipud(uppersem_M2)]);
    xa3=fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5); hold on;
    legend([xa1,xa2,xa3],[{'V1'},{'S1'},{'M2'}]);
    ylabel(' r');xlabel('Time (s)');box off;
end
end




