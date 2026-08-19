function [Comb]= combineData_vis(color,OverallDir,figuresFolder,MiceAnalyze,params)
%% This function combines data across sessions for each mouse and pools acroos mice
%parcell indices
Idx.Left_Vis_idx=2:2:16; %idx in parcells for left visual areas
Idx.Right_Vis_idx=1:2:15;%right visual areas
Idx.Left_Somat_idx=34:2:48; %idx in parcells for left somatosensory areas
Idx.Right_Somat_idx=33:2:47;%right somatosensory areas
Idx.Left_Frontal_idx=50:2:52; %idx in parcells left for frontal/motor areas (excluded prelimbic and cingulate because they are too small and along the midline)
Idx.Right_Frontal_idx=49:2:51;%left frontal/motor areas
Idx.LV1=2;  Idx.LS1=34; Idx.LM2=52; Idx.RV1=1; Idx.RS1=33; Idx.RM2=51;

%loop through each mouse
for z=1:length(MiceAnalyze)
    mainDir =fullfile(OverallDir,MiceAnalyze{z});
    folders=dir(mainDir);
    dirFlags = [folders.isdir] & strcmp({folders.name},'vis')& ~strcmp({folders.name},'.') & ~strcmp({folders.name},'..');
    DirFolders= folders(dirFlags);
    if isempty(DirFolders),continue, end
    % go through each folder and load all the trials. mat and subsequent data
    for i =1: length(DirFolders)
        currfolder=fullfile(mainDir, DirFolders(i).name);
        outputfolder=fullfile(figuresFolder,MiceAnalyze{z},DirFolders(i).name);
        %load all data
        load(fullfile(currfolder,'final_dFoF.mat'),'dFoF');
        load(fullfile(currfolder,'final_dFoF_parcels.mat'),'dFoF_parcels');
        load(fullfile(outputPath, 'smrx_signals.mat'), 'timing', 'channels_data','timestamps','uniqContrasts','contrast_Idx');
        if strcmp(color,'green')
            %get dff from area in left primary visual cortex wtih maximal activation during 100% contrast presentation
            load('parcells_updated121519.mat'); parcells=parcells_new;
            V1parcell=parcells.indicators (:,:,Idx.LV1); %mask for left visual cortex
            V1parcellIdx=find(V1parcell==1);
            visActivity_time=(dFoF.green(V1parcellIdx, :));
            %take a mean across trials and find peak activity in time specified by visAnalyze in the averaged trace
            eventTS=timestamps.contrasts{1,100}; eventTS=eventTS(:)';
            [trial_dff,~]= TrialTimeArrangeDff(visActivity_time,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);
            meanBaseline=(nanmean(trial_dff(1:params.fsimaging*preEventWin,:,:),1));
            stdBaseline=(nanstd(trial_dff(1:params.fsimaging*preEventWin,:,:),0,1));
            ZScore=(trial_dff-meanBaseline)./stdBaseline;
            visAnalyzeFrames=((params.visAnalyze(1)+params.preEventWin)*params.fsimaging+1):(params.visAnalyze(2)+params.preEventWin)*params.fsimaging;
            meanActivity=squeeze(mean(ZScore,2));
            visActivity=mean(meanActivity(visAnalyzeFrames,:),1);
            
            [Ms,Sortidx] = sort(visActivity,'descend');% Sort asending along time dimension
            sortedParcellIdx=V1parcellIdx(Sortidx);
            maxVisSortedIdx=sortedParcellIdx(1:ceil(length(Ms)*params.maxPixels));%top max% (for e.g. 0.2%) of the pixels)
            maxVisSortedIdx=sort(maxVisSortedIdx);
            
            %make brain color map with overlay of thresholded pixels and parcell boundary
            [brain_trial_dff,~]= TrialTimeArrangeDff(dFoF.green,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);
            tmp=nanmean(brain_trial_dff(visAnalyzeFrames,:,:),2);
            meanBrainMap=squeeze(nanmean(tmp,1));
            reshapedMap=reshape(meanBrainMap,R,C);
            h1=figure;subplot(2,1,1);imagesc(reshapedMap);caxis([-0.005 0.007]); colorbar;
            meanBrainMap(maxVisSortedIdx)=-1000; top20ImageV=reshape(meanBrainMap,R,C);
            subplot(2,1,2);cmap = [ 1 1 1 ; parula(200) ];imagesc(top20ImageV);colormap(cmap);caxis([-0.005 0.007]);  hold on;
            %overlay parcell boundaries
            E=parcells.indicators(:,:,Idx.LV1);
            [B,~] = bwboundaries(E);hold on;
            for k = 1:length(B)
                boundary = B{k};
                plot(boundary(:,2), boundary(:,1),'b', 'LineWidth', 0.1)
            end
            hold off;
            saveas(h1,fullfile(outputfolder,strcat('top',num2str(params.maxPixels*100)),'%Pixels','visStim'));
            save(fullfile(outputfolder, strcat(num2str(params.maxPixels*100)),'%Pixels','maxVisualTrace.mat'),'maxVisSortedIdx');
        else
            load (fullfile(outputfolder, strcat(num2str(params.maxPixels*100)),'%Pixels','maxVisualTrace.mat'),'maxVisSortedIdx');
        end
        
        %% extract trial event delimited activity around visual contrasts
        if ~exist('uniqContrasts','var'),uniqContrasts=[2,5,10,20,50,100]; end
        %get face and pupil data
        files=dir(currfolder);
        fileflags=contains({files.name},'proc');
        files=files(fileflags);
        if ~isempty(files), load(fullfile(currfolder, files.name),'proc');end
        pupilCamTimes=(timing.pupilcamstart+timing.pupilcamend)./2;
        
        %% do visual stim
        disp('Processing Visual Stim data');
        eventTS=timestamps.visStim(:)';
        [Trials.visStim.NonNorm.parcellsDFF,Trials.visStim.parcellstimeStamps]= TrialTimeArrangeDff(dFoF_parcels,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);%do parcells only
        Trials.visStim.NonNorm.parcellsDFF=fillmissing(Trials.visStim.NonNorm.parcellsDFF,'linear',1,'EndValues','nearest');% fill nan values 
         
        maxvisActivity_time=dFoF.green(maxVisSortedIdx,:);       %get dff for area in V1 with maximal activity
        [Trials.visStim.NonNorm.maxV1DFFAll,Trials.visStim.NonNorm.maxV1DFFtimeStamps]= TrialTimeArrangeDff(maxvisActivity_time,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);
        Trials.visStim.NonNorm.maxV1DFFAll=fillmissing(Trials.visStim.NonNorm.maxV1DFFAll,'linear',1,'EndValues','nearest');% fill nan values 
        Trials.visStim.NonNorm.maxV1DFF=squeeze(nanmean(Trials.visStim.NonNorm.maxV1DFFAll,3)); %take an average across all pixels in the maximal activiyt area
        
        baselineFrames=(((params.baselineWin(1)+params.preEventWin)*params.fsimaging)+1):((params.baselineWin(2)+params.preEventWin)*params.fsimaging); %baseline frames for normalization
        for con=1:length(uniqContrasts)
            Contrast=uniqContrasts(con);
            idx=contrast_Idx{Contrast};
            DataS.viscontrast_NonNorm_maxV1DFF{i,con}=Trials.visStim.NonNorm.maxV1DFF(:,idx);
            DataS.viscontrast_NonNorm_parcellsDFF{i,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,:);
            DataS.viscontrast_NonNorm_LeftV1_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.LV1);
            DataS.viscontrast_NonNorm_RightV1_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.RV1);
            DataS.viscontrast_NonNorm_LeftS1b_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.LS1);
            DataS.viscontrast_NonNorm_RightS1b_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.RS1);
            DataS.viscontrast_NonNorm_LeftM2_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.LM2);
            DataS.viscontrast_NonNorm_RightM2_dffIntp{i,con}=Trials.NonNorm.parcellsDFF(:,idx,Idx.RM2);
            
            %do normalization either as Z-score or as difference from baseline
            %calculate response ither as difference from baseline or as Z-score of baseline
            baseMean=nanmean(DataS.viscontrast_NonNorm_maxV1DFF{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_maxV1DFF{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_maxV1DFF{i,con}= DataS.viscontrast_NonNorm_maxV1DFF{i,con}-baseMean;
            DataS.viscontrast_ZNorm_maxV1DFF{i,con}= (DataS.viscontrast_NonNorm_maxV1DFF{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_parcellsDFF{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_parcellsDFF{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_parcellsDFF{i,con}= DataS.viscontrast_NonNorm_parcellsDFF{i,con}-baseMean;
            DataS.viscontrast_ZNorm_parcellsDFF{i,con}= (DataS.viscontrast_NonNorm_parcellsDFF{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftV1_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftV1_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftV1_dffIntp{i,con}= DataS.viscontrast_NonNorm_LeftV1_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftV1_dffIntp{i,con}= (DataS.viscontrast_NonNorm_LeftV1_dffIntp{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightV1_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightV1_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightV1_dffIntp{i,con}= DataS.viscontrast_NonNorm_RightV1_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_RightV1_dffIntp{i,con}= (DataS.viscontrast_NonNorm_RightV1_dffIntp{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftS1b_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftS1b_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftS1b_dffIntp{i,con}= DataS.viscontrast_NonNorm_LeftS1b_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftS1b_dffIntp{i,con}= (DataS.viscontrast_NonNorm_LeftS1b_dffIntp{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightS1b_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightS1b_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightS1b_dffIntp{i,con}= DataS.viscontrast_NonNorm_RightS1b_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_RightS1b_dffIntp{i,con}= (DataS.viscontrast_NonNorm_RightS1b_dffIntp{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftM2_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftM2_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftM2_dffIntp{i,con}= DataS.viscontrast_NonNorm_LeftM2_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftM2_dffIntp{i,con}= (DataS.viscontrast_NonNorm_LeftM2_dffIntp{i,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightM2_dffIntp{i,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightM2_dffIntp{i,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightM2_dffIntp{i,con}= DataS.viscontrast_NonNorm_RightM2_dffIntp{i,con}-baseMean;
            DataS.viscontrast_ZNorm_RightM2_dffIntp{i,con}= (DataS.viscontrast_NonNorm_RightM2_dffIntp{i,con}-baseMean)./baseStd;
            
        end
        
        % extract behavioral variables
        %get run speed
        disp('Processing spike2 data');
        if isfield(channels_data,'wheelSpeed')
            RunSpeed=channels_data.wheelSpeed;
            spike2Time=1/params.fsspike2:1/params.fsspike2:(length(RunSpeed)/params.fsspike2);
            DataS.visStim_RunSpeed{i}=nan((params.preEventWin+params.postEventWin)*params.fsspike2,size(Trials.visStim.parcellstimeStamps,2));
            
            for run=1:size(Trials.visStim.parcellstimeStamps,2)
                tmp=RunSpeed(find(spike2Time>=(eventTS(run)-params.preEventWin) & spike2Time<=(eventTS(run)+params.postEventWin)));
                DataS.visStim_RunSpeed{i}(:,run)=tmp(1:size(DataS.visStim_RunSpeed{i},1));
            end
        end
        
        %extract eeg for each trial
        if isfield(channels_data,'EEG')
            EEG=channels_data.EEG;
            DataS.visStim_EEG{i}=nan((params.preEventWin+params.postEventWin)*params.fsspike2,size(Trials.visStim.parcellstimeStamps,2));
            spike2Time=1/params.fsspike2:1/params.fsspike2:(length(EEG)/params.fsspike2);
            
            for ee=1:size(Trials.visStim.parcellstimeStamps,2)
                tmp=EEG(find(spike2Time>=(eventTS(ee)-params.preEventWin) & spike2Time<=(eventTS(ee)+params.postEventWin)));
                DataS.visStim_EEG{i}(:,ee)=tmp(1:size(DataS.visStim_EEG{i},1));
            end
        end
        
        %extract pupil and face data for each trial
        disp('Processing Pupil and face data');
        if exist('proc','var') 
            %get normalized pupil/face output if it exists
            if isfield(proc,'output')
                [DataS.visStim_pupilNorm{i},~]= TrialTimeArrangeDff(proc.output.pupilNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
                [DataS.visStim_facePC1CorrNorm{i},~]= TrialTimeArrangeDff(proc.output.facePC1CorrNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
                [DataS.visStim_whiskerPC1CorrNorm{i},~]= TrialTimeArrangeDff(proc.output.whiskerPC1CorrNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
            end
        end
        
        for con=1:length(uniqContrasts)
            Contrast=uniqContrasts(con);
            idx=contrast_Idx{Contrast};
            if isfield(DataS,'visStim_RunSpeed'),DataS.viscontrast_RunSpeed{i,con}=DataS.visStim_runSpeed{i}(:,idx); end 
            if isfield(DataS,'visStim_EEG'),DataS.viscontrast_EEG{i,con}=DataS.visStim_EEG{i}(:,idx); end 
            if isfield(DataS,'visStim_pupilNorm'),DataS.viscontrast_pupilNorm{i,con}=DataS.visStim_pupilNorm{i}(:,idx);end 
            if isfield(DataS,'visStim_facePC1CorrNorm'),DataS.viscontrast_facePC1CorrNorm{i,con}=DataS.visStim_facePC1CorrNorm{i}(:,idx);end
            if isfield(DataS,'visStim_whiskerPC1CorrNorm'),DataS.viscontrast_whiskerPC1CorrNorm{i,con}=DataS.visStim_whiskerPC1CorrNorm{i}(:,idx);end
        end
        
    end
    
    %% concatenate data across sessions within each mouse
    % loop throught contrasts and concatenate across sessions within the contrast 
        for r=1:size(DataS.viscontrast_ZNorm_maxV1DFF,2)
            Comb.viscontrast_ZNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_ZNorm_maxV1DFF(:,r)');
            Comb.viscontrast_ZNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_ZNorm_parcellsDFF(:,r)');
            Comb.viscontrast_ZNorm_LeftV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_LeftS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_LeftM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightM2_dffIntp(:,r)');
            
            Comb.viscontrast_NonNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_NonNorm_maxV1DFF(:,r)');
            Comb.viscontrast_NonNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_NonNorm_parcellsDFF(:,r)');
            Comb.viscontrast_NonNorm_LeftV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_LeftS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_LeftM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightM2_dffIntp(:,r)');
            
            Comb.viscontrast_DiffNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_DiffNorm_maxV1DFF(:,r)');
            Comb.viscontrast_DiffNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_DiffNorm_parcellsDFF(:,r)');
            Comb.viscontrast_DiffNorm_LeftV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightV1_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_LeftS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightS1b_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_LeftM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightM2_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightM2_dffIntp(:,r)');
            
            if isfield(DataS,'viscontrast_RunSpeed'),Comb.viscontrast_RunSpeed{z,r}=cell2mat(DataS.viscontrast_RunSpeed(:,r)'); end 
            if isfield(DataS,'visconstrast_EEG'),Comb.viscontrast_EEG{z,r}=cell2mat(DataS.viscontrast_EEG(:,r)'); end 
            if isfield(DataS,'viscontrast_pupilNorm'),Comb.viscontrast_pupilNorm{z,r}=cell2mat(DataS.viscontrast_pupilNorm(:,r)'); end 
            if isfield(DataS,'viscontrast_facePC1CorrNorm'),Comb.viscontrast_facePC1CorrNorm{z,r}=cell2mat(DataS.viscontrast_facePC1CorrNorm(:,r)'); end 
            if isfield(DataS,'viscontrast_whiskerPC1CorrNorm'),Comb.viscontrast_whiskerPC1CorrNorm{z,r}=cell2mat(DataS.viscontrast_whikserPC1CorrNorm(:,r)'); end    
        end    
            %concatenate data across all trials and contrasts for behavior 
            if isfield(DataS,'visStim_RunSpeed'),Comb.visStim_RunSpeed{z}=cell2mat(DataS.visStim_RunSpeed);end 
            if isfield(DataS,'visStim_EEG'), Comb.visStim_EEG{z}=cell2mat(DataS.visStim_EEG);end
            if isfield(DataS,'visStim_pupilNorm'), Comb.visStim_pupilNorm{z}=cell2mat(DataS.visStim_pupilNorm);end
            if isfield(DataS,'visStim_facePC1CorrNorm'), Comb.visStim_facePC1CorrNorm{z}=cell2mat(DataS.visStim_facePC1CorrNorm);end
            if isfield(DataS,'visStim_whiskerPC1CorrNorm'), Comb.visStim_whiskerPC1CorrNorm{z}=cell2mat(DataS.visStim_whiskerPC1CorrNorm);end
 
    
end
end

