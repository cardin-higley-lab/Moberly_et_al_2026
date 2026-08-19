  function [DataS] = extractSessionData(sessNum,DataS,color,params,control,outputfolder,dFoF,dFoF_parcells,R,C,proc,Idx,timing, channels_data,timestamps,uniqContrasts,contrast_Idx,parcells)
        % this function extracts data from each session for each color type
        %extract visual ROI in left V1 based on some top % of pixels (RCaMP,green channel) that are active during visual stimulation 
        if strcmp(color,'green')&&~control %if the data are from the green channel and aren't from control spont sessions
            %get dff from area in left primary visual cortex wtih maximal activation during 100% contrast presentation
            V1parcell=parcells.indicators (:,:,Idx.LV1); %mask for left visual cortex
            V1parcellIdx=find(V1parcell==1);
            visActivity_time=(dFoF.green(V1parcellIdx, :));
            %take a mean across trials and find peak activity in time specified by visAnalyze in the averaged trace
            eventTS=timestamps.contrasts{1,100}; eventTS=eventTS(:)';
            [trial_dff,~]= TrialTimeArrangeDff(visActivity_time,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);
            meanBaseline=(nanmean(trial_dff(1:params.fsimaging*params.preEventWin,:,:),1));
            stdBaseline=(nanstd(trial_dff(1:params.fsimaging*params.preEventWin,:,:),0,1));
            ZScore=(trial_dff-meanBaseline)./stdBaseline;
            visAnalyzeFrames=((params.visAnalyze(1)+params.preEventWin)*params.fsimaging+1):(params.visAnalyze(2)+params.preEventWin)*params.fsimaging;
            meanActivity=squeeze(mean(ZScore,2));
            visActivity=mean(meanActivity(visAnalyzeFrames,:),1);
            
            [Ms,Sortidx] = sort(visActivity,'descend');%sort peak visual activity across pixels 
            sortedParcellIdx=V1parcellIdx(Sortidx);
            maxVisSortedIdx=sortedParcellIdx(1:ceil(length(Ms)*params.maxPixels));%extract top x% (for e.g. 0.2%) of the pixels
            maxVisSortedIdx=sort(maxVisSortedIdx);
            
            %make brain color map with an overlay of thresholded pixels and parcell boundary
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
            saveas(h1,fullfile(outputfolder,strcat('top',num2str(params.maxPixels*100),'%Pixels','visStim')));
            save(fullfile(outputfolder, strcat(num2str(params.maxPixels*100),'%Pixels','maxVisualTrace.mat')),'maxVisSortedIdx');
        else
            %if the channel is not green (not RCaMP) or data are from the spontaneous control period, load corresponding visual ROI 
            load (fullfile(outputfolder, strcat(num2str(params.maxPixels*100),'%Pixels','maxVisualTrace.mat')),'maxVisSortedIdx');
        end
        
        %% extract trial delimited activity around visual contrasts      
        disp('Processing Visual Stim data');
        %proces imaging data 
        eventTS=timestamps.visStim(:)';
        [Trials.visStim.NonNorm.parcellsDFF,Trials.visStim.parcellstimeStamps]= TrialTimeArrangeDff(dFoF_parcells.(color),timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);%do parcells only
        Trials.visStim.NonNorm.parcellsDFF=fillmissing(Trials.visStim.NonNorm.parcellsDFF,'linear',1,'EndValues','nearest');% fill nan values
        
        maxvisActivity_time=dFoF.(color)(maxVisSortedIdx,:);       %get dff for area in V1 with maximal activity
        [Trials.visStim.NonNorm.maxV1DFFAll,Trials.visStim.NonNorm.maxV1DFFtimeStamps]= TrialTimeArrangeDff(maxvisActivity_time,timestamps.timaging,params.fsimaging,params.preEventWin,eventTS,params.postEventWin);
        Trials.visStim.NonNorm.maxV1DFFAll=fillmissing(Trials.visStim.NonNorm.maxV1DFFAll,'linear',1,'EndValues','nearest');% fill nan values
        Trials.visStim.NonNorm.maxV1DFF=squeeze(nanmean(Trials.visStim.NonNorm.maxV1DFFAll,3)); %take an average across all pixels in the visual ROI
        
        baselineFrames=(((params.baselineWin(1)+params.preEventWin)*params.fsimaging)+1):((params.baselineWin(2)+params.preEventWin)*params.fsimaging); %baseline frames for normalization
        %loop through each contrast 
        for con=1:length(uniqContrasts)
            Contrast=uniqContrasts(con);
            idx=contrast_Idx{Contrast};
            DataS.viscontrast_NonNorm_maxV1DFF{sessNum,con}=Trials.visStim.NonNorm.maxV1DFF(:,idx);
            DataS.viscontrast_NonNorm_parcellsDFF{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,:);
            DataS.viscontrast_NonNorm_LeftV1_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.LV1);
            DataS.viscontrast_NonNorm_RightV1_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.RV1);
            DataS.viscontrast_NonNorm_LeftS1b_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.LS1);
            DataS.viscontrast_NonNorm_RightS1b_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.RS1);
            DataS.viscontrast_NonNorm_LeftM2_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.LM2);
            DataS.viscontrast_NonNorm_RightM2_dffIntp{sessNum,con}=Trials.visStim.NonNorm.parcellsDFF(:,idx,Idx.RM2);
            
            %do normalization either as Z-score or as difference from baseline
            baseMean=nanmean(DataS.viscontrast_NonNorm_maxV1DFF{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_maxV1DFF{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_maxV1DFF{sessNum,con}= DataS.viscontrast_NonNorm_maxV1DFF{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_maxV1DFF{sessNum,con}= (DataS.viscontrast_NonNorm_maxV1DFF{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_parcellsDFF{sessNum,con}(baselineFrames,:,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_parcellsDFF{sessNum,con}(baselineFrames,:,:));
            DataS.viscontrast_DiffNorm_parcellsDFF{sessNum,con}= DataS.viscontrast_NonNorm_parcellsDFF{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_parcellsDFF{sessNum,con}= (DataS.viscontrast_NonNorm_parcellsDFF{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftV1_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftV1_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftV1_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_LeftV1_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftV1_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_LeftV1_dffIntp{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightV1_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightV1_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightV1_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_RightV1_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_RightV1_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_RightV1_dffIntp{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftS1b_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftS1b_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftS1b_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_LeftS1b_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftS1b_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_LeftS1b_dffIntp{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightS1b_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightS1b_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightS1b_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_RightS1b_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_RightS1b_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_RightS1b_dffIntp{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_LeftM2_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_LeftM2_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_LeftM2_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_LeftM2_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_LeftM2_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_LeftM2_dffIntp{sessNum,con}-baseMean)./baseStd;
            
            baseMean=nanmean(DataS.viscontrast_NonNorm_RightM2_dffIntp{sessNum,con}(baselineFrames,:)); baseStd=nanstd(DataS.viscontrast_NonNorm_RightM2_dffIntp{sessNum,con}(baselineFrames,:));
            DataS.viscontrast_DiffNorm_RightM2_dffIntp{sessNum,con}= DataS.viscontrast_NonNorm_RightM2_dffIntp{sessNum,con}-baseMean;
            DataS.viscontrast_ZNorm_RightM2_dffIntp{sessNum,con}= (DataS.viscontrast_NonNorm_RightM2_dffIntp{sessNum,con}-baseMean)./baseStd;            
        end
        
        %process behavioral variables
        disp('Processing spike2 data');
         %get run speed
        if isfield(channels_data,'wheelSpeed')
            RunSpeed=channels_data.wheelSpeed;    
            DataS.visStim_RunSpeed{sessNum}=nan((params.preEventWin+params.postEventWin)*params.fsspike2,size(Trials.visStim.parcellstimeStamps,2));
            spike2Time=1/params.fsspike2:1/params.fsspike2:(length(RunSpeed)/params.fsspike2);
            
            for run=1:size(Trials.visStim.parcellstimeStamps,2)
                tmp=RunSpeed(find(spike2Time>=(eventTS(run)-params.preEventWin) & spike2Time<=(eventTS(run)+params.postEventWin)));
                DataS.visStim_RunSpeed{sessNum}(:,run)=tmp(1:size(DataS.visStim_RunSpeed{sessNum},1));
            end
        end
        
        %extract eeg 
        if isfield(channels_data,'EEG')
            EEG=channels_data.EEG;
            DataS.visStim_EEG{sessNum}=nan((params.preEventWin+params.postEventWin)*params.fsspike2,size(Trials.visStim.parcellstimeStamps,2));
            spike2Time=1/params.fsspike2:1/params.fsspike2:(length(EEG)/params.fsspike2);
            
            for ee=1:size(Trials.visStim.parcellstimeStamps,2)
                tmp=EEG(find(spike2Time>=(eventTS(ee)-params.preEventWin) & spike2Time<=(eventTS(ee)+params.postEventWin)));
                DataS.visStim_EEG{sessNum}(:,ee)=tmp(1:size(DataS.visStim_EEG{sessNum},1));
            end
        end
        
        %extract pupil and face data 
        disp('Processing Pupil and face data');
        if exist('proc','var')
            %get normalized pupil/face output if it exists
            if isfield(proc,'output')
                pupilCamTimes=(timing.pupilcamstart+timing.pupilcamend)./2;
                [DataS.visStim_pupilNorm{sessNum},~]= TrialTimeArrangeDff(proc.output.pupilNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
                [DataS.visStim_facePC1CorrNorm{sessNum},~]= TrialTimeArrangeDff(proc.output.facePC1CorrNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
                [DataS.visStim_whiskerPC1CorrNorm{sessNum},~]= TrialTimeArrangeDff(proc.output.whiskerPC1CorrNorm(:)',pupilCamTimes,params.fspupilcam,params.preEventWin,eventTS,params.postEventWin);
            end
        end
        
        %get beahvioral data for each contrast 
        for con=1:length(uniqContrasts)
            Contrast=uniqContrasts(con);
            idx=contrast_Idx{Contrast};
            if isfield(DataS,'visStim_RunSpeed'),DataS.viscontrast_RunSpeed{sessNum,con}=DataS.visStim_runSpeed{sessNum}(:,idx); end
            if isfield(DataS,'visStim_EEG'),DataS.viscontrast_EEG{sessNum,con}=DataS.visStim_EEG{sessNum}(:,idx); end
            if isfield(DataS,'visStim_pupilNorm'),DataS.viscontrast_pupilNorm{sessNum,con}=DataS.visStim_pupilNorm{sessNum}(:,idx);end
            if isfield(DataS,'visStim_facePC1CorrNorm'),DataS.viscontrast_facePC1CorrNorm{sessNum,con}=DataS.visStim_facePC1CorrNorm{sessNum}(:,idx);end
            if isfield(DataS,'visStim_whiskerPC1CorrNorm'),DataS.viscontrast_whiskerPC1CorrNorm{sessNum,con}=DataS.visStim_whiskerPC1CorrNorm{sessNum}(:,idx);end
        end
        
    end