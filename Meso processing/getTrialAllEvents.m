
function [Trials,TrialsFull]=getTrialAllEvents(params,outputPath,colorname,dFoF,dFoF_parcells,timestamps,fsimaging,fsspike2,channels_data,Idx,uniqContrasts,contrast_Idx,maxVisSortedIdx,R,C,proc,pupilCamTimes,fspupilcam)
%check if pupil data exists 
if ~exist('proc','var')
    proc=[]; pupilCamTimes=[]; fspupilcam =[]; 
end 
%% airpuff 
if params.airpuffAn && ~isempty(timestamps.airpuff)
preEventWin=2; postEventWin=5; baselineWin=2; 
disp(['Extracting airpuff trials in wavelength ',colorname]); 
timestamps.airpuff=timestamps.airpuff(timestamps.airpuff>timestamps.timaging(1)+preEventWin & timestamps.airpuff<timestamps.timaging(end)-postEventWin); %only get airpuff events during imaging 
[Trials.airpuff, TrialsFull.airpuff]=getEventTrials(timestamps.airpuff,preEventWin,postEventWin,baselineWin,dFoF_parcells.(colorname),dFoF.(colorname),timestamps.timaging,fsimaging,fsspike2,channels_data.wheelspeed,Idx,channels_data.EEG,proc,pupilCamTimes,fspupilcam); 
tstamps=nanmean(TrialsFull.airpuff.fulltimeStamps,2); 
h=figure;subplot(2,1,1);
plot(tstamps,nanmean(Trials.airpuff.ZNorm.RightFrontal_dffIntp,2));
hold on;plot(tstamps,nanmean(Trials.airpuff.ZNorm.RightVis_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.ZNorm.RightSomat_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.ZNorm.LeftFrontal_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.ZNorm.LeftVis_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.ZNorm.LeftSomat_dffIntp,2));title(strcat('Airpuff-ZNorm',colorname));legend('R-Frontal','R-Vis','R-Somat','L-Frontal','L-Vis','L-Somat');ylabel('Z-value');xlabel('Time(s)');hold off 
subplot(2,1,2); plot(-preEventWin:1/fsspike2:(postEventWin-1/fsspike2),nanmean(Trials.airpuff.RunSpeed,2)*100);ylabel('Speed(cm/s'), ylim([-2 20]),xlabel('Time'); 
saveas(h,fullfile(outputPath,strcat('Airpuff-ZNorm',colorname)))

h1=figure;subplot(2,1,1);
plot(tstamps,nanmean(Trials.airpuff.NonNorm.RightFrontal_dffIntp,2));
hold on;plot(tstamps,nanmean(Trials.airpuff.NonNorm.RightVis_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.NonNorm.RightSomat_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.NonNorm.LeftFrontal_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.NonNorm.LeftVis_dffIntp,2));
plot(tstamps,nanmean(Trials.airpuff.NonNorm.LeftSomat_dffIntp,2));title(strcat('Airpuff-NonNorm',colorname));legend('R-Frontal','R-Vis','R-Somat','L-Frontal','L-Vis','L-Somat');ylabel('dff');xlabel('Time(s)');hold off 
subplot(2,1,2); plot(-preEventWin:1/fsspike2:(postEventWin-1/fsspike2),nanmean(Trials.airpuff.RunSpeed,2)*100);ylabel('Speed(cm/s'), ylim([-2 20]),xlabel('Time');  
saveas(h1,fullfile(outputPath,strcat('Airpuff-NonNorm',colorname)));

% make movie 
% filename=strcat('Airpuff-Norm',colorname);
% videoName=fullfile(outputPath,filename);
% video=squeeze(nanmean(TrialsFull.airpuff.Norm.fullDFF,2));
% video=video';
% finvideo=reshape(video,R,C,size(video,2));climit=[-0.1 0.3];
% makeMovie(videoName,finvideo,climit,fsimaging);

filename=strcat('Airpuff-NonNorm',colorname);
videoName=fullfile(outputPath,filename);
video=squeeze(nanmean(TrialsFull.airpuff.NonNorm.fullDFF,2));
video=video';
finvideo=reshape(video,R,C,size(video,2));climit=[-0.02 0.02];
%[finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
makeMovie(videoName,finvideo,climit,fsimaging);

% pick out key timepoints and make brain colormaps 
Zvideo=squeeze(nanmean(TrialsFull.airpuff.ZNorm.fullDFF,2));
Zvideo=Zvideo';
Zfinvideo=reshape(Zvideo,R,C,size(Zvideo,2));
timepoint1=(preEventWin-1)*fsimaging; %baseline
timepoint2=(preEventWin+0.3)*fsimaging; %1/2 s after stimulus onset 
timepoint3=(preEventWin+3)*fsimaging;%3s after stim onset 
cmap = [ 1 1 1 ; parula(200) ];
ex1=figure;x=imagesc(Zfinvideo(:,:,timepoint1)); colormap(cmap);caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint1)));
ex2=figure;imagesc(Zfinvideo(:,:,timepoint2));colormap(cmap); caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint2)));
ex3=figure;imagesc(Zfinvideo(:,:,timepoint3));colormap(cmap); caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint3)));
saveas(ex1,fullfile(outputPath,strcat('Example1Time-Airpuff-ZNorm',colorname)));
saveas(ex2,fullfile(outputPath,strcat('Example2Time-Airpuff-ZNorm',colorname)));
saveas(ex3,fullfile(outputPath,strcat('Example3Time-Airpuff-ZNorm',colorname)));

% filename=strcat('Airpuff-ZNorm',colorname);
% videoName=fullfile(outputPath,filename);
% video=squeeze(nanmean(TrialsFull.airpuff.ZNorm.fullDFF,2));
% video=video';
% finvideo=reshape(video,R,C,size(video,2));climit=[-2 2];
% [finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
% makeMovie(videoName,finvideo,climit,fsimaging);
end 

%% visual stimulus 
if params.visStimAn
preEventWin=2; postEventWin=5;baselineWin=2;  
    disp(['Extracting visual stim trials in wavelength ',colorname]);
    [Trials.visStim,TrialsFull.visStim]=getEventTrials(timestamps.visStim,preEventWin,postEventWin,baselineWin,dFoF_parcells.(colorname),dFoF.(colorname),timestamps.timaging,fsimaging,fsspike2,channels_data.wheelspeed,Idx,channels_data.EEG,proc,pupilCamTimes,fspupilcam);
    
    h1=figure;h3=figure; 
    %separate by different contrasts w/o normalzing -df/f0 to pre stimulus baseline)
    for i=1:length(uniqContrasts)
        Contrast=uniqContrasts(i);
        idx=contrast_Idx{Contrast};
        Trials.contrast{uniqContrasts(i)}.NonNorm.maxV1DFF=nanmean(TrialsFull.visStim.NonNorm.fullDFF(:,idx,maxVisSortedIdx),3);    % get dff activity by contrast for area in V1 with maximal activity     
        Trials.contrast{uniqContrasts(i)}.NonNorm.parcellsDFF=Trials.visStim.NonNorm.parcellsDFF(:,idx,:);
        TrialsFull.contrast{uniqContrasts(i)}.NonNorm.fullDFF=TrialsFull.visStim.NonNorm.fullDFF(:,idx,:);
        Trials.contrast{uniqContrasts(i)}.NonNorm.LeftVis_dffIntp=Trials.visStim.NonNorm.LeftVis_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.NonNorm.RightVis_dffIntp=Trials.visStim.NonNorm.RightVis_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.NonNorm.LeftSomat_dffIntp=Trials.visStim.NonNorm.LeftSomat_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.NonNorm.RightSomat_dffIntp=Trials.visStim.NonNorm.RightSomat_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.NonNorm.LeftFrontal_dffIntp=Trials.visStim.NonNorm.LeftFrontal_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.NonNorm.RightFrontal_dffIntp=Trials.visStim.NonNorm.RightFrontal_dffIntp(:,idx);
        tstamps=nanmean(TrialsFull.visStim.fulltimeStamps(:,idx),2); 
        set(0, 'CurrentFigure', h1);plot(tstamps,nanmean(Trials.contrast{uniqContrasts(i)}.NonNorm.maxV1DFF,2)); hold on;  
        set(0, 'CurrentFigure', h3);plot(tstamps,nanmean(Trials.contrast{uniqContrasts(i)}.NonNorm.LeftVis_dffIntp,2)); hold on;  
    end
    set(0, 'CurrentFigure', h1); legend('2%','5%','10%','20%','50%','100%');ylabel('dff');xlabel('Time(s)'); title(strcat('VisualStim-NonNorm-MaxPixels',colorname)); hold off 
    set(0, 'CurrentFigure', h3); legend('2%','5%','10%','20%','50%','100%');ylabel('dff');xlabel('Time(s)'); title(strcat('VisualStim-NonNorm-V1Parcel',colorname)); hold off 
    saveas(h1,fullfile(outputPath,strcat('MaxV1-VisualStim-NonNorm',colorname)));
    saveas(h3,fullfile(outputPath,strcat('ParcellV1-VisualStim-NonNorm',colorname)));
        
    
  
    h5=figure;h6=figure; 
    %separate by different contrasts(after Z-score ZNormalzing  to pre stimulus baseline)
    for i=1:length(uniqContrasts)
        
        Contrast=uniqContrasts(i);
        idx=contrast_Idx{Contrast};
        Trials.contrast{uniqContrasts(i)}.ZNorm.maxV1DFF=nanmean(TrialsFull.visStim.ZNorm.fullDFF(:,idx,maxVisSortedIdx),3);    % get dff activity by contrast for area in V1 with maximal activity     
        Trials.contrast{uniqContrasts(i)}.ZNorm.parcellsDFF=Trials.visStim.ZNorm.parcellsDFF(:,idx,:);
        TrialsFull.contrast{uniqContrasts(i)}.ZNorm.fullDFF=TrialsFull.visStim.ZNorm.fullDFF(:,idx,:);
        Trials.contrast{uniqContrasts(i)}.ZNorm.LeftVis_dffIntp=Trials.visStim.ZNorm.LeftVis_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.ZNorm.RightVis_dffIntp=Trials.visStim.ZNorm.RightVis_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.ZNorm.LeftSomat_dffIntp=Trials.visStim.ZNorm.LeftSomat_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.ZNorm.RightSomat_dffIntp=Trials.visStim.ZNorm.RightSomat_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.ZNorm.LeftFrontal_dffIntp=Trials.visStim.ZNorm.LeftFrontal_dffIntp(:,idx);
        Trials.contrast{uniqContrasts(i)}.ZNorm.RightFrontal_dffIntp=Trials.visStim.ZNorm.RightFrontal_dffIntp(:,idx);
        tstamps=nanmean(TrialsFull.visStim.fulltimeStamps(:,idx),2); 
        set(0, 'CurrentFigure', h5);plot(tstamps,nanmean(Trials.contrast{uniqContrasts(i)}.ZNorm.maxV1DFF,2)); hold on;  
        set(0, 'CurrentFigure', h6);plot(tstamps,nanmean(Trials.contrast{uniqContrasts(i)}.ZNorm.LeftVis_dffIntp,2)); hold on;  
    end
    set(0, 'CurrentFigure', h5); legend('2%','5%','10%','20%','50%','100%');ylabel('Z-value');xlabel('Time(s)');title(strcat('VisualStim-ZNorm-MaxPixels',colorname)); hold off 
    set(0, 'CurrentFigure', h6); legend('2%','5%','10%','20%','50%','100%');ylabel('Z-value');xlabel('Time(s)');title(strcat('VisualStim-ZNorm-V1Parcel',colorname)); hold off 
    saveas(h5,fullfile(outputPath,strcat('MaxV1-VisualStim-ZNorm',colorname)));
    saveas(h6,fullfile(outputPath,strcat('ParcellV1-VisualStim-ZNorm',colorname)));
    
      
    %make movies for each visual contrast 
    for i=1:length(uniqContrasts)
        Contrast=uniqContrasts(i);
        idx=contrast_Idx{Contrast};
%         filename=strcat(colorname,'_',num2str(Contrast),'%','_Normalized');
%         videoName=fullfile(outputPath,filename);
%         video=squeeze(nanmean(TrialsFull.contrast{uniqContrasts(i)}.Norm.fullDFF,2));
%         video=video';
%         finvideo=reshape(video,R,C,size(video,2));climit=[-0.1 0.3]; 
%         makeMovie(videoName,finvideo,climit,fsimaging); 
        
        filename=strcat(colorname,'_',num2str(Contrast),'%','_NonNormalized');
        videoName=fullfile(outputPath,filename);
        video=squeeze(nanmean(TrialsFull.contrast{uniqContrasts(i)}.NonNorm.fullDFF,2));
        video=video';
        finvideo=reshape(video,R,C,size(video,2));climit=[-0.02 0.02];
        %[finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
        makeMovie(videoName,finvideo,climit,fsimaging);
        
        visStimMap=nanmean(finvideo(:,:,preEventWin*fsimaging:(preEventWin+1)*fsimaging),3); 
        h5=figure; imagesc(visStimMap);colormap('jet'); caxis([-0.02 0.02]);hold on; 
        load('parcells_updated121519.mat'); parcells=parcells_new.indicators;E=parcells(:,:,2); % overlay V1 parcell boundaries on the mean visual stim map 
        [B,~] = bwboundaries(E);
        for k = 1:length(B)
            boundary = B{k};
            plot(boundary(:,2), boundary(:,1), 'w', 'LineWidth', 1)
        end 
        saveas(h5,fullfile(outputPath,strcat('MeanVisualMap-V1Parcell',colorname)));
          

%         filename=strcat(colorname,'_',num2str(Contrast),'%','_Z-ScoreNormalized');
%         videoName=fullfile(outputPath,filename);
%         video=squeeze(nanmean(TrialsFull.contrast{uniqContrasts(i)}.ZNorm.fullDFF,2));
%         video=video';
%         finvideo=reshape(video,R,C,size(video,2));climit=[-2 2]; 
%         [finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
%         makeMovie(videoName,finvideo,climit,fsimaging);
        
    end 

    
end
%% locomotion onset 
if ~isempty(timestamps.wheelOn)
preEventWin=5; postEventWin=5; baselineWin=2; 
disp(['Extracting locomotion trials in wavelength ',colorname]);
timestamps.wheelOn=timestamps.wheelOn(timestamps.wheelOn>timestamps.timaging(1)+preEventWin & timestamps.wheelOn<timestamps.timaging(end)-postEventWin); %only get wheel on events during imaging 
[Trials.wheelOn,TrialsFull.wheelOn]=getEventTrials(timestamps.wheelOn,preEventWin,postEventWin,baselineWin,dFoF_parcells.(colorname),dFoF.(colorname),timestamps.timaging,fsimaging,fsspike2,channels_data.wheelspeed,Idx,channels_data.EEG,proc,pupilCamTimes,fspupilcam); 
tstamps=nanmean(TrialsFull.wheelOn.fulltimeStamps,2); 

h4=figure;subplot(2,1,1),plot(tstamps,nanmean(Trials.wheelOn.NonNorm.RightFrontal_dffIntp,2));
hold on;plot(tstamps,nanmean(Trials.wheelOn.NonNorm.RightVis_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.NonNorm.RightSomat_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.NonNorm.LeftFrontal_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.NonNorm.LeftVis_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.NonNorm.LeftSomat_dffIntp,2));title(strcat('WheelOn-NonNorm-',colorname));ylabel('DFF');legend('R-Frontal','R-Vis','R-Somat','L-Frontal','L-Vis','L-Somat');hold off 
subplot(2,1,2); plot(-preEventWin:1/fsspike2:(postEventWin-1/fsspike2),nanmean(Trials.wheelOn.RunSpeed,2)*100);ylabel('Speed(cm/s'), ylim([-2 20]),xlabel('Time'); 
saveas(h4,fullfile(outputPath,strcat('WheelOn-NonNorm',colorname)));

h5=figure;subplot(2,1,1),plot(tstamps,nanmean(Trials.wheelOn.ZNorm.RightFrontal_dffIntp,2));
hold on;plot(tstamps,nanmean(Trials.wheelOn.ZNorm.RightVis_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.ZNorm.RightSomat_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.ZNorm.LeftFrontal_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.ZNorm.LeftVis_dffIntp,2));
plot(tstamps,nanmean(Trials.wheelOn.ZNorm.LeftSomat_dffIntp,2));title(strcat('WheelOn-ZNorm-',colorname)); ylabel('Z-Value');legend('R-Frontal','R-Vis','R-Somat','L-Frontal','L-Vis','L-Somat');hold off 
subplot(2,1,2); plot(-preEventWin:1/fsspike2:(postEventWin-1/fsspike2),nanmean(Trials.wheelOn.RunSpeed,2)*100);ylabel('Speed(cm/s'), ylim([-2 20]),xlabel('Time');  
saveas(h5,fullfile(outputPath,strcat('WheelOn-ZNorm',colorname)));

% make movie 

% filename=strcat('WheelOn-Norm',colorname);
% videoName=fullfile(outputPath,filename);
% video=squeeze(nanmean(TrialsFull.wheelOn.Norm.fullDFF,2));
% video=video';
% finvideo=reshape(video,R,C,size(video,2));climit=[-0.1 0.3];
% makeMovie(videoName,finvideo,climit,fsimaging);

% make movie 
filename=strcat('WheelOn-NonNorm',colorname);
videoName=fullfile(outputPath,filename);
video=squeeze(nanmean(TrialsFull.wheelOn.NonNorm.fullDFF,2));
video=video';
finvideo=reshape(video,R,C,size(video,2));climit=[-0.02 0.02];
%[finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
makeMovie(videoName,finvideo,climit,fsimaging);

% pick out key timepoints and make brain colormaps 
clear Zvideo Zfinvideo
Zvideo=squeeze(nanmean(TrialsFull.wheelOn.ZNorm.fullDFF,2));
Zvideo=Zvideo';
Zfinvideo=reshape(Zvideo,R,C,size(Zvideo,2));
timepoint1=(preEventWin-1)*fsimaging; %baseline
timepoint2=(preEventWin+0.3)*fsimaging; %1/2 s after stimulus onset 
timepoint3=(preEventWin+3)*fsimaging;%3s after stim onset 
cmap = [ 1 1 1 ; parula(200) ];
ex1=figure;imagesc(Zfinvideo(:,:,timepoint1));colormap(cmap); caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint1)));
ex2=figure;imagesc(Zfinvideo(:,:,timepoint2));colormap(cmap); caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint2)));
ex3=figure;imagesc(Zfinvideo(:,:,timepoint3));colormap(cmap); caxis([-1 5]);colorbar;title(strcat('Timepoint',num2str(timepoint3)));
saveas(ex1,fullfile(outputPath,strcat('Example1Time-WheelOn-ZNorm',colorname)));
saveas(ex2,fullfile(outputPath,strcat('Example2Time-WheelOn-ZNorm',colorname)));
saveas(ex3,fullfile(outputPath,strcat('Example3Time-WheelOn-ZNorm',colorname)));



% filename=strcat('WheelOn-ZScore',colorname);
% videoName=fullfile(outputPath,filename);
% video=squeeze(nanmean(TrialsFull.wheelOn.ZNorm.fullDFF,2));
% video=video';
% finvideo=reshape(video,R,C,size(video,2));climit=[-2 2];
% [finvideo]= smoothMovie(finvideo,R,C,2); %smooth movie 
% makeMovie(videoName,finvideo,climit,fsimaging);
end 

