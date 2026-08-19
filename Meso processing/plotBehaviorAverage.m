function [h3]= plotBehaviorAverage(Comb,eventName,preEventWin,params)

h3=figure; set(gcf,'position',[10,10,400,900]);ax1=subplot(4,1,1); ax2=subplot(4,1,2); ax3=subplot(4,1,3); ax4=subplot(4,1,4);
runSpeed=Comb.blue.(eventName).RunSpeed;
tstamps=((-preEventWin+1/(params.fsspike2/params.wheelDownsSampleFactor)):1/(params.fsspike2/params.wheelDownsSampleFactor):params.postEventWin)';
RunSpeed_animals=cell2mat(cellfun(@(x) nanmean(x,2),runSpeed,'UniformOutput',false));
RunSpeed_animals=(RunSpeed_animals)*100;%convert to cm
RunSpeed_animals=downsample(RunSpeed_animals,params.wheelDownsSampleFactor); % downsample
plotBehavior(RunSpeed_animals,tstamps,h3,ax1);title(strcat(eventName,'-RunSpeed-Animals')); ylim([-5 20]); ylabel('cm/s');xlabel('Time(s)');

if isfield(Comb.blue.(eventName),'pupilNorm')
    pupilNorm=Comb.blue.(eventName).pupilNorm;
    tstamps=((-preEventWin+1/(params.fspupilcam)):1/(params.fspupilcam):params.postEventWin)';
    pupil_animals=cell2mat(cellfun(@(x) nanmean(x,2),pupilNorm,'UniformOutput',false));
    plotBehavior(pupil_animals,tstamps,h3,ax2);title(strcat(eventName,'-pupil-Animals')); ylabel('Z-Score(PupilDiameter)');xlabel('Time(s)');
end

if isfield(Comb.blue.(eventName),'facePC1CorrNorm')
    faceNorm=Comb.blue.(eventName).facePC1CorrNorm;
    tstamps=((-preEventWin+1/(params.fspupilcam)):1/(params.fspupilcam):params.postEventWin)';
    face_animals=cell2mat(cellfun(@(x) nanmean(x,2),faceNorm,'UniformOutput',false));
    plotBehavior(face_animals,tstamps,h3,ax3);title(strcat(eventName,'-face-Animals')); ylabel('Z-Score(facePixels)');xlabel('Time(s)');
end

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
    end
    %take a mean across all animals
    meanEEG_animal=mean(cat(3,meanS{:}),3);
 
    %extract low and high frequency bandpower
    lowpower_animal=cat(2,lowPower{:});
    ab1=plotBehavior(lowpower_animal,t',h3,ax4,'b'); ylim([-1 1]); hold on;
    highpower_animal=cat(2,highPower{:});
    ab2=plotBehavior(highpower_animal,t',h3,ax4,'k'); ylabel('Z-score (Power)'); xlabel('Time (s)');
    legend([ab1,ab2],[{'Low'},{'High'}]); title(strcat(eventName,'-EEG-Animals'));
end
end 