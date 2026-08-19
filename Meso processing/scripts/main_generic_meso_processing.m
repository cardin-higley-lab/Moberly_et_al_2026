%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Main script for processing meso imaging
%
% Input
%   - tiffsPath      - path to tiffs
%   - data_smr_file  - path to smrx file
%   - outputPath     - output path
%   - params         - a struct with fields:
%                       * fsspike2 - sampling freq of spike2 (default =
%                       5e3Hz)
%                       * fsimaging - sampling freq of imaging (default =
%                       30Hz)
% Written by Hadas Benisty
% 11/15/2019
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [dFoF,dFoF_parcells,R,C]= main_generic_meso_processing(tiffsPath, dataSmrxFile,dataVisStimFile, outputPath, TmpFile,channels,params)
addpath(genpath('../../../utils'));

cedpath = '../pre_processing_scripts/utils/CEDS64ML';
addpath(genpath('../parcellation/'));
addpath(genpath('../pre_processing_scripts/'));
addpath(genpath('..\regression'));
addpath(genpath('../correlation/'));
addpath(genpath('../meta_data_processing/'));


outputpathfilt=fullfile(outputPath,'\Filtered'); 

if nargin == 7
    fsspike2 = params.fsspike2;
    fsimaging = params.fsimaging;
    batchSize = params.batchSize;  
    resizeRatio=params.resizeRatio;
    angle2rotate=params.angle2rotate; 
    batches2load=params.batches2load;
    spatiotemporalfilter=params.spatiotemporalfilter;
    moveLocal=params.moveLocal; 
    imageFormat=params.ImageFormat;
   regressUV= params.regressUV;
   minRunDuration=params.minRunDuration;
   minSitDuration=params.minSitDuration;
   ITITime=params.ITITime; 
else
    fsspike2 = 5e3;
    fsimaging=10; 
    batchSize = 3000;
    batches2load=1000;
    moveLocal=1; 
    imageFormat='tif';
    regressUV=0; 
    % for blue-uv settings
    params.signalsExtraction.firstCaFrame = 1;
    params.signalsExtraction.sigs = 'blueuv';
    params.signalsExtraction.blueuvRatio = 1;
    resizeRatio = 1;
    % for Rcamp AC setting
    params.signalsExtraction.sigs = 'RCaMP_AC';
    params.signalsExtraction.blueuvRatio = 1;
    params.signalsExtraction.firstCaFrame = 1;
    resizeRatio = 0.5;
    
    % detrending params
    params.deterend.filtLen = 100;
    params.deterend.filtcutoff = 0.01;
    params.deterend.method = 'FIR';
    angle2rotate = 180;
    spatiotemporalfilter=0; 
end

if exist(fullfile(outputPath, 'raw_mov.mat'), 'file')
    load(fullfile(outputPath, 'raw_mov.mat'), 'sigsMov','R','C');
else
    %% load tiffs
    mkdir(outputPath);
    disp(['load tiffs from ' tiffsPath ]);
    if strcmp(imageFormat,'tif')
    mov = read_batches_tiffs(batchSize, tiffsPath, batches2load, resizeRatio,TmpFile,moveLocal);
    elseif strcmp (imageFormat,'cxd')
    mov=readCxdSingleFile(tiffsPath,resizeRatio);
    else
    error('Unknown file format'); 
    end 
    [R, C, ~] = size(mov);
    %% separating channels
    disp('Extract signals from tiffs');
    sigsMov = extract_signals_from_mov(mov, params.signalsExtraction); clear mov; 
    save(fullfile(outputPath, 'raw_mov.mat'),'sigsMov','R','C', '-v7.3');
end 

if exist(fullfile(outputPath, 'final_dFoF.mat'), 'file')
    load(fullfile(outputPath, 'final_dFoF.mat'), 'dFoF', 'R', 'C');
    load(fullfile(outputPath, 'final_dFoF_parcels.mat'), 'dFoF_parcells');
else
    %% De-trend
    disp('Detrend');
    names = fieldnames(sigsMov);
    ind1 = strcmp(names,'skippedframes' );
    ind2 = strcmp(names,'skippedchannels' );
    siginds = find(~ind1 & ~ind2);
    for i = 1:length(siginds)
        firstFrame.(names{siginds(i)})=(sigsMov.(names{siginds(i)})(:,1)); %extract the first frame
        disp(['Detrending ' names{siginds(i)}]);
        [sigsMov.(names{siginds(i)}),sigsBaseline.(names{siginds(i)})]=detrend_all_pixels(sigsMov.(names{siginds(i)}), params.deterend);
    end
    
    %% Spatiotemporal filtering
    disp('Spatio Temporal Filter')
    C=size(sigsMov.blue,1)./R; 
    if spatiotemporalfilter  %% if you want to use a spatio-temporall filter 
        for i = 1:length(siginds)
            disp(['Filter ' names{siginds(i)}]);
            sigsMov.(names{siginds(i)}) = tempospatial_filtering(sigsMov.(names{siginds(i)}), names{siginds(i)}, [outputpathfilt names{siginds(i)}], R, C);
        end
    end 

     %% regression and dFoF 
     for i = 1:length(siginds)
        if regressUV && ~strcmp(names{siginds(i)},'uv')
        disp(['Regressing dFoF ' names{siginds(i)}]);    
        sigsMov.(names{siginds(i)})= regress_all_pixels(sigsMov.(names{siginds(i)}), sigsMov.uv);
        sigsMov.(names{siginds(i)})=bsxfun(@minus, sigsMov.(names{siginds(i)}), min(min(sigsMov.(names{siginds(i)}))));%%  keep values positive
        end  
        disp(['Extracting dFoF ' names{siginds(i)}]);
        if strcmp(params.dff,'min10%')
            dFoF.(names{siginds(i)})=min10DFF(sigsMov.(names{siginds(i)}))  ;            
        elseif strcmp(params.dff,'baselineFilt')
            dFoF.(names{siginds(i)}) = bsxfun(@rdivide, sigsMov.(names{siginds(i)}), mean(sigsBaseline.(names{siginds(i)})(:,100:end),2));%remove the first 100 frames from the baseline because there can a edge artifact at the beginning 
        elseif strcmp (params.dff,'median')
            dFoF.(names{siginds(i)}) = (sigsMov.(names{siginds(i)})- median(sigsMov.(names{siginds(i)}),2))./median(sigsMov.(names{siginds(i)}),2);
        elseif strcmp (params.dff,'none')
            dFoF.(names{siginds(i)})=sigsMov.(names{siginds(i)});  %do nothing
        end
               
        dFoF.(names{siginds(i)}) = imrotate_vectored(dFoF.(names{siginds(i)}),R, C, angle2rotate);
        firstFrame.(names{siginds(i)}) = imrotate_vectored(firstFrame.(names{siginds(i)}),R, C, angle2rotate);
        firstFrame.(names{siginds(i)})=imadjust(mat2gray( firstFrame.(names{siginds(i)})));
    end
    %%
    save(fullfile(outputPath, 'final_dFoF.mat'), 'dFoF','R','C', '-v7.3');
    %% registration and parcellations
    disp(['Registration and Parcellation for' tiffsPath]);
    %template=imresize(imread('cortex_template.tif'),0.5,'bilinear');
    load('parcells_updated121519.mat'); parcells=parcells_new;parcells_template=(mat2gray(parcells.CombinedParcells));%load new parcells
    %load('parcells.mat');parcells_template=Allparcells;%load Lan's parcells
    %figure;imshowpair(template,parcells_template,'diff'); title('Template with Parcellation Overlay-');
    
    tformfile = fullfile(outputPath, 'tform_blue.mat' );
    if ~exist(tformfile, 'file')
        %[tform,R,C] = get_alignment_transform(dFoF.blue,params);%Lan's method
        [tform,R,C] = get_alignment_CotrolPoints_transform(firstFrame.blue,parcells_template,R,C,parcells.movingPoints,parcells.fixedPoints); % do alignment based on control points manually selected on GUI, you can pass what template you want to use
        save(tformfile, 'tform','R','C');
    else
        load(tformfile, 'tform','R','C');
    end
    dFoF.blue = transform_frames(dFoF.blue, tform, R, C);
    dFoF.uv = transform_frames(dFoF.uv, tform, R, C);
    firstFrame.blue=transform_frames(firstFrame.blue, tform, R, C);
    dFoF_parcells.blue = pixels2rois(dFoF.blue, parcells);
    dFoF_parcells.uv=pixels2rois(dFoF.uv,parcells);
    %plot parcell boundaries on the transformed blue and green
    %images
    [h1]=plot_parcell_overlay(firstFrame.blue,R,C,1,parcells.indicators);
    if ~isempty(h1)
        imageName1=fullfile(outputPath,'Parcels_blue.fig');
        saveas(h1,imageName1);
    end
    
    %% if the data contains red-green-uv alternating frames
    if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
        
        tformfile = fullfile(outputPath, 'tform_green.mat' );
        if ~exist(tformfile, 'file')
            %[tform,R,C] = get_alignment_transform(dFoF.green,params);%Lan's method
            [tform,R,C] = get_alignment_CotrolPoints_transform(firstFrame.green,parcells_template,R,C,parcells.movingPoints,parcells.fixedPoints);% do alignment based on control points manually selected on GUI
            save(tformfile, 'tform','R','C');
        else
            load(tformfile, 'tform','R','C');
        end
        
        dFoF.green = transform_frames(dFoF.green, tform, R, C);
        firstFrame.green=transform_frames(firstFrame.green, tform, R, C);
        
        dFoF_parcells.green= pixels2rois(dFoF.green,parcells);
        %plot parcell boundaries on the transformed blue and green
        %images
        [h2]=plot_parcell_overlay(firstFrame.green,R,C,1,parcells.indicators);
        if ~isempty(h2)
            imageName2=fullfile(outputPath,'Parcels_green.fig');
            saveas(h2,imageName2);
        end
    end
    save(fullfile(outputPath, 'final_dFoF_parcels.mat'), 'dFoF_parcells', '-v7.3');
    
end
%% extract timestamps from smrx file and align imaging data to spike2 data
disp(['Extractign smrx timestamps for' tiffsPath]);
if exist(fullfile(outputPath, 'smrx_signals.mat'), 'file')
    if params.visStimAn
        load(fullfile(outputPath, 'smrx_signals.mat'), 'timing', 'channels_data','timestamps','uniqContrasts','contrast_Idx','params');
    else
        load(fullfile(outputPath, 'smrx_signals.mat'), 'timing', 'channels_data','timestamps');
    end
else
    display(strcat('loading spike 2 file: ',dataSmrxFile));
    [timing, channels_data] = process_spike2_two_cams(cedpath, outputPath,dataSmrxFile, fsspike2,channels,minRunDuration,minSitDuration,ITITime);
    
    % get timestamps for all relevant events
    timing.mesostart=timing.mesostart(1:length(timing.mesoend)); % remove the last mesostart if there is an extra one without a corresponding end
    timestamps.timaging = (timing.mesostart+timing.mesoend)/2;
    
    switch params.signalsExtraction.sigs
        case 'blueuv'
            timestamps.timaging=timestamps.timaging(1:2:end);
        case 'RCaMP_AC'
            timestamps.timaging=timestamps.timaging(1:3:end);
    end
    timestamps.timaging=timestamps.timaging(1:size(dFoF.blue,2));%remove excess timestamps if you don't have corresponding frames
    timestamps.visStim = timing.stimstart;
    timestamps.airpuff=timing.airpuffstart;
    timestamps.wheelOn=timing.wheelOn;
    
    %% if you want to analyze visual stim
    if params.visStimAn
        visData=xlsread(dataVisStimFile);
        contrasts=visData(:,1);
        uniqContrasts=unique(contrasts);
        if numel(contrasts)==numel(timestamps.visStim)%get timestamps for each contrast
            for i=1:length(uniqContrasts)
                contrast_Idx{uniqContrasts(i)}=find(contrasts==uniqContrasts(i));
                timestamps.contrasts{uniqContrasts(i)}=timestamps.visStim(contrast_Idx{uniqContrasts(i)});
            end
        else
            warning('error:number of stims in excel and spike2 do not mtatch')
        end
        save(fullfile(outputPath, 'smrx_signals.mat'), 'timing', 'channels_data','timestamps','uniqContrasts','contrast_Idx','params');
    else
        save(fullfile(outputPath, 'smrx_signals.mat'), 'timing', 'channels_data','timestamps','params');
    end
end
%% draw ROI around V1 and plot all event channels 
if params.drawPlots

    switch params.signalsExtraction.sigs
        case 'blueuv'
            numPlots=6;
            meanFrame=zeros(R,C);
            if params.visStimAn
            for k = 3:length(timestamps.visStim)
                ind_s = findClosestDouble(timestamps.timaging, timestamps.visStim(k));
                ind_e = findClosestDouble(timestamps.timaging, timestamps.visStim(k)+2);
                meanFrame = meanFrame + reshape(mean(dFoF.blue(:, ind_s:ind_e),2), R, C);
            end
            elseif params.airpuffAn
            for k = 3:length(timestamps.airpuff)
                ind_s = findClosestDouble(timestamps.timaging, timestamps.airpuff(k));
                ind_e = findClosestDouble(timestamps.timaging, timestamps.airpuff(k)+2);
                meanFrame = meanFrame + reshape(mean(dFoF.blue(:, ind_s:ind_e),2), R, C);
            end
            end 
            t_spike2 = linspace(0, (length(channels_data.mesoframe)-1)/fsspike2, length(channels_data.mesoframe));
            figure;imagesc(meanFrame)
            title('Please select V1');
            drawmask= drawpolygon(gca);
            mask=drawmask.createMask;
            imagesc(mask);colorbar;
            v1timetrace_Blue = mean(dFoF.blue(find(mask==1), :));
            v1timetrace_UV = mean(dFoF.uv(find(mask==1), :));
        case 'RCaMP_AC'
            numPlots=7;
            meanFrame=zeros(R,C);
            if params.visStimAn
            for k = 3:length(timestamps.visStim)
                ind_s = findClosestDouble(timestamps.timaging, timestamps.visStim(k));
                ind_e = findClosestDouble(timestamps.timaging, timestamps.visStim(k)+2);
                meanFrame = meanFrame + reshape(mean(dFoF.green(:, ind_s:ind_e),2), R, C);
            end
            elseif params.airpuffAn
            for k = 3:length(timestamps.airpuff)
                ind_s = findClosestDouble(timestamps.timaging, timestamps.airpuff(k));
                ind_e = findClosestDouble(timestamps.timaging, timestamps.airpuff(k)+2);
                meanFrame = meanFrame + reshape(mean(dFoF.green(:, ind_s:ind_e),2), R, C);
            end
            end 
            t_spike2 = linspace(0, (length(channels_data.mesoframe)-1)/fsspike2, length(channels_data.mesoframe));
            figure;imagesc(meanFrame)
            title('Please select V1');
            drawmask= drawpolygon(gca);
            mask=drawmask.createMask;
            imagesc(mask);colorbar;
            v1timetrace_Green = mean(dFoF.green(find(mask==1), :));
            v1timetrace_Blue = mean(dFoF.blue(find(mask==1), :));
            v1timetrace_UV = mean(dFoF.uv(find(mask==1), :));
    end
    figure;
    h(1) = subplot(numPlots,1,1);
    plot(t_spike2,channels_data.mesoframe);
    title('mesoframes');
    h(2) = subplot(numPlots,1,2);
    plot(t_spike2,channels_data.diode)
    title('stim');
    h(3) = subplot(numPlots,1,3);
    plot(t_spike2,channels_data.air_puff)
    title('air puff');
    h(4) = subplot(numPlots,1,4);
    plot(t_spike2, channels_data.wheelspeed);
    title('wheelspeed');
    h(5) = subplot(numPlots,1,5);
    plot(timestamps.timaging, v1timetrace_Blue);
    ylim([0 1]);
    title('Blue');
    h(6) = subplot(numPlots,1,6);
    plot(timestamps.timaging, v1timetrace_UV);
    ylim([0 1]);
    title('UV');
    if strcmp(params.signalsExtraction.sigs,'RCaMP_AC')
    h(7) = subplot(numPlots,1,7);
    plot(timestamps.timaging, v1timetrace_Green);
    title('Green');
    ylim([0 1]);
    end 
    xlabel('Time [secs]');
    linkaxes(h,'x');
    xlim([timestamps.timaging(1) timestamps.timaging(end)]);

%% dff for selected ROI only around visual stimulus 
if params.visStimAn
h=figure; 
for k=1:length(uniqContrasts)
currContrast=uniqContrasts(k); 
eventTS=timestamps.contrasts{1,currContrast};preEventWin=2;postEventWin=5; eventTS=eventTS(:)';
[trial_dff,timeStamps]= TrialTimeArrangeDff(v1timetrace_Green,timestamps.timaging,fsimaging,preEventWin,eventTS,postEventWin);
trial_dff=fillmissing(trial_dff,'linear',1,'EndValues','nearest');%interpolate
plot(mean(timeStamps,2),nanmean(trial_dff,2)); hold on; ylabel('Dff'),xlabel('Time(s)'); 
end 
legend('2%','5%','7%','20%','50%','100%'); 
saveas(h,fullfile(outputPath,'DrawnROIDFF_green'));
end 
end 
%get dff from area in left primary visual cortex wtih maximal activation
if params.visStimAn && ~exist(fullfile(outputPath, 'maxVisualTrace.mat'), 'file')
if ~exist('parcells','var'), load('parcells_updated121519.mat'); parcells=parcells_new; end 
V1parcell=parcells.indicators (:,:,2); %mask for left visual cortex 
V1parcellIdx=find(V1parcell==1); 
visActivity_time=(dFoF.green(V1parcellIdx, :));
visActivity=mean(visActivity_time,2);
[Ms,Sortidx] = sort(visActivity,'descend');% Sort asending along time dimension
sortedParcellIdx=V1parcellIdx(Sortidx); 
maxVisSortedIdx=sortedParcellIdx(1:ceil(length(Ms)*0.2));%top 20% of values 
h1=figure; tmp=mean(dFoF.green(:, 1:1000),2);imageV=reshape(tmp, R, C); % plot the top 20%
subplot(2,1,1);imagesc(imageV);tmp(maxVisSortedIdx)=1000; top20ImageV=reshape(tmp,R,C);  hold on;
subplot(2,1,2);imagesc(top20ImageV); hold off;
saveas(h1,fullfile(outputPath,'top20Pixels_visStim'));
save(fullfile(outputPath, 'maxVisualTrace.mat'),'maxVisSortedIdx');  
end 
end

