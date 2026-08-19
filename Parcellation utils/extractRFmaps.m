% code for extracting and saving RFMAPS

% INPUT: 
% 1: FOLDER path containing TIFFS, spike2 file
% for example:
% folderPath = 'W:\Andrew\amexc05_slc\05272026_amexc05_rfmapping';

function extractRFmaps(folderPath)

% 2: INPUT WHICH SPIKE2 CHANNEL IS MESO TICKS, and WHICH IS PHOTODIODE SIGNAL
 spike2MesoTickChannel = 3; % (typically 3)
 spike2PhotodiodeChannel = 4; % (typically 4)

%spike2MesoTickChannel = 7; % (typically 3)
%spike2PhotodiodeChannel = 2; % (typically 4)

% 3: EXPECTED NUMBER OF CYCLES (typically 20, but may be more or less depending on experiment)
ExpectedNumCycles = 20;

% 4: Threshold for finding ONSETS OF VIS STIMS
threshold = 4e-3;

% *************************************************************************
% LOAD IN SMRX FILE
fileList = dir(fullfile(folderPath,'*.smrx'));
SMRXfilename = fullfile(fileList.folder,fileList.name);
fs = 5000; % spike2 08302023_am05_cspm_shock06_spike2.smrx

% add ced lib
addpath(genpath('C:\Users\AHM\Documents\MATLAB\CEDMATLAB'))
cedpath = 'C:\Users\AHM\Documents\MATLAB\CEDMATLAB\CEDS64ML\';
CEDS64LoadLib(cedpath);
if ~exist(fullfile(SMRXfilename),'file')
    uiwait(msgbox(strcat('Could not find file')));
end
fhand = CEDS64Open(SMRXfilename);
if fhand == -1
     uiwait(msgbox(strcat('Could not open file')));
end
% check to see if timing.mat file exists already
   [fld,~,~] = fileparts(SMRXfilename);
   nm = strcat(fld,'\timing.mat');
if exist(fullfile(nm),'file')
    uiwait(msgbox(strcat('timing file alread exists')));
end
ichannum = min(CEDS64MaxChan(fhand));
% get useful channels:
sTitleOut = [];
for i = 1:ichannum
    sTitleOut = [sTitleOut CEDS64ChanTitle(fhand,i)];
end
chnIDX = find(sTitleOut==0);
maxTimeTicks = CEDS64ChanMaxTime(fhand,chnIDX(1));
data=nan(maxTimeTicks./20+1,numel(chnIDX));
% get waveform data from each channel
i =1;
for ichan=chnIDX
        %file name, channel num, max num of points, start and end time in ticks
        [fRead,fVals,fTime] = CEDS64ReadWaveF(fhand,ichan,maxTimeTicks,0,maxTimeTicks);
        if fRead > 0
            data(1:fRead,i)=fVals;
            readF(ichan) = fRead;
            i = i+1;
        end
end
% remove chronux toolbox if it exists
rmpath(genpath('C:\Users\AHM\Documents\MATLAB\chronux_2_12'));

mesoCamTrigs = data(:,spike2MesoTickChannel);
time = (1:length(mesoCamTrigs))/5000;
mesoCamTrigs = squaredetect(mesoCamTrigs,0.5);
mesoTime = time(mesoCamTrigs);

% photodiode
visStim = data(:,spike2PhotodiodeChannel);
% find peaks
plot(diff(visStim));
[~,locs] = findpeaks(diff(visStim),'minpeakheight',threshold,'minpeakdistance',1000);

% subtract 2 seconds of baseline
locs = locs-2*5000;
% get rid of fist and last artifacts
locs = locs(2:end-1);
visOn = time(locs);
close all
plot(time,visStim(1:end));
hold on
plot(time(locs),visStim(locs),'ro');

if ~eq(numel(locs) , ExpectedNumCycles*4)
    uiwait(msgbox(strcat('I found',{' '},num2str(numel(locs)),{' '},'stims')))
end

% LOAD IN RAW DATA IF BLUE RAW DOES NOT EXIST
blueRawFile = fullfile(fileList.folder,'blue_raw.mat');

if ~exist(blueRawFile,'file')
    blue_raw = loadTiffs(folderPath);
else
    load(blueRawFile)
end

% reshape to pix time if necessary
[R,C,Z] = size(blue_raw);
if R == 512
    blue_raw = reshape(blue_raw,R*C,Z);
end
%
% get cycle times and extract each cycle

imFs = round(1/(mesoTime(2)-mesoTime(1)));

% check imaging frame rate
if imFs == 20
    nF2use = 20;
else
    nF2use = 10;
end

cy1Time = round(visOn(2)-visOn(1));cy1samples = cy1Time*imFs;
cy2Time = round(visOn(3)-visOn(2));cy2samples = cy2Time*imFs;
cy3Time = round(visOn(4)-visOn(3));cy3samples = cy3Time*imFs;
cy4Time = round(visOn(5)-visOn(4));cy4samples = cy4Time*imFs;

blueFrameTime = mesoTime;

% GET CYCLE1 %************************************************************

cy1OnsetTimes = visOn(1:4:end);
numCy1 = numel(cy1OnsetTimes);

fullCycle = zeros(512*512,cy1samples+1,numCy1);

for ii = 1:numCy1
    % get vis on time
    vTime = cy1OnsetTimes(ii);
    % get frame index
    [~,ix] = min(abs(blueFrameTime-vTime));
    % get samples
    tmpSeg = blue_raw(:,ix:ix+cy1samples);
    fullCycle(:,:,ii) = tmpSeg;
end

fullCycleMu = (mean(fullCycle,3));

% make df over f using first n frames
mu = mean(fullCycleMu(:,1:nF2use),2);
% subtract 
df_BT = fullCycleMu-mu;
% divide
df_BT = df_BT./mu;

% CYCLE 2 %****************************************************************

cy2OnsetTimes = visOn(2:4:end);
numCy2 = numel(cy2OnsetTimes);

fullCycle = zeros(512*512,cy2samples+1,numCy2);

for ii = 1:numCy2
    % get vis on time
    vTime = cy2OnsetTimes(ii);
    % get frame index
    [~,ix] = min(abs(blueFrameTime-vTime));
    % get samples
    tmpSeg = blue_raw(:,ix:ix+cy2samples);
    fullCycle(:,:,ii) = tmpSeg;
end

fullCycleMu = (mean(fullCycle,3));

% make df over f using first n frames
mu = mean(fullCycleMu(:,1:nF2use),2);
% subtract 
df_LR = fullCycleMu-mu;
% divide
df_LR = df_LR./mu;

% Cycle 3 %****************************************************************

cy3OnsetTimes = visOn(3:4:end);
numCy3 = numel(cy3OnsetTimes);

fullCycle = zeros(512*512,cy3samples+1,numCy3);

for ii = 1:numCy3
    % get vis on time
    vTime = cy3OnsetTimes(ii);
    % get frame index
    [~,ix] = min(abs(blueFrameTime-vTime));
    % get samples
    tmpSeg = blue_raw(:,ix:ix+cy3samples);
    fullCycle(:,:,ii) = tmpSeg;
end

fullCycleMu = (mean(fullCycle,3));

% make df over f using first n frames
mu = mean(fullCycleMu(:,1:nF2use),2);
% subtract 
df_TB = fullCycleMu-mu;
% divide
df_TB = df_TB./mu;

% CYCLE 4 %****************************************************************

cy4OnsetTimes = visOn(4:4:end);
numCy4 = numel(cy4OnsetTimes);

fullCycle = zeros(512*512,cy4samples+1,numCy4);

for ii = 1:numCy4
    % get vis on time
    vTime = cy4OnsetTimes(ii);
    % get frame index
    [~,ix] = min(abs(blueFrameTime-vTime));
    % get samples
    tmpSeg = blue_raw(:,ix:ix+cy4samples);
    fullCycle(:,:,ii) = tmpSeg;
end

fullCycleMu = (mean(fullCycle,3));

% make df over f using first n frames
mu = mean(fullCycleMu(:,1:nF2use),2);
% subtract 
df_RL = fullCycleMu-mu;
% divide
df_RL = df_RL./mu;

% save raw DFvariables (as to not have to reload raw tiffs)

fileNameDF1 =  fullfile(fileList.folder,'df_BT.mat');
save(fileNameDF1,'df_BT','-v7.3');

fileNameDF1 =  fullfile(fileList.folder,'df_LR.mat');
save(fileNameDF1,'df_LR','-v7.3');

fileNameDF1 =  fullfile(fileList.folder,'df_RL.mat');
save(fileNameDF1,'df_RL','-v7.3');

fileNameDF1 =  fullfile(fileList.folder,'df_TB.mat');
save(fileNameDF1,'df_TB','-v7.3');


% COMPUTE MAPS

avgMovieBTdf = reshape(df_BT,512,512,[]);
avgMovieTBdf = reshape(df_TB,512,512,[]);
avgMovieRLdf = reshape(df_RL,512,512,[]);
avgMovieLRdf = reshape(df_LR,512,512,[]);

close all
figure()

% pixelwise z-score
horForward = zscore(reshape(avgMovieBTdf,512,512,[]),[],3);
horBackward = zscore(reshape(avgMovieTBdf,512,512,[]),[],3);

% flip backward?
horBackward = flip(horBackward,3);

% align 
% left movie start at 40
%left = horForward(:,:,35:end);
%right = horBackward(:,:,1:end-34);
%tmp = cat(2,left,right);

% crop the movie (manually, based on activity)
%startCrop = 1;
%endCrop = size(horForward,3);
%startCrop = 1;
%endCrop = size(avgMovieBTdf,3);

%need to remove first two seconds from horForward and last two seconds from hozBackward 
% *************************************************************************
% Need samples to remove
framesToCut = 25;
croppedHor = (horForward(:,:,framesToCut+1:end)+horBackward(:,:,1:end-framesToCut))/2;

% cut the first 70 frames
%framesToCut = 70;
%hfr = horForward(:,:,71:end);
%hbk = horBackward(:,:,1:end-70);

%croppedHor = (horForward(:,:,framesToCut+1:end)+horBackward(:,:,1:end-framesToCut))/2;

% run FFT
trans = fft(reshape(croppedHor,512^2,[]),[],2);
phaseHor = reshape(angle(trans(:,2)),512,512);

% CORRECT DISCONTINUITY (from CJB)
phaseHor(phaseHor>0) = phaseHor(phaseHor>0)-2*pi;

magHor = reshape(abs(trans(:,2)),512,512);

% vetical
vertForward = zscore(reshape(avgMovieLRdf,512,512,[]),[],3);
vertBackward = zscore(reshape(avgMovieRLdf,512,512,[]),[],3);

vertBackward = flip(vertBackward,3);

% align 
% left movie start at 40
left = vertForward(:,:,25:end);
right = vertBackward(:,:,1:end-24);
tmp = cat(2,left,right);

% crop the movie (manually, based on activity)
startCrop = 1;
endCrop = size(vertForward,3);
% mean the two directions together
framesToCut = 28;
croppedVert = (vertForward(:,:,framesToCut+1:end)+vertBackward(:,:,1:end-framesToCut))/2;

trans = fft(reshape(croppedVert,512^2,[]),[],2);
phaseVert = reshape(angle(trans(:,2)),512,512);

% CORRECT DISCONTINUITY (from CJB)
phaseVert(phaseVert>0) = phaseVert(phaseVert>0)-2*pi;
magVert = reshape(abs(trans(:,2)),512,512);

% get gradients from phase maps
[xX,xY] = gradient(smoothPhaseMap(phaseHor,1)); % changed from 2 to 1
[yX,yY] = gradient(smoothPhaseMap(phaseVert,1));

% gradients without smoothPhaseMap
%[xX,xY] = gradient(phaseHor); % changed from 2 to 1
%[yX,yY] = gradient(phaseVert);

sinMap = sin(atan2(xY,yY)-atan2(xX,yX));

% spatial smooth phase map??
sinMap = imgaussfilt(sinMap,1);
imagesc(sinMap)

% what is x and y?
x = 512;
y = 512;

n = 5;
reach = (n-1)/2;
filtered = zeros(size(sinMap));
for i = 1:x
    for ii = 1:y
        currIReachNeg = max([i-reach,1]);
        currIReachPos = min([i+reach,x]);
        currIIReachNeg = max([ii-reach,1]);
        currIIReachPos = min([ii+reach,y]);
        currData = reshape(sinMap(currIReachNeg:currIReachPos,currIIReachNeg:currIIReachPos),1,[]);
        [~,I] = sort(abs(currData),'descend');
        currData = currData(I);
        weights = 1./(1:length(currData));
        weights = weights/sum(weights);
        filtered(i,ii) = dot(weights,currData);
    end
end

rfmap = filtered;
imagesc(filtered)
% save RFMAP
fileNameRFMap =  fullfile(fileList.folder,'rfmap.mat');
save(fileNameRFMap,'rfmap');

% visualize output
close all

figure()
subplot(1,3,1);
imagesc(rfmap);
box off; axis off

h2 = subplot(1,3,2);
fname = strcat(folderPath,'\image_1_00001.tif');
% rawIm = imread('X:\andrew\100C_meso\06142024_amplexwf04_rfmapping\image1_00001.tif');
rawIm = imread(fname);
rawIm = imadjust(rawIm,[0.01 0.85]);
imagesc(rawIm);
set(h2,'colormap',gray)
box off; axis off

subplot(1,3,3);
c=imfuse(rfmap,rawIm);
imagesc(c);
box off; axis off

set(gcf,'position',[400 400 800 200])

% save transform for parcellation based on RF mapping
clear all
close all

% FOR VISUALIZATION:
% load premade RFMAPS
%folderPath = 'X:\andrew\100C_meso\04142026_amscop07_rfmapping';
% get name of first tiff
list = dir(fullfile(folderPath, '*.tif'));
im1_name = fullfile(list(1).folder,list(1).name);

fname = strcat(folderPath,'/rfmap.mat');

if isfile(fname)
    rfmap = load(fname);
else
    msgbox('rfmap not found!')
end

% load allen parcels:
load('X:\andrew\Matlab Function and Toolboxes\am_parcels.mat');

% transform to allen using
% [tform,R,C] = controlPointsTransformAllen(insig,template,R,C,movingPoints,fixedPoints)
insig = imread(im1_name); % assumed to be 512*512
insig = reshape(insig,512*512,[]);

template = am_parcels.CombinedParcells;
movingPoints = [1 0; 10 0; 20 0]; fixedPoints = [1 0; 10 0; 20 0];
R = 512;
C = 512;
[m1_tform,R,C] = controlPointsTransformAllen(insig,template,R,C,movingPoints,fixedPoints);
% transform frames

m1_map_trans = transform_framesAM(insig, m1_tform, R, C);
m1_map_trans = reshape(m1_map_trans,R,C);

% transform RF map
rmp = reshape(rfmap.rfmap,512*512,[]);
rfmap_transformed = transform_framesAM(rmp, m1_tform, R, C);
rmp = reshape(rfmap_transformed,512,512);

figure()
imagesc(rmp)
hold on
for i = 1:1:28
    hold on;
    load('X:\andrew\Matlab Function and Toolboxes\am_parcels.mat'); parcells=am_parcels.indicators;
    % load parcel indicator

    E=parcells(:,:,i); % overlay V1 parcell boundaries
    [B,~] = bwboundaries(E);
    for k = 1:length(B)
        boundary = B{k};
        plot(boundary(:,2), boundary(:,1),'LineWidth', 0.5, 'Color',[0, 0, 0, 1])
    end
    
end

prompt = input('Please enter 1 to save current transform');
EXP = prompt;   % No need to do input(prompt);
if  (EXP == 1)
    disp('saving transform')
    fname = fullfile(folderPath,'tform.mat');
    tform = m1_tform;
    save(fname,'tform');
else
    return
end

end