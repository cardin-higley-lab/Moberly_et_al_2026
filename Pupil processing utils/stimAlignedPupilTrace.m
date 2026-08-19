function [pupil,face,licking] = stimAlignedPupilTrace(folder,plotOutput)


S = dir(fullfile(folder,'*.mat'));
N={S.name};

% load timing
x = ~cellfun('isempty',strfind(N,'timing'));
load(fullfile(folder,N{x}));


% load pupil and face data
idc = strfind(N,'proc');
idx = find(~cellfun('isempty',idc));

% from these two which contains pupil and which contains face
    for i = idx
       
        tmp = num2str(cell2mat(N(i)));

        if contains(tmp,'face','IgnoreCase',true)
            faceStruct = load(fullfile(folder,N{i}));
            disp('face proc loaded')
        end
        
        if contains(tmp,'pupil','IgnoreCase',true)
            pupilStruct = load(fullfile(folder,N{i}));
            disp('pupil proc loaded')
        end

    end    

% DEFINE ZSCORE FUNCTION
zscor_xnan = @(x) bsxfun(@rdivide, bsxfun(@minus, x, mean(x,'omitnan')), std(x, 'omitnan'));    
%**************************************************************************
% pupil aligned average
pupil = zscor_xnan(pupilStruct.proc.pupil.area);
pupilTime = timing.facecamTimes;
pupilTime = pupilTime(1:numel(pupil));

% aligned pupil area frame rate 10 Hz
pre = 10*5;
post = 10*20;
visAlignedPup_cor = zeros(pre+post+1,numel(timing.csPlusTime));
for i = 1:numel(timing.csPlusTime)
    [~,ix] = min(abs(pupilTime-timing.csPlusTime(i)));
    seg = pupil(ix-pre:ix+post);
    visAlignedPup_cor(:,i) = seg;
end
x = (1:size(visAlignedPup_cor,1))/10;

if plotOutput
    figure()
    plot(x,visAlignedPup_cor)
    hold on
    plot(x,nanmean(visAlignedPup_cor,2),'-k','linewidth',2)
    title('pupil')
    xline(5)
    xline(10)
end

pupil = nanmean(visAlignedPup_cor,2);  
%**************************************************************************
% face aligned average
facePC = zscor_xnan(faceStruct.proc.motSVD{1, 2}(:,1));

% can flip if negative going
y = skewness(facePC);
if y < 0
    facePC = facePC*-1;
end
% aligned face frame rate 10 Hz
pre = 10*5;
post = 10*20;
visAlignedFace_cor = zeros(pre+post+1,numel(timing.csPlusTime));
for i = 1:numel(timing.csPlusTime)
    [~,ix] = min(abs(pupilTime-timing.csPlusTime(i)));
    seg = facePC(ix-pre:ix+post);
    visAlignedFace_cor(:,i) = seg;
end
x = (1:size(visAlignedFace_cor,1))/10;
if plotOutput
    figure()
    plot(x,visAlignedFace_cor)
    hold on
    plot(x,nanmean(visAlignedFace_cor,2),'-k','linewidth',2)
    title('face')
    xline(5)
    xline(10)
end

face = nanmean(visAlignedFace_cor,2);
% *************************************************************************
% licking
% need to z score licking?
%licking = zscor_xnan(timing.lick_density_interpolated);
licking = (timing.lick_density_interpolated);

% aligned licking frame rate 5000 Hz
pre = 5000*5;
post = 5000*20;
visAlignedLicking_cor = zeros(pre+post+1,numel(timing.csPlusTime));
for i = 1:numel(timing.csPlusTime)
    [~,ix] = min(abs(timing.spike2Time-timing.csPlusTime(i)));
    seg = licking(ix-pre:ix+post);
    visAlignedLicking_cor(:,i) = seg;
end

licking = nanmean(visAlignedLicking_cor,2);

end
