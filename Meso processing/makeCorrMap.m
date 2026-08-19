%% correlation matrix 
% quiescence 
%do small Rois 
preEventWin=-5; postEventWin=-3; 
data=BlueTrials.wheelOn.parcellsDFF((preEventWin*fsimaging+1):fsimaging*postEventWin,:,:); 
Quietdata=(reshape(data,size(data,1)*size(data,2), size(data,3)))'; 
Trials.wheelOn.NonNorm.parcellsDFF
imageName 
if ~exist('parcells','var'), load('parcells_updated121519.mat'); parcells=parcells_new; end 
parcellnames=parcells.names; 

% do big ROIs 

parcellnames=['LF','RF','LS','RS','LV','RV']; 

function makeCorrMap(data,parcellnames,imageName)
% correlation matrix 
CorrMatrix=corrcoef(data'); 
h1=figure; imagesc(CorrMatrix); caxis([-0.4 1]); colormap('jet')
xticks(1:length(parcellnames)); 
xticklabels(parcellnames); 
yticks(1:length(parcellnames)); 
yticklabels(parcellnames); 
xtickangle(90); 
saveas(h1,imageName); 
end 


% arousal
preEventWin=0; 
postEventWin=2; 
data=airpuff_dffIntp((preEventWin*uv.PSR+1):uv.PSR*postEventWin,:,:); 
Arousaldata=(reshape(data,size(data,1)*size(data,2), size(data,3)))'; 
Arousal_CorrMatrix=corrcoef(Arousaldata'); 
h2=figure; imagesc(Arousal_CorrMatrix); caxis([-0.4 1]); colormap('jet')
xticks(1:length(parcells.names)); 
xticklabels(parcells.names); 
yticks(1:length(parcells.names)); 
yticklabels(parcells.names); 
xtickangle(90);  clear data  
imageName=fullfile(folderName,'ArousalCorr.fig'); 
saveas(h2,imageName); 

% locomotion
preEventWin=0; 
postEventWin=2; 
data=wheel_dffIntp((preEventWin*uv.PSR+1):uv.PSR*postEventWin,:,:); 
Locdata=(reshape(data,size(data,1)*size(data,2), size(data,3)))'; 
Loc_CorrMatrix=corrcoef(Locdata'); 
h3=figure;imagesc(Loc_CorrMatrix); caxis([-0.4 1]); colormap('jet')
xticks(1:length(parcells.names)); 
xticklabels(parcells.names); 
yticks(1:length(parcells.names)); 
yticklabels(parcells.names); 
xtickangle(90);  clear data  
imageName=fullfile(folderName,'LocCorr.fig'); 
saveas(h3,imageName); 

%