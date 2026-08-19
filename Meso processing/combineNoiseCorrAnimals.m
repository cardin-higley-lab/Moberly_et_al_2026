function[h1,h2,h3,h4,h5,h6,h7]= combineNoiseCorrAnimals(frameStimOnset,eventName,tstamps,V1Idx,S1bIdx,M2Idx,corrMatrix_Blue,corrMatrix_Green, corrMatrix_BlueGreen,corrMatrix_diagBlueGreen)
global parcellnames
CombinedAnimals=cat(4,corrMatrix_Blue{:});
meananimals=squeeze(mean(CombinedAnimals,4));
stdanimals=squeeze(std(CombinedAnimals,0,4));
semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
[h1]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'single',tstamps); title(strcat(eventName,'-Blue'));
h2=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]); xticks(1:length(parcellnames)); xticklabels(parcellnames);xtickangle(90);
yticks(1:length(parcellnames)); yticklabels(parcellnames);title(strcat(eventName,'-Blue'));
if nargin>7
CombinedAnimals=cat(4,corrMatrix_Green{:});
meananimals=squeeze(mean(CombinedAnimals,4));
stdanimals=squeeze(std(CombinedAnimals,0,4));
semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
[h3]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'single',tstamps); title(strcat(eventName,'-Green'));
h4=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]);xticklabels(parcellnames);xtickangle(90);
yticks(1:length(parcellnames)); yticklabels(parcellnames); title(strcat(eventName,'-Green'));
CombinedAnimals=cat(4,corrMatrix_BlueGreen{:});
meananimals=squeeze(mean(CombinedAnimals,4));
stdanimals=squeeze(std(CombinedAnimals,0,4));
semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
[h5]= plotTimeTrace(meananimals,semanimals,V1Idx,S1bIdx,M2Idx,'dual',tstamps); title(strcat(eventName,'-BlueGreen'));
h6=figure;imagesc(ifisherz(meananimals(:,:,frameStimOnset)));caxis ([0 1]);xticklabels(parcellnames);xtickangle(90);
yticks(1:length(parcellnames)); yticklabels(parcellnames); title(strcat(eventName,'-BlueGreen'));
CombinedAnimals=cat(4,corrMatrix_diagBlueGreen{:});
meananimals=squeeze(mean(CombinedAnimals,4));
stdanimals=squeeze(std(CombinedAnimals,0,4));
semanimals=stdanimals./sqrt(size(CombinedAnimals,4));
h7=figure;bar(ifisherz(meananimals(:,frameStimOnset))); hold on; 
er= errorbar(ifisherz(meananimals(:,frameStimOnset)),ifisherz(semanimals(:,frameStimOnset)));xticks(1:length(parcellnames)); xticklabels(parcellnames);xtickangle(90);er.LineStyle = 'none';
title(strcat(eventName,'-BlueGreen'));
end 
end 