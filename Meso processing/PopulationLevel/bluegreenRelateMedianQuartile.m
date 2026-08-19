function[output]= bluegreenRelateMedianQuartile(ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder)
%This function divides up the data into two halves by median (method 1) or four halves (quartiles) based on
%mean response of ColorA in a window [preStimFrame postStimFrame]
%and examines the realtionship with response in ColorB in the postStimFrame
%window 
QuartileProbs=[0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1];

for k=1:size(ColorATrials,1) % for each mouse
allStimColorA=[];
%get distributions of ColorA for all trials (all contrasts) within each mouse 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       combinedColorA=cell2mat(ColorATrials(k,Contrastidx)');
       allStimColorA=cat(2,allStimColorA,(nanmean(combinedColorA([preStimFrames,postStimFrames],:),1)));% take the mean in the pre and post stim window
end 
y = quantile(allStimColorA,QuartileProbs); 
for i=1:length(uniqContrasts) %for each contrast 
       %extract trial indices for high, low, mid-range(low/high) ColorA
       %responses during pre or post stim period 
       Contrastidx=uniqContrasts(i);
       combinedColorA_an=cell2mat(ColorATrials(k,Contrastidx)');
      
       meanStimColorA=(nanmean(combinedColorA_an([preStimFrames,postStimFrames],:),1));
       
       %extract ColorB responses for trials with high/low Color A response 
       combinedColorB_an1=cell2mat(ColorBTrials(k,Contrastidx)');
       meanStimColorB=nanmean(combinedColorB_an1(ColorBAnalyzeFrames,:),1); 
       
       %for each quaritle prob
           for r=1:length(y)-1
               RangeIdx{r}=find(meanStimColorA>=y(r) & meanStimColorA<y(r+1));
               ColorBVis{i,k,r}=meanStimColorB(RangeIdx{r}); 
               ColorBVis_mean(i,k,r)=nanmean(ColorBVis{i,k,r}); 
               
           end        

end 
end 
output=ColorBVis_mean; 
