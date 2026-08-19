function[h,output,output_full]= bluegreenRelateMedian(methodDesc,ColorATrials,ColorA,ColorARegion,ColorBTrials,ColorB,uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames)
%This function divides up data into two halves by median (method 1) or four halves (quartiles) based on
%mean response of ColorA in a window [preStimFrame postStimFrame]
%and examines the relationship of ColorA level with response in ColorB in
%the ColorBAnalyzeFrames window 
%% input 
%methodDesc:'median' or 'quartile';
%ColorA/ColorB:color names (e.g.'blue', or 'green')
%ColorATrials/ColorBTrials: data for each color as time X trials; 
%uniqContrasts:visual contrasts 
%preStimFrames: window pre visual stimulus 
%postStimFrames: window post visual stimulus 
%ColorBAnalyzeFrames: window for analyzing ColorB data 
%% output 
%h: output figure;
%output:averaged output for high/low grabs trials 
%ouput: non-averaged output for high/low grabs trials 
%%
QuartileProbs=[0.25,0.5,0.75];
if strcmp(methodDesc,'median'),method=1;elseif strcmp(methodDesc,'quartile'),method=2;end
%% do analysis within each animal and average across animals to get population summary 
for k=1:size(ColorATrials,1) % for each mouse
allStimColorA=[];
%get a distribution of ColorA (as mean response in the window [preStimFrame postStimFrame]) for all trials (all contrasts) within each mouse 
for i=1:length(uniqContrasts)
       combinedColorA=cell2mat(ColorATrials(k,i)');
       allStimColorA=cat(2,allStimColorA,(nanmean(combinedColorA([preStimFrames,postStimFrames],:),1)));
end 

y = quantile(allStimColorA,QuartileProbs); 
LowerC = y(1); MidC=y(2); UpperC = y(3);

%loop through each contrast
for i=1:length(uniqContrasts) 
       %extract trial indices for high, low, mid-range(low/high) ColorA trials 
       Contrastidx=uniqContrasts(i);
       combinedColorA_an=cell2mat(ColorATrials(k,i)');
      
       meanStimColorA=(nanmean(combinedColorA_an([preStimFrames,postStimFrames],:),1)); 
       if method==1
           HighIdx=find(meanStimColorA>=MidC);%uppper half
           LowIdx=find(meanStimColorA<MidC);%lower half
       elseif method==2
           HighIdx=find(meanStimColorA>=UpperC);
           LowIdx=find(meanStimColorA<=LowerC);
           MidUIdx=find(meanStimColorA>=MidC & meanStimColorA<UpperC);
           MidLIdx=find(meanStimColorA<MidC & meanStimColorA>LowerC);
       end
       
       %extract ColorB responses for trials with high/low Color A response 
       combinedColorB_an1=cell2mat(ColorBTrials(k,i)');
       meanStimColorB=nanmean(combinedColorB_an1(ColorBAnalyzeFrames,:),1); 
       
       %first calculate correlation between mean ColorA response and mean
       %ColorB responses 
       tmp=corr(meanStimColorA',meanStimColorB'); 
       %figure; scatter(meanStimColorA,meanStimColorB); title(strcat(num2str(Contrastidx),'%contrast','Corr:',num2str(tmp))); lsline; 
       
       
       High_an1_ColorBVis{i,k}=meanStimColorB(HighIdx);
       Low_an1_ColorBVis{i,k}=meanStimColorB(LowIdx); 
       High_an1_ColorBVis_mean(i,k)=nanmean(High_an1_ColorBVis{i,k}); 
       Low_an1_ColorBVis_mean(i,k)=nanmean(Low_an1_ColorBVis{i,k}); 
       
       if method ==2 
       MidU_an1_ColorBVis{i,k}=meanStimColorB(MidUIdx); 
       MidL_an1_ColorBVis{i,k}=meanStimColorB(MidLIdx);
       
       MidU_an1_ColorBVis_mean(i,k)=nanmean(MidU_an1_ColorBVis{i,k}); 
       MidL_an1_ColorBVis_mean(i,k)=nanmean(MidL_an1_ColorBVis{i,k});
       end 
       
end 
end 
output.high=High_an1_ColorBVis_mean; output.low=Low_an1_ColorBVis_mean; 
output_full.high=High_an1_ColorBVis; output_full.low=Low_an1_ColorBVis; 
if method ==2, output.midU=MidU_an1_ColorBVis_mean; output.midL=MidL_an1_ColorBVis_mean; end 
% combine data across animals and get statistics 
 High_ColorBVis_mean_animals=nanmean(High_an1_ColorBVis_mean,2); High_ColorBVis_sem_animals=nanstd(High_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean_animals=nanmean(Low_an1_ColorBVis_mean,2); Low_ColorBVis_sem_animals=nanstd(Low_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 

 if method ==2 
 MidU_ColorBVis_mean_animals=nanmean(MidU_an1_ColorBVis_mean,2); MidU_ColorBVis_sem_animals=nanstd(MidU_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean_animals=nanmean(MidL_an1_ColorBVis_mean,2); MidL_ColorBVis_sem_animals=nanstd(MidL_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1));
 end    
 

%plot visual ColorB activity during high,low, midrange(high/low) ColorA trials
h=figure;errorbar(log10(uniqContrasts),High_ColorBVis_mean_animals,High_ColorBVis_sem_animals);hold on; 
errorbar(log10(uniqContrasts),Low_ColorBVis_mean_animals,Low_ColorBVis_sem_animals);
if method  == 2
errorbar(log10(uniqContrasts),MidU_ColorBVis_mean_animals,MidU_ColorBVis_sem_animals);errorbar(log10(uniqContrasts),MidL_ColorBVis_mean_animals,MidL_ColorBVis_sem_animals); 
end 

if method ==1, legend(strcat('High',ColorA,ColorARegion), strcat('Low',ColorA,ColorARegion)); title(strcat('MeanStim',ColorA, 'Response in',ColorB,'Animals-DividedbyMedian')); end 
if method ==2, legend(strcat('High',ColorA,ColorARegion), strcat('Low',ColorA,ColorARegion),strcat('MidU',ColorA,ColorARegion),strcat('MidL',ColorA,ColorARegion)); title(strcat('MeanStim',ColorA, 'Response in',ColorB,'Animals-DividedbyQuartiles')); end 
xticks(log10(uniqContrasts));xticklabels((uniqContrasts));xlabel('Contrast(%)');   


