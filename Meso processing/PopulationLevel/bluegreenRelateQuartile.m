function bluegreenRelateQuartile(ColorATrials,ColorA,ColorAResponseType,ColorARegion,ColorBTrials,ColorB,ColorBResponseType,ColorBRegion, metricO, uniqContrasts, postStimFrames,preStimFrames,ColorBAnalyzeFrames,figuresFolder)
%This function divides up the data in one color into four quartiles and
%plots the response in another color in those quratiles to assess the
%relationship between the two colors in visual contrast response function 
allStimColorA=[];allStimColorA1=[]; QuartileProbs=[0.5,0.5,0.5]; plotMidQuartiles=1;
%%method1: for each contrast pull trials across all animals 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       combinedColorA=cell2mat(ColorATrials(:,Contrastidx)');
       allStimColorA=cat(2,allStimColorA,(nanmean(combinedColorA(preStimFrames,:),1))); 
       allStimColorA1=cat(2,allStimColorA1,(nanmean(combinedColorA(postStimFrames,:),1)));
end 
%plot the histograms of distribution of ColorA in pre and post-stim periods
%and get corresponding quantiles 
h1=figure; subplot(3,1,1);hist(allStimColorA,20); hold on; tmp1=ylim; ymin=tmp1(1); ymax=tmp1(2); 
y = quantile(allStimColorA,QuartileProbs); 
LowerC = y(1); MidC=y(2); UpperC = y(3);plot([LowerC,LowerC],[ymin, ymax]); plot([MidC,MidC],[ymin, ymax]); plot([UpperC,UpperC],[ymin, ymax]); title(strcat('Distribution',ColorA,'PreStim-AllAnimalsTrials')); 

subplot(3,1,2);hist(allStimColorA1,20);hold on; tmp1=ylim; ymin=tmp1(1); ymax=tmp1(2); 
y = quantile(allStimColorA1,QuartileProbs); 
LowerC1 = y(1); MidC1=y(2); UpperC1 = y(3);plot([LowerC1,LowerC1],[ymin, ymax]); plot([MidC1,MidC1],[ymin, ymax]); plot([UpperC1,UpperC1],[ymin, ymax]); title(strcat('Distribution',ColorA,'PostStim-AllAnimalsTrials'));

subplot(3,1,3);allStimColorA2=[allStimColorA1,allStimColorA]; 
hist(allStimColorA2,20);hold on; tmp1=ylim; ymin=tmp1(1); ymax=tmp1(2); 
y = quantile(allStimColorA2,QuartileProbs); 
LowerC2 = y(1); MidC2=y(2); UpperC2 = y(3);plot([LowerC2,LowerC2],[ymin, ymax]); plot([MidC2,MidC2],[ymin, ymax]); plot([UpperC2,UpperC2],[ymin, ymax]); title(strcat('Distribution',ColorA,'CombinedPrePostStim-AllAnimalsTrials'));

saveas(h1,fullfile(figuresFolder,strcat('HistogramsDistributions-',ColorA,'-',ColorAResponseType,'-',ColorARegion))); 
%% for each contrast, pool trials across animals and extract Color B trials where Color A responses in the pre or post-stim period or both pre and poststim period fall within quartile ranges determined above
for i=1:length(uniqContrasts)
       %extract trial indices for high, low, mid-range(low/high) ColorA
       %responses during pre or post stim period 
       Contrastidx=uniqContrasts(i);
       combinedColorA=cell2mat(ColorATrials(:,Contrastidx)');
       preStimColorA=(nanmean(combinedColorA(preStimFrames,:),1)); 
       HighIdx=find(preStimColorA>=UpperC);
       LowIdx=find(preStimColorA<=LowerC);
       MidUIdx=find(preStimColorA>=MidC & preStimColorA<UpperC);  
       MidLIdx=find(preStimColorA<MidC & preStimColorA>LowerC);
       
       
       postStimColorA=(nanmean(combinedColorA(postStimFrames,:),1)); 
       HighIdx1=find(postStimColorA>=UpperC1);
       LowIdx1=find(postStimColorA<=LowerC1);
       MidUIdx1=find(postStimColorA>=MidC1 & postStimColorA<UpperC1);  
       MidLIdx1=find(postStimColorA<MidC1 & postStimColorA>LowerC1);
        
       %extract ColorB responses for trials with high, low ,
       %midrange(low/high) Color A responses during pre or post stim period
       combinedColorB=cell2mat(ColorBTrials(:,Contrastidx)');
       
       if strcmp(metricO,'slope') %take a slope of the trace during the time period
          for r=1:size(combinedColorB,2)
          combinedColorB=fillmissing(combinedColorB,'linear',1); 
          constants=polyfit(ColorBAnalyzeFrames',combinedColorB(ColorBAnalyzeFrames,r),1); 
          slope=constants(1);
          postStimColorB(r)=slope; 
          end 
       else %average across frames in the time period 
          postStimColorB=nanmean(combinedColorB(ColorBAnalyzeFrames,:),1); 
       end 
       High_ColorBVis{i}=postStimColorB(HighIdx);
       Low_ColorBVis{i}=postStimColorB(LowIdx); 
       MidU_ColorBVis{i}=postStimColorB(MidUIdx); 
       MidL_ColorBVis{i}=postStimColorB(MidLIdx);
       High_ColorBVis_mean(i)=nanmean(High_ColorBVis{i}); High_ColorBVis_sem(i)=nanstd(High_ColorBVis{i})./sqrt(length(High_ColorBVis{i})); 
       Low_ColorBVis_mean(i)=nanmean(Low_ColorBVis{i});Low_ColorBVis_sem(i)=nanstd(Low_ColorBVis{i})./sqrt(length(Low_ColorBVis{i})); 
       MidU_ColorBVis_mean(i)=nanmean(MidU_ColorBVis{i}); MidU_ColorBVis_sem(i)=nanstd(MidU_ColorBVis{i})./sqrt(length(MidU_ColorBVis{i})); 
       MidL_ColorBVis_mean(i)=nanmean(MidL_ColorBVis{i}); MidL_ColorBVis_sem(i)=nanstd(MidL_ColorBVis{i})./sqrt(length(MidL_ColorBVis{i})); 
       
       High_ColorBVis1{i}=postStimColorB(HighIdx1);
       Low_ColorBVis1{i}=postStimColorB(LowIdx1); 
       MidU_ColorBVis1{i}=postStimColorB(MidUIdx1); 
       MidL_ColorBVis1{i}=postStimColorB(MidLIdx1);
       High_ColorBVis_mean1(i)=nanmean(High_ColorBVis1{i}); High_ColorBVis_sem1(i)=nanstd(High_ColorBVis1{i})./sqrt(length(High_ColorBVis1{i})); 
       Low_ColorBVis_mean1(i)=nanmean(Low_ColorBVis1{i});Low_ColorBVis_sem1(i)=nanstd(Low_ColorBVis1{i})./sqrt(length(Low_ColorBVis1{i})); 
       MidU_ColorBVis_mean1(i)=nanmean(MidU_ColorBVis1{i}); MidU_ColorBVis_sem1(i)=nanstd(MidU_ColorBVis1{i})./sqrt(length(MidU_ColorBVis1{i})); 
       MidL_ColorBVis_mean1(i)=nanmean(MidL_ColorBVis1{i}); MidL_ColorBVis_sem1(i)=nanstd(MidL_ColorBVis1{i})./sqrt(length(MidL_ColorBVis1{i}));
       
       %extract trial indices where Color A responses are similar (high, low, mid-range(low/high)) in both pre and post stim period 
       %for example, if it is high in pre-stim period, it is also high in
       %post-stim period, if if is low in pre-stim period, it is also low
       %in post-stim period, to get rid of effects of changing baseline 
       HighIdx2=find(preStimColorA>=UpperC2);
       LowIdx2=find(preStimColorA<=LowerC2);
       HighIdx3=find(postStimColorA>=UpperC2);
       LowIdx3=find(postStimColorA<=LowerC2);
       MidUIdx2=find(preStimColorA>=MidC2 & preStimColorA<UpperC2);  
       MidLIdx2=find(preStimColorA<MidC2 & preStimColorA>LowerC2); 
       MidUIdx3=find(postStimColorA>=MidC2 & postStimColorA<UpperC2);  
       MidLIdx3=find(postStimColorA<MidC2 & postStimColorA>LowerC2);
                
       HighIdx4=intersect(HighIdx2,HighIdx3); 
       LowIdx4=intersect(LowIdx2,LowIdx3);
       MidUIdx4=intersect(MidUIdx2,MidUIdx3);
       MidLIdx4=intersect(MidLIdx2,MidLIdx3);
       
       High_ColorBVis2{i}=postStimColorB(HighIdx4);
       Low_ColorBVis2{i}=postStimColorB(LowIdx4); 
       MidU_ColorBVis2{i}=postStimColorB(MidUIdx4);
       MidL_ColorBVis2{i}=postStimColorB(MidLIdx4); 
       
       High_ColorBVis_mean2(i)=nanmean(High_ColorBVis2{i}); High_ColorBVis_sem2(i)=nanstd(High_ColorBVis2{i})./sqrt(length(High_ColorBVis2{i})); 
       Low_ColorBVis_mean2(i)=nanmean(Low_ColorBVis2{i}); Low_ColorBVis_sem2(i)=nanstd(Low_ColorBVis2{i})./sqrt(length(Low_ColorBVis2{i}));        
       MidU_ColorBVis_mean2(i)=nanmean(MidU_ColorBVis2{i});  MidU_ColorBVis_sem2(i)=nanstd(MidU_ColorBVis2{i})./sqrt(length(MidU_ColorBVis2{i})); 
       MidL_ColorBVis_mean2(i)=nanmean(MidL_ColorBVis2{i});MidL_ColorBVis_sem2(i)=nanstd(MidL_ColorBVis2{i})./sqrt(length(MidL_ColorBVis2{i}));
       
       
       %get mean Color A activity pre and post-stim during classified
       %high and low  trials for sanity check to make sure they are similar 
       High_ColorAVis1{i}=preStimColorA(HighIdx4);
       Low_ColorAVis1{i}=preStimColorA(LowIdx4);      
       High_ColorAVis_mean1(i)=nanmean(High_ColorAVis1{i}); High_ColorAVis_sem1(i)=nanstd(High_ColorAVis1{i})./sqrt(length(High_ColorAVis1{i})); 
       Low_ColorAVis_mean1(i)=nanmean(Low_ColorAVis1{i});Low_ColorAVis_sem1(i)=nanstd(Low_ColorAVis1{i})./sqrt(length(Low_ColorAVis1{i})); 
       
       High_ColorAVis2{i}=postStimColorA(HighIdx4);
       Low_ColorAVis2{i}=postStimColorA(LowIdx4);      
       High_ColorAVis_mean2(i)=nanmean(High_ColorAVis2{i});High_ColorAVis_sem2(i)=nanstd(High_ColorAVis2{i})./sqrt(length(High_ColorAVis2{i}));  
       Low_ColorAVis_mean2(i)=nanmean(Low_ColorAVis2{i});Low_ColorAVis_sem2(i)=nanstd(Low_ColorAVis2{i})./sqrt(length(Low_ColorAVis2{i})); 
       
       %plot raw traces for high or low trials in pre/post-stim periods or high/high low/low trials in both colors 
       colorB_high{i}=combinedColorB(:,HighIdx); tmp_mean=nanmean(colorB_high{i},2);tmp_sem=nanstd(colorB_high{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorB_low{i}=combinedColorB(:,LowIdx); tmp_mean1=nanmean(colorB_low{i},2);tmp_sem1=nanstd(colorB_low{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorB_high1{i}=combinedColorB(:,HighIdx1);tmp_mean2=nanmean(colorB_high1{i},2);tmp_sem2=nanstd(colorB_high1{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorB_low1{i}=combinedColorB(:,LowIdx1); tmp_mean3=nanmean(colorB_low1{i},2);tmp_sem3=nanstd(colorB_low1{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorB_high2{i}=combinedColorB(:,HighIdx4);tmp_mean4=nanmean(colorB_high2{i},2);tmp_sem4=nanstd(colorB_high2{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorB_low2{i}=combinedColorB(:,LowIdx4); tmp_mean5=nanmean(colorB_low2{i},2);tmp_sem5=nanstd(colorB_low2{i},0,2)./sqrt(size(colorB_high{i},2)); 
       
       hx(i)=figure; subplot(3,1,1); r1=plot(tmp_mean); hold on; r2=plot(tmp_mean1); legend([r1 r2],[{'High','Low'}]); title('PreBlueHighLow'); xlabel('Time'); ylabel('DFF'); 
       subplot(3,1,2); r1=plot(tmp_mean2); hold on; r2=plot(tmp_mean3); legend([r1 r2],[{'High','Low'}]); title('PostBlueHighLow'); xlabel('Time'); ylabel('DFF'); 
       subplot(3,1,3); r1=plot(tmp_mean4); hold on; r2=plot(tmp_mean5); legend([r1 r2],[{'High','Low'}]);title('Pre&PostBlueHighLow');xlabel('Time'); ylabel('DFF'); 
       suptitle(strcat('GreenResponse-Contrast',num2str(Contrastidx),'%')); 
       
            
       colorA_high{i}=combinedColorA(:,HighIdx); tmp_mean6=nanmean(colorA_high{i},2);tmp_sem6=nanstd(colorA_high{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorA_low{i}=combinedColorA(:,LowIdx); tmp_mean7=nanmean(colorA_low{i},2);tmp_sem7=nanstd(colorA_low{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorA_high1{i}=combinedColorA(:,HighIdx1);tmp_mean8=nanmean(colorA_high1{i},2);tmp_sem8=nanstd(colorA_high1{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorA_low1{i}=combinedColorA(:,LowIdx1); tmp_mean9=nanmean(colorA_low1{i},2);tmp_sem9=nanstd(colorA_low1{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorA_high2{i}=combinedColorA(:,HighIdx4);tmp_mean10=nanmean(colorA_high2{i},2);tmp_sem10=nanstd(colorA_high2{i},0,2)./sqrt(size(colorB_high{i},2)); 
       colorA_low2{i}=combinedColorA(:,LowIdx4); tmp_mean11=nanmean(colorA_low2{i},2);tmp_sem11=nanstd(colorA_low2{i},0,2)./sqrt(size(colorB_high{i},2)); 
       
       hx1(i)=figure; subplot(3,1,1); r1=plot(tmp_mean6); hold on; r2=plot(tmp_mean7); legend([r1 r2],[{'High','Low'}]); title('PreBlueHighLow'); xlabel('Time'); ylabel('DFF'); 
       subplot(3,1,2); r1=plot(tmp_mean8); hold on; r2=plot(tmp_mean9); legend([r1 r2],[{'High','Low'}]); title('PostBlueHighLow'); xlabel('Time'); ylabel('DFF'); 
       subplot(3,1,3); r1=plot(tmp_mean10); hold on; r2=plot(tmp_mean11); legend([r1 r2],[{'High','Low'}]);title('Pre&PostBlueHighLow');xlabel('Time'); ylabel('DFF'); 
       suptitle(strcat('BlueResponse-Contrast',num2str(Contrastidx),'%')); 
       
end 

%plot visual ColorB activity during high,low, midrange(high/low) ColorA trials
h2=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean,High_ColorBVis_sem);hold on; 
if plotMidQuartiles==1, errorbar(log(uniqContrasts),MidU_ColorBVis_mean,MidU_ColorBVis_sem);errorbar(log(uniqContrasts),MidL_ColorBVis_mean,MidL_ColorBVis_sem); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean,Low_ColorBVis_sem);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PreStim',ColorA, 'Response in',ColorB)); 

h3=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean1,High_ColorBVis_sem1);hold on;
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean1,MidU_ColorBVis_sem1);errorbar(log(uniqContrasts),MidL_ColorBVis_mean1,MidL_ColorBVis_sem1); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean1,Low_ColorBVis_sem1);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PostStim',ColorA, 'Response in',ColorB)); 

h4=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean2,High_ColorBVis_sem2);hold on; 
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean2,MidU_ColorBVis_sem2);errorbar(log(uniqContrasts),MidL_ColorBVis_mean2,MidL_ColorBVis_sem2);end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean2,Low_ColorBVis_sem2);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('Pre&PostStim',ColorA, 'Response in',ColorB)); 

saveas(h2,fullfile(figuresFolder,strcat('PreStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion)));
saveas(h3,fullfile(figuresFolder,strcat('PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion)));
saveas(h4,fullfile(figuresFolder,strcat('Pre&PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion)));
%plot ColorA activity for trials where pre and post stim Color A activity are
%classified as both high or both low (for sanity check)
h5= figure; subplot(2,1,1), errorbar(log(uniqContrasts),High_ColorAVis_mean1,High_ColorAVis_sem1);hold on; errorbar(log(uniqContrasts),High_ColorAVis_mean2,High_ColorAVis_sem2);
legend('PreStim','PostStim'); ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('High',ColorA,ColorARegion)); 
subplot(2,1,2), errorbar(log(uniqContrasts),Low_ColorAVis_mean1,Low_ColorAVis_sem1);hold on; errorbar(log(uniqContrasts), Low_ColorAVis_mean2,Low_ColorAVis_sem2);legend('PreStim','PostStim');
ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('Low',ColorA,ColorARegion)); 
saveas(h5,fullfile(figuresFolder,strcat('CheckPrePostStim',ColorA,'-',ColorAResponseType,'-',ColorARegion)));

%% method 2: use distributions of trials pooled acrosss animals but calculate the mean within each animal before doing population summary
for k=1:size(ColorATrials,1) % for each mouse
for i=1:length(uniqContrasts) %for each contrast 
       %extract trial indices for high, low, mid-range(low/high) ColorA
       %responses during pre or post stim period 
       Contrastidx=uniqContrasts(i);
       combinedColorA_an=cell2mat(ColorATrials(k,Contrastidx)');
       preStimColorA=(nanmean(combinedColorA_an(preStimFrames,:),1)); 
       HighIdx=find(preStimColorA>=UpperC);
       LowIdx=find(preStimColorA<=LowerC);
       MidUIdx=find(preStimColorA>=MidC & preStimColorA<UpperC);  
       MidLIdx=find(preStimColorA<MidC & preStimColorA>LowerC); 
       postStimColorA=(nanmean(combinedColorA_an(postStimFrames,:),1)); 
       HighIdx1=find(postStimColorA>=UpperC1);
       LowIdx1=find(postStimColorA<=LowerC1);
       MidUIdx1=find(postStimColorA>=MidC1 & postStimColorA<UpperC1);  
       MidLIdx1=find(postStimColorA<MidC1 & postStimColorA>LowerC1);
        
       %extract ColorB responses for trials with high, low ,
       %midrange(low/high) Color A responses during pre or post stim period
       combinedColorB_an=cell2mat(ColorBTrials(k,Contrastidx)');
       if strcmp(metricO,'slope') %take a slope of the trace during the time period
          for r=1:size(combinedColorB_an,2)
           combinedColorB_an=fillmissing(combinedColorB_an,'linear',1); 
          constants=polyfit(ColorBAnalyzeFrames',combinedColorB_an(ColorBAnalyzeFrames,r),1); 
          slope=constants(1);
          postStimColorB(r)=slope; 
          end 
       else %average across frames in the time period 
          postStimColorB=nanmean(combinedColorB_an(ColorBAnalyzeFrames,:),1); 
       end 
       
       High_an_ColorBVis{i,k}=postStimColorB(HighIdx);
       Low_an_ColorBVis{i,k}=postStimColorB(LowIdx); 
       MidU_an_ColorBVis{i,k}=postStimColorB(MidUIdx); 
       MidL_an_ColorBVis{i,k}=postStimColorB(MidLIdx);
       High_an_ColorBVis_mean(i,k)=nanmean(High_an_ColorBVis{i,k}); 
       Low_an_ColorBVis_mean(i,k)=nanmean(Low_an_ColorBVis{i,k});
       MidU_an_ColorBVis_mean(i,k)=nanmean(MidU_an_ColorBVis{i,k}); 
       MidL_an_ColorBVis_mean(i,k)=nanmean(MidL_an_ColorBVis{i,k});
       
       High_an_ColorBVis1{i,k}=postStimColorB(HighIdx1);
       Low_an_ColorBVis1{i,k}=postStimColorB(LowIdx1); 
       MidU_an_ColorBVis1{i,k}=postStimColorB(MidUIdx1); 
       MidL_an_ColorBVis1{i,k}=postStimColorB(MidLIdx1);
       High_an_ColorBVis_mean1(i,k)=nanmean(High_an_ColorBVis1{i,k}); 
       Low_an_ColorBVis_mean1(i,k)=nanmean(Low_an_ColorBVis1{i,k});
       MidU_an_ColorBVis_mean1(i,k)=nanmean(MidU_an_ColorBVis1{i,k});  
       MidL_an_ColorBVis_mean1(i,k)=nanmean(MidL_an_ColorBVis1{i,k});
       
       %extract trial indices where Color A responses are similar (high, low, mid-range(low/high)) in both pre and post stim period 
       %for example, if it is high in pre-stim period, it is also high in
       %post-stim period, if if is low in pre-stim period, it is also low
       %in post-stim period, to get rid of effects of changing baseline 
       HighIdx2=find(preStimColorA>=UpperC2);
       LowIdx2=find(preStimColorA<=LowerC2);
       HighIdx3=find(postStimColorA>=UpperC2);
       LowIdx3=find(postStimColorA<=LowerC2);
       MidUIdx2=find(preStimColorA>=MidC2 & preStimColorA<UpperC2);  
       MidLIdx2=find(preStimColorA<MidC2 & preStimColorA>LowerC2); 
       MidUIdx3=find(postStimColorA>=MidC2 & postStimColorA<UpperC2);  
       MidLIdx3=find(postStimColorA<MidC2 & postStimColorA>LowerC2);
                
       HighIdx4=intersect(HighIdx2,HighIdx3); 
       LowIdx4=intersect(LowIdx2,LowIdx3);
       MidUIdx4=intersect(MidUIdx2,MidUIdx3);
       MidLIdx4=intersect(MidLIdx2,MidLIdx3);
       
       High_an_ColorBVis2{i,k}=postStimColorB(HighIdx4);
       Low_an_ColorBVis2{i,k}=postStimColorB(LowIdx4); 
       MidU_an_ColorBVis2{i,k}=postStimColorB(MidUIdx4);
       MidL_an_ColorBVis2{i,k}=postStimColorB(MidLIdx4); 
       
       High_an_ColorBVis_mean2(i,k)=nanmean(High_an_ColorBVis2{i,k}); 
       Low_an_ColorBVis_mean2(i,k)=nanmean(Low_an_ColorBVis2{i,k});   
       MidU_an_ColorBVis_mean2(i,k)=nanmean(MidU_an_ColorBVis2{i,k});  
       MidL_an_ColorBVis_mean2(i,k)=nanmean(MidL_an_ColorBVis2{i,k});
       
       
       %get mean Color A activity pre and post-stim during classified
       %high and low  trials for sanity check to make sure they are similar 
       High_an_ColorAVis1{i,k}=preStimColorA(HighIdx4);
       Low_an_ColorAVis1{i,k}=preStimColorA(LowIdx4);      
       High_an_ColorAVis_mean1(i,k)=nanmean(High_an_ColorAVis1{i,k});
       Low_an_ColorAVis_mean1(i,k)=nanmean(Low_an_ColorAVis1{i,k});
       
       High_an_ColorAVis2{i,k}=postStimColorA(HighIdx4);
       Low_an_ColorAVis2{i,k}=postStimColorA(LowIdx4);      
       High_an_ColorAVis_mean2(i,k)=nanmean(High_an_ColorAVis2{i,k});  
       Low_an_ColorAVis_mean2(i,k)=nanmean(Low_an_ColorAVis2{i,k});
       
       
end 
end 
% combine data across animals and get statistics 
 High_ColorBVis_mean_animals=nanmean(High_an_ColorBVis_mean,2); High_ColorBVis_sem_animals=nanstd(High_an_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean_animals=nanmean(Low_an_ColorBVis_mean,2); Low_ColorBVis_sem_animals=nanstd(Low_an_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean_animals=nanmean(MidU_an_ColorBVis_mean,2); MidU_ColorBVis_sem_animals=nanstd(MidU_an_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean_animals=nanmean(MidL_an_ColorBVis_mean,2); MidL_ColorBVis_sem_animals=nanstd(MidL_an_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1));
 
 High_ColorBVis_mean1_animals=nanmean(High_an_ColorBVis_mean1,2); High_ColorBVis_sem1_animals=nanstd(High_an_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean1_animals=nanmean(Low_an_ColorBVis_mean1,2); Low_ColorBVis_sem1_animals=nanstd(Low_an_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean1_animals=nanmean(MidU_an_ColorBVis_mean1,2); MidU_ColorBVis_sem1_animals=nanstd(MidU_an_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean1_animals=nanmean(MidL_an_ColorBVis_mean1,2); MidL_ColorBVis_sem1_animals=nanstd(MidL_an_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 
 High_ColorBVis_mean2_animals=nanmean(High_an_ColorBVis_mean2,2); High_ColorBVis_sem2_animals=nanstd(High_an_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean2_animals=nanmean(Low_an_ColorBVis_mean2,2); Low_ColorBVis_sem2_animals=nanstd(Low_an_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean2_animals=nanmean(MidU_an_ColorBVis_mean2,2); MidU_ColorBVis_sem2_animals=nanstd(MidU_an_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean2_animals=nanmean(MidL_an_ColorBVis_mean2,2); MidL_ColorBVis_sem2_animals=nanstd(MidL_an_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 
 High_ColorAVis_mean1_animals=nanmean(High_an_ColorAVis_mean1,2);  High_ColorAVis_sem1_animals=nanstd(High_an_ColorAVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorAVis_mean1_animals=nanmean(Low_an_ColorAVis_mean1,2); Low_ColorAVis_sem1_animals=nanstd(Low_an_ColorAVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 High_ColorAVis_mean2_animals=nanmean(High_an_ColorAVis_mean2,2);  High_ColorAVis_sem2_animals=nanstd(High_an_ColorAVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorAVis_mean2_animals=nanmean(Low_an_ColorAVis_mean2,2);  Low_ColorAVis_sem2_animals=nanstd(Low_an_ColorAVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 
 %plot visual ColorB activity during high,low, midrange(high/low) ColorA trials
h6=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean_animals,High_ColorBVis_sem_animals);hold on; 
if plotMidQuartiles==1, errorbar(log(uniqContrasts),MidU_ColorBVis_mean_animals,MidU_ColorBVis_sem_animals);errorbar(log(uniqContrasts),MidL_ColorBVis_mean_animals,MidL_ColorBVis_sem_animals); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean_animals,Low_ColorBVis_sem_animals);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PreStim',ColorA, 'Response in',ColorB,'Animals')); 

h7=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean1_animals,High_ColorBVis_sem1_animals);hold on;
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean1_animals,MidU_ColorBVis_sem1_animals);errorbar(log(uniqContrasts),MidL_ColorBVis_mean1_animals,MidL_ColorBVis_sem1_animals); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean1_animals,Low_ColorBVis_sem1_animals);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PostStim',ColorA, 'Response in',ColorB,'Animals')); 

h8=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean2_animals,High_ColorBVis_sem2_animals);hold on; 
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean2_animals,MidU_ColorBVis_sem2_animals);errorbar(log(uniqContrasts),MidL_ColorBVis_mean2_animals,MidL_ColorBVis_sem2_animals);end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean2_animals,Low_ColorBVis_sem2_animals);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('Pre&PostStim',ColorA, 'Response in',ColorB,'Animals')); 

saveas(h6,fullfile(figuresFolder,strcat('PreStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'Animals')));
saveas(h7,fullfile(figuresFolder,strcat('PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'Animals')));
saveas(h8,fullfile(figuresFolder,strcat('Pre&PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'Animals')));
%plot ColorA activity for trials where pre and post stim Color A activity are
%classified as both high or both low (for sanity check)
h9= figure; subplot(2,1,1), errorbar(log(uniqContrasts),High_ColorAVis_mean1_animals,High_ColorAVis_sem1_animals);hold on; errorbar(log(uniqContrasts),High_ColorAVis_mean2_animals,High_ColorAVis_sem2_animals);
legend('PreStim','PostStim'); ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('High',ColorA,ColorARegion,'Animals')); 
subplot(2,1,2), errorbar(log(uniqContrasts),Low_ColorAVis_mean1_animals,Low_ColorAVis_sem1_animals);hold on; errorbar(log(uniqContrasts), Low_ColorAVis_mean2_animals,Low_ColorAVis_sem2_animals);legend('PreStim','PostStim');
ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('Low',ColorA,ColorARegion,'Animals')); 
saveas(h9,fullfile(figuresFolder,strcat('CheckPrePostStim',ColorA,'-',ColorAResponseType,'-',ColorARegion,'Animals')));
%% method 3: use distributions of trials within each animal individually and calculate the mean within each animal before doing population summary 
for k=1:size(ColorATrials,1) % for each mouse
allStimColorA=[];allStimColorA1=[];
%get distributions of ColorA for all trials within each mouse 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       combinedColorA=cell2mat(ColorATrials(k,Contrastidx)');
       allStimColorA=cat(2,allStimColorA,(nanmean(combinedColorA(preStimFrames,:),1))); 
       allStimColorA1=cat(2,allStimColorA1,(nanmean(combinedColorA(postStimFrames,:),1)));
end     
y = quantile(allStimColorA,QuartileProbs); 
LowerC = y(1); MidC=y(2); UpperC = y(3);
y = quantile(allStimColorA1,QuartileProbs); 
LowerC1 = y(1); MidC1=y(2); UpperC1 = y(3);
allStimColorA2=[allStimColorA1,allStimColorA]; 
y = quantile(allStimColorA2,QuartileProbs); 
LowerC2 = y(1); MidC2=y(2); UpperC2 = y(3);
for i=1:length(uniqContrasts) %for each contrast 
       %extract trial indices for high, low, mid-range(low/high) ColorA
       %responses during pre or post stim period 
       Contrastidx=uniqContrasts(i);
       combinedColorA_an=cell2mat(ColorATrials(k,Contrastidx)');
       preStimColorA=(nanmean(combinedColorA_an(preStimFrames,:),1)); 
       HighIdx=find(preStimColorA>=UpperC);
       LowIdx=find(preStimColorA<=LowerC);
       MidUIdx=find(preStimColorA>=MidC & preStimColorA<UpperC);  
       MidLIdx=find(preStimColorA<MidC & preStimColorA>LowerC); 
       postStimColorA=(nanmean(combinedColorA_an(postStimFrames,:),1)); 
       HighIdx1=find(postStimColorA>=UpperC1);
       LowIdx1=find(postStimColorA<=LowerC1);
       MidUIdx1=find(postStimColorA>=MidC1 & postStimColorA<UpperC1);  
       MidLIdx1=find(postStimColorA<MidC1 & postStimColorA>LowerC1);
        
       %extract ColorB responses for trials with high, low ,
       %midrange(low/high) Color A responses during pre or post stim period
       combinedColorB_an1=cell2mat(ColorBTrials(k,Contrastidx)');
       if strcmp(metricO,'slope') %take a slope of the trace during the time period
           combinedColorB_an1=fillmissing(combinedColorB_an1,'linear',1); 
          for r=1:size(combinedColorB_an1,2)
          constants=polyfit(ColorBAnalyzeFrames',combinedColorB_an1(ColorBAnalyzeFrames,r),1); 
          slope=constants(1);
          postStimColorB(r)=slope; 
          end 
       else %average across frames in the time period 
          postStimColorB=nanmean(combinedColorB_an1(ColorBAnalyzeFrames,:),1); 
       end  
       High_an1_ColorBVis{i,k}=postStimColorB(HighIdx);
       Low_an1_ColorBVis{i,k}=postStimColorB(LowIdx); 
       MidU_an1_ColorBVis{i,k}=postStimColorB(MidUIdx); 
       MidL_an1_ColorBVis{i,k}=postStimColorB(MidLIdx);
       High_an1_ColorBVis_mean(i,k)=nanmean(High_an1_ColorBVis{i,k}); 
       Low_an1_ColorBVis_mean(i,k)=nanmean(Low_an1_ColorBVis{i,k});
       MidU_an1_ColorBVis_mean(i,k)=nanmean(MidU_an1_ColorBVis{i,k}); 
       MidL_an1_ColorBVis_mean(i,k)=nanmean(MidL_an1_ColorBVis{i,k});
       
       High_an1_ColorBVis1{i,k}=postStimColorB(HighIdx1);
       Low_an1_ColorBVis1{i,k}=postStimColorB(LowIdx1); 
       MidU_an1_ColorBVis1{i,k}=postStimColorB(MidUIdx1); 
       MidL_an1_ColorBVis1{i,k}=postStimColorB(MidLIdx1);
       High_an1_ColorBVis_mean1(i,k)=nanmean(High_an1_ColorBVis1{i,k}); 
       Low_an1_ColorBVis_mean1(i,k)=nanmean(Low_an1_ColorBVis1{i,k});
       MidU_an1_ColorBVis_mean1(i,k)=nanmean(MidU_an1_ColorBVis1{i,k});  
       MidL_an1_ColorBVis_mean1(i,k)=nanmean(MidL_an1_ColorBVis1{i,k});
       
       %extract trial indices where Color A responses are similar (high, low, mid-range(low/high)) in both pre and post stim period 
       %for example, if it is high in pre-stim period, it is also high in
       %post-stim period, if if is low in pre-stim period, it is also low
       %in post-stim period, to get rid of effects of changing baseline 
       HighIdx2=find(preStimColorA>=UpperC2);
       LowIdx2=find(preStimColorA<=LowerC2);
       HighIdx3=find(postStimColorA>=UpperC2);
       LowIdx3=find(postStimColorA<=LowerC2);
       MidUIdx2=find(preStimColorA>=MidC2 & preStimColorA<UpperC2);  
       MidLIdx2=find(preStimColorA<MidC2 & preStimColorA>LowerC2); 
       MidUIdx3=find(postStimColorA>=MidC2 & postStimColorA<UpperC2);  
       MidLIdx3=find(postStimColorA<MidC2 & postStimColorA>LowerC2);
                
       HighIdx4=intersect(HighIdx2,HighIdx3); 
       LowIdx4=intersect(LowIdx2,LowIdx3);
       MidUIdx4=intersect(MidUIdx2,MidUIdx3);
       MidLIdx4=intersect(MidLIdx2,MidLIdx3);
       
       High_an1_ColorBVis2{i,k}=postStimColorB(HighIdx4);
       Low_an1_ColorBVis2{i,k}=postStimColorB(LowIdx4); 
       MidU_an1_ColorBVis2{i,k}=postStimColorB(MidUIdx4);
       MidL_an1_ColorBVis2{i,k}=postStimColorB(MidLIdx4); 
       
       High_an1_ColorBVis_mean2(i,k)=nanmean(High_an1_ColorBVis2{i,k}); 
       Low_an1_ColorBVis_mean2(i,k)=nanmean(Low_an1_ColorBVis2{i,k});   
       MidU_an1_ColorBVis_mean2(i,k)=nanmean(MidU_an1_ColorBVis2{i,k});  
       MidL_an1_ColorBVis_mean2(i,k)=nanmean(MidL_an1_ColorBVis2{i,k});
       
       
       %get mean Color A activity pre and post-stim during classified
       %high and low  trials for sanity check to make sure they are similar 
       High_an1_ColorAVis1{i,k}=preStimColorA(HighIdx4);
       Low_an1_ColorAVis1{i,k}=preStimColorA(LowIdx4);      
       High_an1_ColorAVis_mean1(i,k)=nanmean(High_an1_ColorAVis1{i,k});
       Low_an1_ColorAVis_mean1(i,k)=nanmean(Low_an1_ColorAVis1{i,k});
       
       High_an1_ColorAVis2{i,k}=postStimColorA(HighIdx4);
       Low_an1_ColorAVis2{i,k}=postStimColorA(LowIdx4);      
       High_an1_ColorAVis_mean2(i,k)=nanmean(High_an1_ColorAVis2{i,k});  
       Low_an1_ColorAVis_mean2(i,k)=nanmean(Low_an1_ColorAVis2{i,k});
       
       
end 
end 

% combine data across animals and get statistics 
 High_ColorBVis_mean_animalsMeth2=nanmean(High_an1_ColorBVis_mean,2); High_ColorBVis_sem_animalsMeth2=nanstd(High_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean_animalsMeth2=nanmean(Low_an1_ColorBVis_mean,2); Low_ColorBVis_sem_animalsMeth2=nanstd(Low_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean_animalsMeth2=nanmean(MidU_an1_ColorBVis_mean,2); MidU_ColorBVis_sem_animalsMeth2=nanstd(MidU_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean_animalsMeth2=nanmean(MidL_an1_ColorBVis_mean,2); MidL_ColorBVis_sem_animalsMeth2=nanstd(MidL_an1_ColorBVis_mean,0,2)./sqrt(size(ColorATrials,1));
 
 High_ColorBVis_mean1_animalsMeth2=nanmean(High_an1_ColorBVis_mean1,2); High_ColorBVis_sem1_animalsMeth2=nanstd(High_an1_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean1_animalsMeth2=nanmean(Low_an1_ColorBVis_mean1,2); Low_ColorBVis_sem1_animalsMeth2=nanstd(Low_an1_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean1_animalsMeth2=nanmean(MidU_an1_ColorBVis_mean1,2); MidU_ColorBVis_sem1_animalsMeth2=nanstd(MidU_an1_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean1_animalsMeth2=nanmean(MidL_an1_ColorBVis_mean1,2); MidL_ColorBVis_sem1_animalsMeth2=nanstd(MidL_an1_ColorBVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 
 High_ColorBVis_mean2_animalsMeth2=nanmean(High_an1_ColorBVis_mean2,2); High_ColorBVis_sem2_animalsMeth2=nanstd(High_an1_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorBVis_mean2_animalsMeth2=nanmean(Low_an1_ColorBVis_mean2,2); Low_ColorBVis_sem2_animalsMeth2=nanstd(Low_an1_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 MidU_ColorBVis_mean2_animalsMeth2=nanmean(MidU_an1_ColorBVis_mean2,2); MidU_ColorBVis_sem2_animalsMeth2=nanstd(MidU_an1_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 MidL_ColorBVis_mean2_animalsMeth2=nanmean(MidL_an1_ColorBVis_mean2,2); MidL_ColorBVis_sem2_animalsMeth2=nanstd(MidL_an1_ColorBVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 
 High_ColorAVis_mean1_animalsMeth2=nanmean(High_an1_ColorAVis_mean1,2);  High_ColorAVis_sem1_animalsMeth2=nanstd(High_an1_ColorAVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorAVis_mean1_animalsMeth2=nanmean(Low_an1_ColorAVis_mean1,2); Low_ColorAVis_sem1_animalsMeth2=nanstd(Low_an1_ColorAVis_mean1,0,2)./sqrt(size(ColorATrials,1)); 
 High_ColorAVis_mean2_animalsMeth2=nanmean(High_an1_ColorAVis_mean2,2);  High_ColorAVis_sem2_animalsMeth2=nanstd(High_an1_ColorAVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 Low_ColorAVis_mean2_animalsMeth2=nanmean(Low_an1_ColorAVis_mean2,2);  Low_ColorAVis_sem2_animalsMeth2=nanstd(Low_an1_ColorAVis_mean2,0,2)./sqrt(size(ColorATrials,1)); 
 
 %plot visual ColorB activity during high,low, midrange(high/low) ColorA trials
h10=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean_animalsMeth2,High_ColorBVis_sem_animalsMeth2);hold on; 
if plotMidQuartiles==1, errorbar(log(uniqContrasts),MidU_ColorBVis_mean_animalsMeth2,MidU_ColorBVis_sem_animalsMeth2);errorbar(log(uniqContrasts),MidL_ColorBVis_mean_animalsMeth2,MidL_ColorBVis_sem_animalsMeth2); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean_animalsMeth2,Low_ColorBVis_sem_animalsMeth2);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PreStim',ColorA, 'Response in',ColorB,'AnimalsMeth2')); 

h11=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean1_animalsMeth2,High_ColorBVis_sem1_animalsMeth2);hold on;
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean1_animalsMeth2,MidU_ColorBVis_sem1_animalsMeth2);errorbar(log(uniqContrasts),MidL_ColorBVis_mean1_animalsMeth2,MidL_ColorBVis_sem1_animalsMeth2); end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean1_animalsMeth2,Low_ColorBVis_sem1_animalsMeth2);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('PostStim',ColorA, 'Response in',ColorB,'AnimalsMeth2')); 

h12=figure;errorbar(log(uniqContrasts),High_ColorBVis_mean2_animalsMeth2,High_ColorBVis_sem2_animalsMeth2);hold on; 
if plotMidQuartiles==1,errorbar(log(uniqContrasts),MidU_ColorBVis_mean2_animalsMeth2,MidU_ColorBVis_sem2_animalsMeth2);errorbar(log(uniqContrasts),MidL_ColorBVis_mean2_animalsMeth2,MidL_ColorBVis_sem2_animalsMeth2);end 
errorbar(log(uniqContrasts),Low_ColorBVis_mean2_animalsMeth2,Low_ColorBVis_sem2_animalsMeth2);
legend(strcat('High',ColorA,ColorARegion), strcat('MidHigh',ColorA,ColorARegion),strcat('MidLow',ColorA,ColorARegion),strcat('Low',ColorA,ColorARegion)); 
xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));xlabel('Contrast(%)'); ylabel(ColorBResponseType); title(strcat('Pre&PostStim',ColorA, 'Response in',ColorB,'AnimalsMeth2')); 

saveas(h10,fullfile(figuresFolder,strcat('PreStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'AnimalsMeth2')));
saveas(h11,fullfile(figuresFolder,strcat('PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'AnimalsMeth2')));
saveas(h12,fullfile(figuresFolder,strcat('Pre&PostStimHighLow',ColorA,'-',ColorAResponseType,'-',ColorARegion,'-Response',ColorB,'-',ColorBResponseType,'-',ColorBRegion,'AnimalsMeth2')));
%plot ColorA activity for trials where pre and post stim Color A activity are
%classified as both high or both low (for sanity check)
h13= figure; subplot(2,1,1), errorbar(log(uniqContrasts),High_ColorAVis_mean1_animalsMeth2,High_ColorAVis_sem1_animalsMeth2);hold on; errorbar(log(uniqContrasts),High_ColorAVis_mean2_animalsMeth2,High_ColorAVis_sem2_animalsMeth2);
legend('PreStim','PostStim'); ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('High',ColorA,ColorARegion,'AnimalsMeth2')); 
subplot(2,1,2), errorbar(log(uniqContrasts),Low_ColorAVis_mean1_animalsMeth2,Low_ColorAVis_sem1_animalsMeth2);hold on; errorbar(log(uniqContrasts), Low_ColorAVis_mean2_animalsMeth2,Low_ColorAVis_sem2_animalsMeth2);legend('PreStim','PostStim');
ylabel(ColorAResponseType); xticks(log(uniqContrasts));xticklabels(num2cell(uniqContrasts));title(strcat('Low',ColorA,ColorARegion,'AnimalsMeth2')); 
saveas(h13,fullfile(figuresFolder,strcat('CheckPrePostStim',ColorA,'-',ColorAResponseType,'-',ColorARegion,'AnimalsMeth2')));