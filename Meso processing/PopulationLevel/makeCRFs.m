function [h1,h2,h3,h4,Data1_viscont_allAnimals,Data2_viscont_allAnimals,Data1_viscont_aveStimTrace,Data2_viscont_aveStimTrace]= makeCRFs(Data1,Data2,Data1Legend,Data2Legend,ylabelName,ylimits,params,uniqContrasts, contrastLabels)
%% This function makes contrast response functions for two data sets, data 1 and data 2 (which can be two imaging colors, blue and green) 
% and overlays the contrast response functions for the two in the same
% plots. Also makes trial averaged time traces for each contrast
%%inputs 
%Data1: first data set (e.g. RCaMP z-scored visual trial data)
%Data2: second data set (e.g. GRABs z-scored visual trial data)
%Data1Legend: legend for data set 1 (e.g.{'RCaMP'})
%Data2Legend: legend for data set 2  (e.g.{'GRABs'})
%ylabelName: ylabel name (e.g.'ZScore')
%ylimits: limits on y-axis(e.g.[0 3]); 
%params: parameters 
%uniqContrasts: unique contrasts
%contrastLabels: contrast labels for plotting 
%% outputs
%h1,h2,h3,h4: figures 
%Data1_viscont_allAnimals/Data2_viscont_allAnimals: data in the visual stim period averaged across time and across trials within an animal for all animals and contrasts 
%Data1_viscont_aveStimTrace/Data2_viscont_aveStimTrace: averaged trial time trace (averaged across all trials within an animal) for all animals and contrasts  

%initialize output variables
numContrasts=numel(uniqContrasts); 
Data1_viscont_allAnimals=nan(length(Data1{1,1}), size(Data1,1), numContrasts);
Data2_viscont_allAnimals=nan(length(Data2{1,1}), size(Data2,1), numContrasts);
Data1_viscont_aveStimTrace=nan(numContrasts,size(Data1,1));
Mean_visData1=nan(1,numContrasts);
sem_visData1=nan(1,numContrasts);
Data2_viscont_aveStimTrace=nan(size(Data2,1), numContrasts);
Mean_visData2=nan(1,numContrasts);
sem_visData2=nan(1,numContrasts);

%time frames
tstamps=((params.visPlotData(1)+1/params.fsimaging):1/params.fsimaging:(params.visPlotData(2)))'; 
startPlotRange=(params.visPlotData(1)+params.preEventWin)*params.fsimaging+1;
endPlotRange=(params.visPlotData(2)+params.preEventWin)*params.fsimaging;

%loop through each contrast and do population averages across animals 
h1=figure; h2=figure;suptitle(Data1Legend);hold on; h3=figure;suptitle(Data2Legend);hold on; 
for i=1:length(uniqContrasts)
       Contrastidx=uniqContrasts(i);
       %% Data1 traces 
       tmp1=cell2mat(Data1(:,i)'); 
       Data1_viscont_allAnimals(:,:,i)= tmp1;  
       %mean and std of time traces across animals 
       Mean_Data1=nanmean(tmp1,2);
       std_Data1=nanstd(tmp1,0,2);
       sem_Data1=std_Data1./sqrt(size(tmp1,2)); 
       loSEM_Data1=Mean_Data1-sem_Data1;
       upSEM_Data1=Mean_Data1+sem_Data1; 
       
       %plot mean+/- sem traces 
       set(0, 'CurrentFigure', h1);subplot(ceil(numContrasts/2),2,i); 
       handle1=plot(tstamps,Mean_Data1(startPlotRange:endPlotRange),'r'); hold on; 
       xfill=[tstamps; flipud(tstamps)];
       yfill=[loSEM_Data1(startPlotRange:endPlotRange);flipud(upSEM_Data1(startPlotRange:endPlotRange))];
       fill(xfill,yfill,'r','EdgeColor','None','facealpha',.5) ; 
       
       %plot individual animal traces
       set(0, 'CurrentFigure', h2);subplot(ceil(numContrasts/2),2,i);  plot(tstamps,tmp1(startPlotRange:endPlotRange,:)); ylim(ylimits); ylabel(ylabelName);
       title(strcat('VisContrast ',num2str(Contrastidx),'%ROIMax',num2str(100*params.maxPixels),'%-Indiv')); box off; xlabel('Time(s)');
        
       %mean and std of activity during time period specified by params.visAnalyze
       startVisFrame=(params.preEventWin+params.visAnalyze(1))*params.fsimaging+1;
       endVisFrame=(params.preEventWin+params.visAnalyze(2))*params.fsimaging;
       tmp2=nanmean(tmp1(startVisFrame:endVisFrame,:),1);
       Data1_viscont_aveStimTrace(i,:)=tmp2; 
       Mean_visData1(i)=nanmean(tmp2); 
       std_visData1=nanstd(tmp2);
       sem_visData1(i)=std_visData1./sqrt(length(tmp2)); 

       %% Data2 traces 
       tmp1=cell2mat(Data2(:,i)'); 
       Data2_viscont_allAnimals(:,:,i)= tmp1;  
       %mean and std of time traces across animals 
       Mean_Data2=nanmean(tmp1,2);
       std_Data2=nanstd(tmp1,0,2);
       sem_Data2=std_Data2./sqrt(size(tmp1,2)); 
       loSEM_Data2=Mean_Data2-sem_Data2;
       upSEM_Data2=Mean_Data2+sem_Data2; 
       
       %plot mean+/- sem 
       set(0, 'CurrentFigure', h1);
       handle2=plot(tstamps,Mean_Data2(startPlotRange:endPlotRange),'g');hold on; 
       xfill=[tstamps; flipud(tstamps)];
       yfill=[loSEM_Data2(startPlotRange:endPlotRange);flipud(upSEM_Data2(startPlotRange:endPlotRange))];
       fill(xfill,yfill,'g','EdgeColor','None','facealpha',.5) ;xlim([params.visPlotData])
       title(strcat('VisContrast',num2str(Contrastidx),'%ROIMax',num2str(100*params.maxPixels),'%-Animals'));ylabel(ylabelName);
       ylim(ylimits);xlabel('Time (s)');box off; 
       legend([handle1 handle2],[Data1Legend,Data2Legend]);legend('boxoff');
       
       %plot individual animal traces
       set(0, 'CurrentFigure', h3);subplot(ceil(numContrasts/2),2,i);  plot(tstamps,tmp1(startPlotRange:endPlotRange,:)); ylim(ylimits); ylabel(ylabelName);
       title(strcat('VisContrast ',num2str(Contrastidx),'%ROIMax',num2str(100*params.maxPixels),'%-Indiv')); box off; xlabel('Time(s)');
       
       %mean and std of activity during time period specified by params.visAnalyze(1s) of vis stim 
       tmp2=nanmean(tmp1(startVisFrame:endVisFrame,:),1);
       Data2_viscont_aveStimTrace(i,:)=tmp2; 
       Mean_visData2(i)=nanmean(tmp2); 
       std_visData2=nanstd(tmp2);
       sem_visData2(i)=std_visData2./sqrt(length(tmp2));      
end       
% make contrast response function plots on population data averaged across animals 
h4=figure;handle1=errorbar(log10(uniqContrasts),Mean_visData1,sem_visData1,'r'); 
box off; hold on; xticks(log10(contrastLabels));xticklabels(contrastLabels); 
handle2=errorbar(log10(uniqContrasts),Mean_visData2,sem_visData2,'g');
legend([handle1 handle2],[Data1Legend,Data2Legend]);xlabel('% contrast'); ylabel(ylabelName);legend('boxoff'); 
end 
