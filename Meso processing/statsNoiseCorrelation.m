function [h1,p1,V1S1M2,var1,var2,figure1,figure2,figure3]= statsNoiseCorrelation(dataMat1,fieldname,method,pixelpropSizeParcell,BehavStat1,BehavStat2,Frequency,parcellnames,statsParcells,V1Idx,S1bIdx,M2Idx)
% This function does stats using paired t-tests or permutation
%inputs: dataMat1 for state 1 as Zscore, will be converted to r for display
%dataMat2 for state 2 as Zscore, will be converted to r for display
%fieldname: blue, uv, green or BG
%method:'permutation';% or 'Bonferroni corrected ttest'
%BehavStat1:name of State1
%BehavStat2: name of State2
%Frequency:'','HighFreq','LowFreq', information about data filtering 
%statsParcells: 'all' or 'V1S1M2', option of doing familywise correction with 'all' parcells included or only 'V1S1M2'

numparcells=size(dataMat1,1);
numanimals=size(dataMat1,3);

if ~strcmp(fieldname,'BG') %use all elements belwo the diagonal, excluding diagonal
    tmp=ones(numparcells,numparcells);
    tmp=tmp-diag(diag(tmp));
    CorrMatIdx=find(tril(tmp)>0);
else
    tmp=eye(numparcells,numparcells); %use only diagonal elements for BG
    CorrMatIdx=find(tmp>0);
end

[CorrMatIdx_row, CorrMatIdx_col]=ind2sub([numparcells,numparcells],CorrMatIdx); %get the subscript indices
%if you want to analyze data in all parcells and do all pairwise
%comparisons 
if strcmp(statsParcells,'all')
    %convert data to linear indices
    tmp1=reshape(dataMat1,numparcells*numparcells,numanimals);
    var1=tmp1(CorrMatIdx,:);
    meanDiffMat=ifisherz(mean(differenceMat,1)); %take a mean of differences (as Z-scores)and convert to r for display purpose 
    semDiffMat=ifisherz(std(differenceMat,0,1)./sqrt(numanimals)); %get sem of differences (as Z-scores) and convert to r for display purpose 
    %% stats on all parcells (only diagonoal parcells for BG)
    h1=zeros(numparcells,numparcells);p1=nan(numparcells,numparcells);meanDiff=nan(numparcells,numparcells); semDiff= nan(numparcells,numparcells);
        
    if strcmp (method,'permutation')
        %permuation test by default
        [ptstat,pdiff]= permutePairedTest(var1',10000);
        for z=1:size(var1,1)
            p1(CorrMatIdx_row(z),CorrMatIdx_col(z))=pdiff(z);
            h1(CorrMatIdx_row(z),CorrMatIdx_col(z))=pdiff(z)<0.05;
            meanDiff(CorrMatIdx_row(z),CorrMatIdx_col(z))=meanDiffMat(z); 
            semDiff(CorrMatIdx_row(z),CorrMatIdx_col(z))=semDiffMat(z); 
        end
    elseif strcmp (method,'ttest')
        %Bonferroni corrected paired ttest
        for z=1:size(var1,1)
            [h p]=ttest(var1(z,:),var2(z,:));
            h1(CorrMatIdx_row(z),CorrMatIdx_col(z))=p<(0.05/size(var1,1)); %Bonferroni corrected t tests
            p1(CorrMatIdx_row(z),CorrMatIdx_col(z))=p;
            meanDiff(CorrMatIdx_row(z),CorrMatIdx_col(z))=meanDiffMat(z); 
            semDiff(CorrMatIdx_row(z),CorrMatIdx_col(z))=semDiffMat(z);
        end
    end
   
    %make a matrix of mean difference
    [figure1]=colorImage(meanDiff,pixelpropSizeParcell*2);caxis([-0.5 0.5]); title(strcat(fieldname,BehavStat1,'-',BehavStat2,Frequency,'-MeanDiff',method)); box off;
    xticklabels(parcellnames); yticklabels(flipud(parcellnames(:))); xtickangle(90);
    %make a matrix of significant parcells
    [figure2]=colorImage(h1,pixelpropSizeParcell*2);caxis([-1 1]); title(strcat(fieldname,BehavStat1,'-',BehavStat2,Frequency,'-SignifcancntParcells',method)); box off;
    xticklabels(parcellnames); yticklabels(flipud(parcellnames(:))); xtickangle(90);
    
    % show data in V1,S1, and M1 parcells only 
    numComp=3;
    if ~strcmp(fieldname,'BG')
        V1S1M2.effect=[meanDiff(S1bIdx,V1Idx), meanDiff(M2Idx,S1bIdx), meanDiff(M2Idx,V1Idx)];
        V1S1M2.sem=[semDiff(S1bIdx,V1Idx), semDiff(M2Idx,S1bIdx), semDiff(M2Idx,V1Idx)];
        V1S1M2.h=[h1(S1bIdx,V1Idx), h1(M2Idx,S1bIdx), h1(M2Idx,V1Idx)];
        V1S1M2.pval=[p1(S1bIdx,V1Idx), p1(M2Idx,S1bIdx), p1(M2Idx,V1Idx)];
        
        figure3=figure; bar(V1S1M2.effect);hold on; err=errorbar(V1S1M2.effect,V1S1M2.sem);  ylabel('Change in r'); title(strcat(fieldname,BehavStat1,'-',BehavStat2,Frequency,'-MeanDiff',method));box off
        hold on; scatter(1:numComp,V1S1M2.h,'*','r');err.Color = [0 0 0];err.LineStyle = 'none';xticklabels({'V1S1','S1M2','V1M2'});
    else
        V1S1M2.effect=[meanDiff(V1Idx,V1Idx), meanDiff(S1bIdx,S1bIdx), meanDiff(M2Idx,M2Idx)];
        V1S1M2.sem=[semDiff(V1Idx,V1Idx), semDiff(S1bIdx,S1bIdx), semDiff(M2Idx,M2Idx)];
        V1S1M2.h=[h1(V1Idx,V1Idx), h1(S1bIdx,S1bIdx), h1(M2Idx,M2Idx)];
        V1S1M2.pval=[p1(V1Idx,V1Idx), p1(S1bIdx,S1bIdx), p1(M2Idx,M2Idx)];
        
        figure3=figure; bar(V1S1M2.effect);hold on; err=errorbar(V1S1M2.effect,V1S1M2.sem);  ylabel('Change in r'); title(strcat(fieldname,BehavStat1,'-',BehavStat2,Frequency,'-MeanDiff',method));box off
        hold on; scatter(1:numComp,V1S1M2.h,'*','r');err.Color = [0 0 0];err.LineStyle = 'none';xticklabels({'V1','S1','M2'});
    end
    
    %if you want to analyze data in V1,S1,M2 parcells and present data as bar plots
elseif strcmp(statsParcells,'V1S1M2')
    numComp=3;
    if ~strcmp(fieldname,'BG')
        V1S1.data1=squeeze(dataMat1(S1bIdx,V1Idx,:));       
        V1M2.data1=squeeze(dataMat1(M2Idx,V1Idx,:));        
        S1M2.data1=squeeze(dataMat1(M2Idx,S1bIdx,:));      
        var1=[V1S1.data1(:),S1M2.data1(:),V1M2.data1(:)];  
    else    
        V1.data1=squeeze(dataMat1(V1Idx,V1Idx,:));
        M2.data1=squeeze(dataMat1(M2Idx,M2Idx,:));
        S1.data1=squeeze(dataMat1(S1bIdx,S1bIdx,:));
        var1=[V1.data1(:),S1.data1(:),M2.data1(:)];  
    end      
        
    meanDiff=ifisherz(mean(differenceMat,1)); %take a mean of differences (as Z-scores)and convert to r for display purpose 
    semDiff=ifisherz(std(differenceMat,0,1)./sqrt(numanimals)); %get sem of differences (as Z-scores) and convert to r for display purpose 
    
    h1=zeros(numComp,1);p1=nan(numComp,1);
        
    if strcmp (method,'permutation')
        %permuation test by default
        [~,p1]= permutePairedTestV2(var1, 10000);
        h1=p1<0.05; 

    elseif strcmp (method,'ttest')
        %Bonferroni corrected paired ttest
        for z=1:numComp
            [h p]=ttest(var1(:,z),var2(:,z));%paired t-test 
            p1(z)=p; 
            h1(z)=p<0.05/numComp; %Bonferroni corrected t tests
        end
    end
    
    % show data in V1,S1, and M1 parcells only    
    V1S1M2.effect=[meanDiff(1) meanDiff(2) meanDiff(3)];
    V1S1M2.sem=[semDiff(1) semDiff(2) semDiff(3)];
    V1S1M2.h=[h1(1) h1(2) h1(3)];
    V1S1M2.pval=[p1(1) p1(2) p1(3)];
    figure1=figure; bar(V1S1M2.effect);hold on; err=errorbar(V1S1M2.effect,V1S1M2.sem);  ylabel('Change in r'); title(strcat(fieldname,BehavStat1,'-',BehavStat2,Frequency,'-MeanDiff',method));box off
    hold on; scatter(1:numComp,V1S1M2.h,'*','r');err.Color = [0 0 0];err.LineStyle = 'none';
    if ~strcmp(fieldname,'BG')
        xticklabels({'V1S1','S1M2','V1M2'});
    else
        xticklabels({'V1','S1','M2'});
    end
      
end
end 
