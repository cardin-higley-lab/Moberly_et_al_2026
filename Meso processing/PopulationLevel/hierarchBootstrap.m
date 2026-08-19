%do hiterarchical bootstrapping for trials/sessions for each animal 
bootAveFinal=cell(animalNum,length(uniqContrasts)); 
bootAveFinal2=cell(animalNum,length(uniqContrasts)); 
for z=1:animalNum
aniNum=z; 
Data1=Comb.green.viscontrast_ZNorm_RightV1_dffIntp; 
Data2=Comb.blue.viscontrast_ZNorm_RightV1_dffIntp; 
bootStraptimes=1000; 
sessNum=size(Data,1); 
for con=1:length(uniqContrasts)
    bootAveData=cell(1,bootStraptimes); 
    bootAveData2=cell(1,bootStraptimes); 
    for straps=1:bootStraptimes
        sessBoot=datasample(1:sessNum,sessNum);
        bootSessionData=cell(1,length(sessBoot));
        bootSessionData2=cell(1,length(sessBoot));
        for session=1:length(sessBoot)
            currSession=sessBoot(session);
            currData=Data1{currSession,con};
            currData2=Data2{currSession,con};
            numTrials=size(currData,2);
            trialBoot=datasample(1:numTrials,numTrials);
            bootSessionData{session}=currData(:,trialBoot);
            bootSessionData2{session}=currData2(:,trialBoot);
        end
        %take an average across all trials and bootstrapped sessions for each contrast
        bootAveData{straps}=nanmean(cell2mat(bootSessionData),2);
        bootAveData2{straps}=nanmean(cell2mat(bootSessionData2),2);
    end
 bootAveFinal{aniNum,con}=nanmean(cell2mat(bootAveData),2);   
 bootAveFinal2{aniNum,con}=nanmean(cell2mat(bootAveData2),2);       
end

end           
               