function [Comb]= combineData_vis_old(color,OverallDir,MiceAnalyze,Condition,params)
%This function combines data across sessions for each mouse and pools acroos mice 
LV1Idx=2;  LS1Idx=34; LM2Idx=52; RV1Idx=1; RS1Idx=33; RM2Idx=51; 
filename=strcat(color,'Trials'); 
%loop through each mouse 
for z=1:length(MiceAnalyze)
mainDir =fullfile(OverallDir,MiceAnalyze{z});     
folders=dir(mainDir); 
dirFlags = [folders.isdir] & ~strcmp({folders.name},'.') & ~strcmp({folders.name},'..');
DirFolders= folders(dirFlags);
noDrugFlag=~contains({DirFolders.name},'postDrug','IgnoreCase',true)&~contains({DirFolders.name},'Extra','IgnoreCase',true);
preDrugFlag=contains({DirFolders.name},'preDrug','IgnoreCase',true);
postDrugFlag=contains({DirFolders.name},'postDrug','IgnoreCase',true);
switch Condition
    case 'NoDrug'
        DirFolders=DirFolders(noDrugFlag);
    case 'PreDrug'
        DirFolders=DirFolders(preDrugFlag);
    case 'PostDrug'
        DirFolders=DirFolders(postDrugFlag);
end
if isempty(DirFolders),continue, end 
% go through each folder and load all the trials. mat and subsequent data 
for i =1: length(DirFolders)   
    currfolder=fullfile(mainDir, DirFolders(i).name);
    matFiles=(dir(fullfile(currfolder, '*.mat')));
    FileFlags=contains({matFiles.name},filename,'IgnoreCase',true);
    if sum(FileFlags)==0, Comb=[]; continue; end; 
        files=matFiles(FileFlags);
        Data=load(fullfile(currfolder,files.name));
        
        names=fieldnames(Data);
        name=names(contains(names,'Trials')); 
        fname=name{1,1}; 
        if isfield(Data.(fname),'visStim')                      
            %extract behavior around trial
            DataS.visStim_RunSpeed{i}=Data.(fname).visStim.RunSpeed;
            if isfield(Data.(fname).visStim,'EEG'), DataS.visStim_EEG{i}=Data.(fname).visStim.EEG; end
            if isfield(Data.(fname).visStim,'pupil'), DataS.visStim_pupil{i}=Data.(fname).visStim.pupil; end
            if isfield(Data.(fname).visStim,'pupilNorm'),DataS.visStim_pupilNorm{i}=Data.(fname).visStim.pupilNorm; end
            if isfield(Data.(fname).visStim,'facePC1CorrNorm'),DataS.visStim_facePC1CorrNorm{i}=Data.(fname).visStim.facePC1CorrNorm; end
            if isfield(Data.(fname).visStim,'whiskerPC1CorrNorm'),DataS.visStim_whiskerPC1CorrNorm{i}=Data.(fname).visStim.whiskerPC1CorrNorm; end
            
            if isfield(Data.(fname).visStim,'wholeFaceSVD')
                for t=1:size(Data.(fname).visStim.wholeFaceSVD,2)
                DataS.visStim_facePC{i,t}=Data.(fname).visStim.wholeFaceSVD{1,t}; 
                end 
            end 
            if isfield(Data.(fname).visStim,'whiskerSVD')
                for t=1:size(Data.(fname).visStim.whiskerSVD,2)
                DataS.visStim_whiskerPC{i,t}=Data.(fname).visStim.whiskerSVD{1,t}; 
                end 
            end
            
            baselineFrames=((params.baselineWin(1)*params.fsimaging)+1):(params.baselineWin(2)*params.fsimaging);
            for r=1:length(Data.(fname).contrast)
                if ~isempty( Data.(fname).contrast{1, r})
                    
                   DataS.viscontrast_NonNorm_maxV1DFF{i,r}=Data.(fname).contrast{1,r}.NonNorm.maxV1DFF;
                    DataS.viscontrast_NonNorm_parcellsDFF{i,r}=Data.(fname).contrast{1,r}.NonNorm.parcellsDFF;
                    DataS.viscontrast_NonNorm_LeftVis_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftVis_dffIntp;
                    DataS.viscontrast_NonNorm_RightVis_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightVis_dffIntp;
                    DataS.viscontrast_NonNorm_LeftSomat_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftSomat_dffIntp;
                    DataS.viscontrast_NonNorm_RightSomat_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightSomat_dffIntp;
                    DataS.viscontrast_NonNorm_LeftFrontal_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftFrontal_dffIntp;
                    DataS.viscontrast_NonNorm_RightFrontal_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightFrontal_dffIntp; 
                    
                    %calculate response ither as difference from baseline or as Z-score of baseline 
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.maxV1DFF(baselineFrames,:)); baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.maxV1DFF(baselineFrames,:));
                    DataS.viscontrast_DiffNorm_maxV1DFF{i,r}=Data.(fname).contrast{1,r}.NonNorm.maxV1DFF-baseMean; 
                    DataS.viscontrast_ZNorm_maxV1DFF{i,r}=(Data.(fname).contrast{1,r}.NonNorm.maxV1DFF-baseMean)./baseStd;
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.parcellsDFF(baselineFrames,:,:)); baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.parcellsDFF(baselineFrames,:,:));
                    DataS.viscontrast_DiffNorm_parcellsDFF{i,r}=Data.(fname).contrast{1,r}.NonNorm.parcellsDFF-baseMean; 
                    DataS.viscontrast_ZNorm_parcellsDFF{i,r}= (Data.(fname).contrast{1,r}.NonNorm.parcellsDFF-baseMean)./baseStd; 
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.LeftVis_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.LeftVis_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_LeftVis_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftVis_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_LeftVis_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.LeftVis_dffIntp-baseMean)./baseStd;
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.RightVis_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.RightVis_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_RightVis_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightVis_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_RightVis_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.RightVis_dffIntp-baseMean)./baseStd;
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.LeftSomat_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.LeftSomat_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_LeftSomat_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftSomat_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_LeftSomat_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.LeftSomat_dffIntp-baseMean)./baseStd;
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.RightSomat_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.RightSomat_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_RightSomat_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightSomat_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_RightSomat_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.RightSomat_dffIntp-baseMean)./baseStd;
                    
                     baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.LeftFrontal_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.LeftFrontal_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_LeftFrontal_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.LeftFrontal_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_LeftFrontal_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.LeftFrontal_dffIntp-baseMean)./baseStd;
                    
                    baseMean=nanmean(Data.(fname).contrast{1,r}.NonNorm.RightFrontal_dffIntp(baselineFrames,:));  baseStd=nanstd(Data.(fname).contrast{1,r}.NonNorm.RightFrontal_dffIntp(baselineFrames,:)); 
                    DataS.viscontrast_DiffNorm_RightFrontal_dffIntp{i,r}=Data.(fname).contrast{1,r}.NonNorm.RightFrontal_dffIntp-baseMean;
                    DataS.viscontrast_ZNorm_RightFrontal_dffIntp{i,r}=(Data.(fname).contrast{1,r}.NonNorm.RightFrontal_dffIntp-baseMean)./baseStd;
                  
                end
            end
        end
                
end

%% concatenate data across sessions 

if isfield(DataS,'visStim_RunSpeed')
    
    for r=1:size(DataS.viscontrast_ZNorm_maxV1DFF,2)
        Comb.viscontrast_ZNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_ZNorm_maxV1DFF(:,r)');
        Comb.viscontrast_ZNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_ZNorm_parcellsDFF(:,r)');
        Comb.viscontrast_ZNorm_LeftVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftVis_dffIntp(:,r)');
        Comb.viscontrast_ZNorm_RightVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightVis_dffIntp(:,r)');
        Comb.viscontrast_ZNorm_LeftSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftSomat_dffIntp(:,r)');
        Comb.viscontrast_ZNorm_RightSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightSomat_dffIntp(:,r)');
        Comb.viscontrast_ZNorm_LeftFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_LeftFrontal_dffIntp(:,r)');
        Comb.viscontrast_ZNorm_RightFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_ZNorm_RightFrontal_dffIntp(:,r)');
        
        Comb.viscontrast_NonNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_NonNorm_maxV1DFF(:,r)');
        Comb.viscontrast_NonNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_NonNorm_parcellsDFF(:,r)');
        Comb.viscontrast_NonNorm_LeftVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftVis_dffIntp(:,r)');
        Comb.viscontrast_NonNorm_RightVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightVis_dffIntp(:,r)');
        Comb.viscontrast_NonNorm_LeftSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftSomat_dffIntp(:,r)');
        Comb.viscontrast_NonNorm_RightSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightSomat_dffIntp(:,r)');
        Comb.viscontrast_NonNorm_LeftFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_LeftFrontal_dffIntp(:,r)');
        Comb.viscontrast_NonNorm_RightFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_NonNorm_RightFrontal_dffIntp(:,r)');
        
        Comb.viscontrast_DiffNorm_maxV1DFF{z,r}=cell2mat(DataS.viscontrast_DiffNorm_maxV1DFF(:,r)');
        Comb.viscontrast_DiffNorm_parcellsDFF{z,r}=cell2mat(DataS.viscontrast_DiffNorm_parcellsDFF(:,r)');
        Comb.viscontrast_DiffNorm_LeftVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftVis_dffIntp(:,r)');
        Comb.viscontrast_DiffNorm_RightVis_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightVis_dffIntp(:,r)');
        Comb.viscontrast_DiffNorm_LeftSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftSomat_dffIntp(:,r)');
        Comb.viscontrast_DiffNorm_RightSomat_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightSomat_dffIntp(:,r)');
        Comb.viscontrast_DiffNorm_LeftFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftFrontal_dffIntp(:,r)');
        Comb.viscontrast_DiffNorm_RightFrontal_dffIntp{z,r}=cell2mat(DataS.viscontrast_DiffNorm_RightFrontal_dffIntp(:,r)');
    end
    
    %extract behavior around trials 
    Comb.visStim_RunSpeed{z}=cell2mat(DataS.visStim_RunSpeed);
    if isfield(DataS,'visStim_EEG'), Comb.visStim_EEG{z}=cell2mat(DataS.visStim_EEG);end
    if isfield(DataS,'visStim_pupil'), Comb.visStim_pupil{z}=cell2mat(DataS.visStim_pupil);end
    if isfield(DataS,'visStim_pupilNorm'), Comb.visStim_pupilNorm{z}=cell2mat(DataS.visStim_pupilNorm);end
    if isfield(DataS,'visStim_facePC1CorrNorm'), Comb.visStim_facePC1CorrNorm{z}=cell2mat(DataS.visStim_facePC1CorrNorm);end
    if isfield(DataS,'visStim_whiskerPC1CorrNorm'), Comb.visStim_whiskerPC1CorrNorm{z}=cell2mat(DataS.visStim_whiskerPC1CorrNorm);end
   
    if isfield(DataS,'visStim_facePC')
        for t=1:size(DataS.visStim_facePC,2)
            Comb.visStim_facePC{z,t}=cell2mat(DataS.visStim_facePC(:,t)');
        end
    end
    if isfield(DataS,'visStim_whiskerPC')
        for t=1:size(DataS.visStim_whiskerPC,2)
            Comb.visStim_whiskerPC{z,t}=cell2mat(DataS.visStim_whiskerPC(:,t)');
        end
    end
    
    
end
   
clear Data DataS


end
end 
 
