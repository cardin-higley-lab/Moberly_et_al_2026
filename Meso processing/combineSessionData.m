function[Comb]= combineSessionData(aniNum,Comb,DataS)
    %this function concatenates data across sessions within each mouse
        % loop through contrasts and concatenate across sessions within the contrast
        for r=1:size(DataS.viscontrast_ZNorm_maxV1DFF,2)
            Comb.viscontrast_ZNorm_maxV1DFF{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_maxV1DFF(:,r)');
            Comb.viscontrast_ZNorm_parcellsDFF{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_parcellsDFF(:,r)');
            Comb.viscontrast_ZNorm_LeftV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_LeftS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_LeftM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_ZNorm_RightM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_ZNorm_RightM2_dffIntp(:,r)');
            
            Comb.viscontrast_NonNorm_maxV1DFF{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_maxV1DFF(:,r)');
            Comb.viscontrast_NonNorm_parcellsDFF{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_parcellsDFF(:,r)');
            Comb.viscontrast_NonNorm_LeftV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_LeftS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_LeftM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_NonNorm_RightM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_NonNorm_RightM2_dffIntp(:,r)');
            
            Comb.viscontrast_DiffNorm_maxV1DFF{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_maxV1DFF(:,r)');
            Comb.viscontrast_DiffNorm_parcellsDFF{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_parcellsDFF(:,r)');
            Comb.viscontrast_DiffNorm_LeftV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftV1_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightV1_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_RightV1_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_LeftS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftS1b_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightS1b_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_RightS1b_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_LeftM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_LeftM2_dffIntp(:,r)');
            Comb.viscontrast_DiffNorm_RightM2_dffIntp{aniNum,r}=cell2mat(DataS.viscontrast_DiffNorm_RightM2_dffIntp(:,r)');
            
            if isfield(DataS,'viscontrast_RunSpeed'),Comb.viscontrast_RunSpeed{aniNum,r}=cell2mat(DataS.viscontrast_RunSpeed(:,r)'); end
            if isfield(DataS,'visconstrast_EEG'),Comb.viscontrast_EEG{aniNum,r}=cell2mat(DataS.viscontrast_EEG(:,r)'); end
            if isfield(DataS,'viscontrast_pupilNorm'),Comb.viscontrast_pupilNorm{aniNum,r}=cell2mat(DataS.viscontrast_pupilNorm(:,r)'); end
            if isfield(DataS,'viscontrast_facePC1CorrNorm'),Comb.viscontrast_facePC1CorrNorm{aniNum,r}=cell2mat(DataS.viscontrast_facePC1CorrNorm(:,r)'); end
            if isfield(DataS,'viscontrast_whiskerPC1CorrNorm'),Comb.viscontrast_whiskerPC1CorrNorm{aniNum,r}=cell2mat(DataS.viscontrast_whiskerPC1CorrNorm(:,r)'); end
        end
        %concatenate data across all sessions and contrasts for behavior
        if isfield(DataS,'visStim_RunSpeed'),Comb.visStim_RunSpeed{aniNum}=cell2mat(DataS.visStim_RunSpeed);end
        if isfield(DataS,'visStim_EEG'), Comb.visStim_EEG{aniNum}=cell2mat(DataS.visStim_EEG);end
        if isfield(DataS,'visStim_pupilNorm'), Comb.visStim_pupilNorm{aniNum}=cell2mat(DataS.visStim_pupilNorm);end
        if isfield(DataS,'visStim_facePC1CorrNorm'), Comb.visStim_facePC1CorrNorm{aniNum}=cell2mat(DataS.visStim_facePC1CorrNorm);end
        if isfield(DataS,'visStim_whiskerPC1CorrNorm'), Comb.visStim_whiskerPC1CorrNorm{aniNum}=cell2mat(DataS.visStim_whiskerPC1CorrNorm);end
        
    end