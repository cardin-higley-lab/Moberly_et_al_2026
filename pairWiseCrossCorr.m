%% PairWise Cross Corr function

function [CorrMatrix]=pairWiseCrossCorr(parcells,timeShift)

    numParcells=size(parcells,1); % should be 28
    CorrMatrix=nan(numParcells,numParcells); 
    
    for kk = 1:numParcells
        for jj = 1:numParcells
         
            seg1 = parcells(:,kk);
            seg2 = parcells(:,jj);
            
            [tmp,~]=crosscorr(seg1,seg2,timeShift); 
            [~,I]=max(abs(tmp));
            
            CorrMatrix(kk,jj) = tmp(I);
            
        end
    end
    
end