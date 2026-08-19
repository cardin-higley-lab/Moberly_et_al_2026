function [Yhat,cR2,cR2_MeanFolds,ridgeVal]=crossValRidgeModel(Y,X,kfold,randIdx)
% cross validate ridge regression model, modified from Musall, Kaufmann 2019  
%Y = values to be estimated, datapoints X parcells/pixels
%X = predictors, datapoints X predictors 
%kfold= # of folds for crossvalidation 
%randIdx=randomized number indices (for different folds) 
%Yhat=estimated Y across test folds stacked together,datapoints X parcells
%cR2=R2 on the stacked Yhat for each parcell
%cR2_MeanFolds=mean of R2 across test folds X for each parcell 
%ridgeVal=regularization ridge parameter for each parcell 
Yhat = zeros(size(Y)); %pre-allocate estimated Y 
foldCnt = floor(size(Y,1) / kfold);
dimBeta = cell(1,kfold);
cR2_fold=zeros(kfold,size(Y,2));
for ikfold = 1:kfold
    dataIdx = true(1,size(Y,1));
    
    if kfold > 1
        dataIdx(randIdx(((ikfold - 1)*foldCnt) + (1:foldCnt))) = false; %index for training data set
        if ikfold == 1
            [ridgeVal, dimBeta{ikfold}] = ridgeMML(Y(dataIdx,:), X(dataIdx,:), true); %get beta weights and ridge penalty for the first fold 
        else
            [~, dimBeta{ikfold}] = ridgeMML(Y(dataIdx,:), X(dataIdx,:), true,ridgeVal); %get beta weights, ridge value should be the same as in the first fold run
        end
      
        Yhat(~dataIdx,:) = (X(~dataIdx,:) * dimBeta{ikfold}); %predict remaining test data 
        
        cR2_fold(ikfold,:) = diag(corr(Yhat(~dataIdx,:),Y(~dataIdx,:)).^2); %R2 squared in test fold 
        if rem(ikfold,kfold/5) == 0
            fprintf(1, 'Current fold is %d out of %d\n', ikfold, kfold);
        end
    else
        [ridgeVal, dimBeta{ikfold}] = ridgeMML(Y, X, true); %get beta weights and ridge parameter for the whole data if one fold only 
        Yhat = (X * dimBeta{ikfold})'; %predict entire data 
        disp('Num of folds is <= 1, fit to complete dataset');
    end
end
% calculate cross validated R2
cR2 = diag(corr(Yhat,Y).^2); 
if kfold>1
cR2_MeanFolds=mean(cR2_fold,1); 
else 
cR2_MeanFolds=cR2;     
end 

