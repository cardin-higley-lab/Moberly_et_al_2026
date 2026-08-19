%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% Train full and partial models using LASSO. 
% Input: 
%  - X - time traces of n predictors: n by time by trials
%  - Y - time traces of predicted signals: m by time by trials
%  - predictors_labels - n labels of predictors
%  - foldsNum - optional (default = 10)
% 
% Written by: Hadas Benisty, hadas.benisty@gmail.com
% Aug. 3, 2020
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [res_test, res_train, model_partial_x, model_partial_x0, model_full_x, modelfull_x0,model_single_x, model_single_x0] = ...
    LASSO_modeling_trials_data(X, Y, predictors_labels, foldsNum)


if ~exist('foldsNum', 'var')
    foldsNum = 10;
end

INDICES          = crossvalind('Kfold', size(Y, 3), foldsNum);
types            = unique(predictors_labels);
model_full_x     = zeros(size(X, 1), size(Y, 1), foldsNum);
modelfull_x0     = zeros(size(Y, 1), foldsNum);
R2full_tr        = zeros(size(Y, 1), foldsNum);
R2full_te        = zeros(size(Y, 1), foldsNum);
model_partial_x  = cell(length(types), 1);
model_partial_x0 = cell(length(types), 1);
R2p_train        = zeros(size(Y, 1), length(types), foldsNum);
R2p_test         = zeros(size(Y, 1), length(types), foldsNum);

for fold_i = 1:foldsNum
    disp(['Fold no. ' num2str(fold_i) ' of ' num2str(foldsNum)]);
    test_i  = INDICES == fold_i;
    train_i = ~test_i;
    
    Y_train = Y(:, :, train_i == true);
    Y_test  = Y(:, :, test_i == true);
    
    X_train = X(:, :, train_i == true);
    X_test  = X(:, :, test_i == true);
    
    %% train full model
    for parcel_i = 1:size(Y, 1)
        disp(['Parcel no. ' num2str(parcel_i) ' of ' num2str(size(Y, 1))]);
        Ytr = squeeze(Y_train(parcel_i, :, :));
        Yte = squeeze(Y_test(parcel_i, :, :));
        Xtr = reshape(X_train, size(X_train, 1), [])';
        Xte = reshape(X_test, size(X_test, 1), [])';
        [ model_full_x(:, parcel_i, fold_i ), modelfull_x0(parcel_i, fold_i ), ...
            R2full_tr(parcel_i, fold_i ), R2full_te(parcel_i, fold_i)] = LassoCV(Xtr, Ytr(:), foldsNum, Xte, Yte(:));
              
        
        %% train partial model for every type of predictor
        if length(types)>1 %if there are more than one type predictor 
        for type_i = 1:length(types)
            binds = setdiff(1:size(X_train,1), find(predictors_labels==types(type_i)));
            [ model_partial_x{type_i}(:, parcel_i, fold_i ), model_partial_x0{type_i}(parcel_i, fold_i,type_i ), R2p_train(parcel_i, type_i, fold_i), R2p_test(parcel_i, type_i, fold_i)] = ...
                LassoCV(Xtr(:, binds), Ytr(:), foldsNum, Xte(:, binds), Yte(:));
        end
        end 
        
        %% train signle variable model for every predictor 
        for type_i = 1:length(types)
            binds = find(predictors_labels==types(type_i));
            [ model_single_x{type_i}(:, parcel_i, fold_i ), model_single_x0{type_i}(parcel_i, fold_i,type_i ), R2s_train(parcel_i, type_i, fold_i), R2s_test(parcel_i, type_i, fold_i)] = ...
              LassoCV(Xtr(:, binds), Ytr(:), foldsNum, Xte(:, binds), Yte(:));
        end
    end
end

res_test.R2single = R2s_test;
res_test.R2full    = R2full_te;
res_test.R2partial = R2p_test;
res_train.R2single    = R2s_train;
res_train.R2full   = R2full_tr;
res_train.R2partial    = R2p_train;

end

