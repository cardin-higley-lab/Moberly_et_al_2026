% output mean accuracy (1-Loss) for each parcel and shuffled version of
% each parcel

% input path to parcel outputs
function [accuracyPre, accuracyPreShuffled, accuracyPost, accuracyPostShuffled] = SVMperParcel(preParcelData, postParcelData)

    % load in pre mat (for all parcels)
    pre = load('W:\Andrew\SVM outputs\roemx01_response_matrix\resp_matrix_all_parcels_pre.mat');
    post = load('W:\Andrew\SVM outputs\roemx01_response_matrix\resp_matrix_all_parcels_post1.mat');

    pre_all = pre.resp_matrix_all_parcels;
    post_all = cat(2,post.resp_matrix_all_parcels);

    % combine left and right parcels (?)
    pre_lft = pre_all(:,:,1:28); pre_rt = pre_all(:,:,29:end);
     pre_all = (pre_lft+pre_rt)/2;

    post_lft = post_all(:,:,1:28); post_rt = post_all(:,:,29:end);
     post_all = (post_lft+post_rt)/2;

    % for each parcel, get SVM Prediction

    parcel_number = 28;
    pre_SVM_out_roemx01 = zeros(1,parcel_number);

    for i = 1:28

        get_par = pre_all(:,:,i);

        X1 = get_par(1:50,:);
        X2 = get_par(51:end-1,:);

        Y1 = zeros(1,size(pre_all,2));
        Y2 = ones(1,size(pre_all,2));

        fullX = cat(2,X1,X2); % 50 time samples from 40 trials (20/20)
        fullY = cat(2,Y1,Y2);

        s = [zeros(1,size(pre_all,2)) ones(1,size(pre_all,2))]';
        % [coeff,score,latent,tsquared,explained] = pca(fullX');
        score = nanmean(fullX);
        X = score';
        CVSVMModel = fitcsvm(X, s, 'KFold', 10); %

        % Estimate the cross-validated classification loss (misclassification rate)
        % The result 'L' is the average loss across all folds
        L = kfoldLoss(CVSVMModel);

        % Calculate the average accuracy (1 - loss)
        averageAccuracy = 1 - L;
        pre_SVM_out_roemx01(i) = averageAccuracy;

    end

    % plot parcel heat map:
    cm2 = vals2colormap(repmat(pre_SVM_out_roemx01',2,1),'jet',[0 1]);
     % load parcels
    pars = load('Y:\Higley_Lab\Andrew\Matlab Function and Toolboxes\am_parcels56.mat');
    figure(); hold on
    for i = 1:56
        E=pars.am_parcels56.indicators(:,:,i);
        [B,~] = bwboundaries(E);
        for k = 1:length(B)
            boundary = B{k};
            fill(boundary(:,2), boundary(:,1), cm2(i,:),'EdgeColor','none')
        end
    end
    camroll(180)
    colorbar
    box off; axis off
    title('PRE');

    % POST
    % for each parcel, get SVM Prediction
    parcel_number = 28;
    post_SVM_out_roemx01 = zeros(1,parcel_number);

    for i = 1:28

        get_par = post_all(:,:,i);

        X1 = get_par(1:50,:);
        X2 = get_par(51:end-1,:);

        Y1 = zeros(1,size(post_all,2));
        Y2 = ones(1,size(post_all,2));

        fullX = cat(2,X1,X2); % 50 time samples from 40 trials (20/20)
        fullY = cat(2,Y1,Y2);

        s = [zeros(1,size(post_all,2)) ones(1,size(post_all,2))]';
        % [coeff,score,latent,tsquared,explained] = pca(fullX');
        score = nanmean(fullX);
        X = score';
        CVSVMModel = fitcsvm(X, s, 'KFold', 10); %

        % Estimate the cross-validated classification loss (misclassification rate)
        % The result 'L' is the average loss across all folds
        L = kfoldLoss(CVSVMModel);

        % Calculate the average accuracy (1 - loss)
        averageAccuracy = 1 - L;
        post_SVM_out_roemx01(i) = averageAccuracy;

    end

    % plot parcel heat map:
    cm2 = vals2colormap(repmat(post_SVM_out_roemx01',2,1),'jet',[0 1]);
     % load parcels
    pars = load('Y:\Higley_Lab\Andrew\Matlab Function and Toolboxes\am_parcels56.mat');
    figure(); hold on
    for i = 1:56
        E=pars.am_parcels56.indicators(:,:,i);
        [B,~] = bwboundaries(E);
        for k = 1:length(B)
            boundary = B{k};
            fill(boundary(:,2), boundary(:,1), cm2(i,:),'EdgeColor','none')
        end
    end
    camroll(180)
    colorbar
    box off; axis off

    % try shuffle approach %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    numShuffs = 10;
    % do shuffle 100 times
    roemx01_pre_shuff = zeros(numShuffs,28);
    roemx01_post_shuff = zeros(numShuffs,28);

    for shuff = 1:numShuffs

    parcel_number = 28;
    pre_SVM_out_roemx01_shuffled = zeros(1,parcel_number);

    for i = 1:28

        get_par = pre_all(:,:,i);

        shuffledIndices = randperm(size(get_par, 1));
        get_par = get_par(shuffledIndices, :);

        X1 = get_par(1:50,:);
        X2 = get_par(51:end-1,:);

        Y1 = zeros(1,size(pre_all,2));
        Y2 = ones(1,size(pre_all,2));

        fullX = cat(2,X1,X2); % 50 time samples from 40 trials (20/20)
        fullY = cat(2,Y1,Y2);

        s = [zeros(1,size(pre_all,2)) ones(1,size(pre_all,2))]';
        % [coeff,score,latent,tsquared,explained] = pca(fullX');
        score = nanmean(fullX);
        X = score';
        CVSVMModel = fitcsvm(X, s, 'KFold', 10); %

        % Estimate the cross-validated classification loss (misclassification rate)
        % The result 'L' is the average loss across all folds
        L = kfoldLoss(CVSVMModel);

        % Calculate the average accuracy (1 - loss)
        averageAccuracy = 1 - L;
        pre_SVM_out_roemx01_shuffled(i) = averageAccuracy;

    end
    roemx01_pre_shuff(shuff,:) = pre_SVM_out_roemx01_shuffled;


    % POST
    % for each parcel, get SVM Prediction
    parcel_number = 28;
    post_SVM_out_roemx01_shuffled = zeros(1,parcel_number);

    for i = 1:28

        get_par = post_all(:,:,i);
        shuffledIndices = randperm(size(get_par, 1));
        get_par = get_par(shuffledIndices, :);

        X1 = get_par(1:50,:);
        X2 = get_par(51:end-1,:);

        Y1 = zeros(1,size(post_all,2));
        Y2 = ones(1,size(post_all,2));

        fullX = cat(2,X1,X2); % 50 time samples from 40 trials (20/20)
        fullY = cat(2,Y1,Y2);

        s = [zeros(1,size(post_all,2)) ones(1,size(post_all,2))]';
        % [coeff,score,latent,tsquared,explained] = pca(fullX');
        score = nanmean(fullX);
        X = score';
        CVSVMModel = fitcsvm(X, s, 'KFold', 10); %

        % Estimate the cross-validated classification loss (misclassification rate)
        % The result 'L' is the average loss across all folds
        L = kfoldLoss(CVSVMModel);

        % Calculate the average accuracy (1 - loss)
        averageAccuracy = 1 - L;
        post_SVM_out_roemx01_shuffled(i) = averageAccuracy;

    end
    roemx01_post_shuff(shuff,:) = post_SVM_out_roemx01_shuffled;

    disp(strcat(num2str(shuff),' out of', num2str(numShuffs),' shuffles'))
    end

    accuracyPreShuffled = nanmean(roemx01_pre_shuff,1);
    accuracyPostShuffled = nanmean(roemx01_post_shuff,1);

end