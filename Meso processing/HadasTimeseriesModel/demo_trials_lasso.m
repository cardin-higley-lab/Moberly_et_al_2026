%% create demo data where:
% X are 5 predictors (500 time frames, 30 trials)
% Y are time traces of predicted signals, 20 features, 500 time frames, 30
% trials)
% first 2 components of X are better predictors of Y than the last 3
% components 
predictors_labels = cat(1, zeros(2, 1), ones(3, 1));
%predictors_labels=[{'contrast'}, {'GRABs'},{'LocSpeed'},{'Pupil'},{'FacePC1'}]
X = rand(5,500, 30);
A = cat(1, 10*rand(2, 20), 3*rand(3, 20));
for k=1:30
    Y(:,:,k) = A'*X(:, :, k) + rand(20, 500);
end
%% modeling
foldsNum = 3; % this is only to make the demo fast. Please use higher, 5 or 10

[res_test, res_train, model_partial_x, model_partial_x0, model_full_x, modelfull_x0] = ...
    LASSO_modeling_trials_data(X, Y, predictors_labels, foldsNum);

%% Stats
% how well did X predict Y? 
R2full = mean(res_test.R2full, 2);
figure;hist(R2full, 100);xlabel('Modeled Energy');
ylabel('# Parcels');
% For the compopnents contibution, consider parcels that at least 10% of 
% their energy was modeled
energy_th = 0.1; 
well_modeled_parcels = find(R2full > energy_th);
R2partial = mean(res_test.R2partial, 3);
R2p = R2partial(well_modeled_parcels, :);
R2f = R2full(well_modeled_parcels);

contribution = max(1 - bsxfun(@rdivide, R2p, R2f), 0);
M = mean(contribution);
S = std(contribution);
N = size(contribution, 1);
figure;
b=errorbar(M, S/sqrt(N-1));
b.LineStyle = 'none';b.Color = 'r';b.LineWidth=3;
set(gca, 'XTick', 1:length(unique(predictors_labels)));
xlabel('Types of Predictors');
ylabel('Relative Contribution');