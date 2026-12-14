parsFile = 'savedParameters/Parameters_Final_DUSP1_w_GR_Binning.mat';
models = {'TVandSat','FinalModel_allButGR'; 'NoTV','FinalModelNoTimeVariation'; ...
          'NoSat','FinalModelNoSaturation'; 'LinDecay','Pars_first_order_decay'; ...
          'Mechanistic','Pars_GR_DUSP1_TTP_Model_All'};
for i = 1:size(models,1)
    T = load(sprintf('savedResults/SSALikelihood/SeqABC_%s_tuning.mat', models{i,1}), ...
             'valsFreePars','covPost');
    % Proposal covariance from the second half of the final chain (same
    % sample space as fitSSAModels, which uses cov(MHResultsAll.mhSamples)).
    R = load(sprintf('savedResults/SSALikelihood/SeqABC_%s_MHResults.mat', models{i,1}), ...
             'MHResultsAll');
    X = R.MHResultsAll.mhSamples;
    X = X(floor(size(X,1)/2)+1:end, :);
    covPost = cov(X)/6; % Reduce step size to be less aggressive.
    nDistinct = size(unique(X, 'rows'), 1);
    if nDistinct <= size(X,2) || any(~isfinite(covPost(:)))
        warning('%s: only %d distinct samples in the second half of the chain; keeping the tuning covPost.', ...
            models{i,1}, nDistinct);
        covPost = T.covPost;
    end
    S = struct(models{i,2}, T.valsFreePars, ['covPost_' models{i,2}], covPost);
    save(parsFile, '-struct', 'S', '-append');
    fprintf('%s -> %s (covPost from %d samples, %d distinct)\n', models{i,1}, models{i,2}, ...
        size(X,1), nDistinct);
end