parsFile = 'savedParameters/Parameters_Final_DUSP1_w_GR_Binning.mat';
models = {'TVandSat','FinalModel_allButGR'; 'NoTV','FinalModelNoTimeVariation'; ...
          'NoSat','FinalModelNoSaturation'; 'LinDecay','Pars_first_order_decay'; ...
          'Mechanistic','Pars_GR_DUSP1_TTP_Model_All'};
for i = 1:size(models,1)
    T = load(sprintf('savedResults/SSALikelihood/SeqABC_%s_tuning.mat', models{i,1}), ...
             'valsFreePars','covPost');
    S = struct(models{i,2}, T.valsFreePars, ['covPost_' models{i,2}], T.covPost);
    save(parsFile, '-struct', 'S', '-append');
    fprintf('%s -> %s\n', models{i,1}, models{i,2});
end