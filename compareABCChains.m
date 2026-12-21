close all

addpath(genpath('src'))
modelLibrary = 'savedParameters/GRDusp1ModelLibrary';
[SSAModel] = dusp1ModelLibrary_Final('fullSSAModel_100_2StateGen', false, modelLibrary);
indsFreePars = [1,2,3,4,14,15,16,19,20,21,22,24,25,26];
parnames = SSAModel.parameters(indsFreePars,1);

nms = {'TVandSat','NoTV','NoSat','LinDecay','Mechanistic'};

for i = 1:5
    % try
        A{i} = load(['savedResults/SSALikelihood/SeqABC_',nms{i},'_MHResults']);
        A{i}.value = A{i}.MHResultsAll.mhValue;
        A{i}.smpl = A{i}.MHResultsAll.mhSamples;
        J = A{i}.MHResultsAll.decisionLevel(5:5:end)==3;
        A{i}.value3 = A{i}.MHResultsAll.mhValue(J);
        A{i}.smpl3 = A{i}.MHResultsAll.mhSamples(J,:);
    % catch
    %     A{i}= load(['savedResults/SSALikelihood/SeqABC_',nms{i},'_chain']);
    % end
    A{i+5} = load(['savedResults/SSALikelihood/BackUPResults/SeqABC_',nms{i},'_MHResults']);
    A{i+5}.value = A{i+5}.MHResultsAll.mhValue;
    A{i+5}.smpl = A{i+5}.MHResultsAll.mhSamples;
    J = A{i+5}.MHResultsAll.decisionLevel(5:5:end)==3;
    A{i+5}.value3 = A{i+5}.MHResultsAll.mhValue(J);
    A{i+5}.smpl3 = A{i+5}.MHResultsAll.mhSamples(J,:);
end
legs = {'TV & Sat','No TV','No Sat','Linear','Mechanistic','TV & Sat - OLD',...
    'No TV - OLD','No Sat - OLD','Linear - OLD','Mechanistic - OLD'};


%% Make scatter plot of parameter samples
parnums = [1:4,12:14];
np = length(parnums);
for i=1
    figure
    for iii = 1:np-1
        for jjj = iii+1:np
            subplot(np-1,np-1,(iii-1)*(np-1)+jjj-1)
            J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
            scatter(A{i}.smpl(J,parnums(jjj))/log(10),A{i}.smpl(J,parnums(iii))/log(10),16,J)
            xlabel(parnames{parnums(jjj)})
            ylabel(parnames{parnums(iii)})
            hold on
        end
    end
end

%% Make trajectory plot of likelihood value
inds = [5,10];
figure
for i = inds
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    plot(A{i}.value(J))
    hold on
end
legend(legs(inds))

%% Make histograms of likelihood values
figure
for i = inds
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    histogram(A{i}.value(J),'BinWidth',10,'Normalization','PDF')
    hold on
end
legend(legs(inds))

%% Make CDF of likelihood values
figure
for i = inds
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    histogram(A{i}.value(J),'Normalization','cdf','DisplayStyle','stairs','BinWidth',10)
    hold on
end
legend(legs(inds))

