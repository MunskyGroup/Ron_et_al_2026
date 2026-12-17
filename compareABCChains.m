close all

addpath(genpath('src'))
modelLibrary = 'savedParameters/GRDusp1ModelLibrary';
[SSAModel] = dusp1ModelLibrary_Final('fullSSAModel_100_2StateGen', false, modelLibrary);
indsFreePars = [1,2,3,4,14,15,16,19,20,21,22,24,25,26];
parnames = SSAModel.parameters(indsFreePars,1);

nms = {'TVandSat','NoTV','NoSat','LinDecay','Mechanistic'};

for i = 1:5
    try
        A{i}= load(['savedResults/SSALikelihood/SeqABC_',nms{i},'_MHResults']);
        A{i}.value = A{i}.MHResultsAll.mhValue;
        A{i}.smpl = A{i}.MHResultsAll.mhSamples;        
    catch
        A{i}= load(['savedResults/SSALikelihood/SeqABC_',nms{i},'_chain']);
    end
end
legs = {'TV & Sat','No TV','No Sat','Linear','Mechanistic'};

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
figure
for i = 1:5
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    plot(A{i}.value(J))
    hold on
end
legend(legs)

figure
for i = 1:5
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    histogram(A{i}.value(J),'BinWidth',10,'Normalization','PDF')
    hold on
end
legend(legs)

figure
for i = 1:5
    J = [floor(sum(~isnan(A{i}.value))/2):sum(~isnan(A{i}.value))];
    histogram(A{i}.value(J),'Normalization','cdf','DisplayStyle','stairs','BinWidth',10)
    hold on
end
legend(legs)

