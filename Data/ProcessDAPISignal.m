%% Read Data
X = readtable('DUSP1_Data.csv');

%% Select 100nM Dex Time Series without Triptolide
X1 = X((X.dex_conc==100|(X.dex_conc==0&X.time==0))&isnan(X.time_tpl),:);

%% Plot histograms of dapi channel for each time point
figure(1); clf;
unTimes = unique(X1.time);
br = [];
for i = 1:length(unTimes)
    subplot(3,2,1)
    histogram(X1.avg_dapi_int(X1.time==unTimes(i)),'Normalization','pdf','BinEdges',[0:100:4000])
    hold on
    subplot(3,2,3)
    histogram(X1.avg_dapi_int(X1.time==unTimes(i)),'Normalization','cdf','BinEdges',[0:100:4000])
    hold on
    subplot(3,2,2)
    histogram(X1.std_dapi_int(X1.time==unTimes(i)),'Normalization','pdf','BinEdges',[0:100:4000])
    hold on
    subplot(3,2,4)
    histogram(X1.std_dapi_int(X1.time==unTimes(i)),'Normalization','cdf','BinEdges',[0:100:4000])
    hold on

    br = [br;mean(X1.avg_dapi_int(X1.time==unTimes(i))),mean(X1.std_dapi_int(X1.time==unTimes(i)))];
end
subplot(3,2,1)
histogram(X1.avg_dapi_int,'Normalization','pdf',"LineWidth",3,'BinEdges',[0:100:4000])
subplot(3,2,3)
histogram(X1.avg_dapi_int,'Normalization','cdf',"LineWidth",3,'BinEdges',[0:100:4000])
subplot(3,2,2)
histogram(X1.std_dapi_int,'Normalization','pdf',"LineWidth",3,'BinEdges',[0:100:4000])
subplot(3,2,4)
histogram(X1.std_dapi_int,'Normalization','cdf',"LineWidth",3,'BinEdges',[0:100:4000])

subplot(3,2,5)
plot(unTimes,br(:,1))
subplot(3,2,6)
plot(unTimes,br(:,2))

%% Scatter Plots between DAPI Intensity and number of mRNA
figure(2); clf;
figure(3); clf;
unReps = unique(X1.replica);
repScale = nan(length(unTimes),length(unReps));
for i = 1:length(unTimes)
    for j = 1:length(unReps)
        A = X1.avg_dapi_int(X1.time==unTimes(i)&strcmp(X1.replica,unReps(j)));
        B = X1.num_nuc_spots(X1.time==unTimes(i)&strcmp(X1.replica,unReps(j)));
        C = X1.num_cyto_spots(X1.time==unTimes(i)&strcmp(X1.replica,unReps(j)));
        if ~isempty(A)
            repScale(i,j) = mean(A);
            A = (A-mean(A))/std(A);

            figure(2);subplot(3,4,i)
            scatter(A,B); hold on;
            R = corrcoef(A, B);   % 2x2 symmetric matrix
            title(['R = ',num2str(R(1, 2))]);          % Pearson correlation coefficient


            figure(3);subplot(3,4,i)
            scatter(A,C); hold on;
            R = corrcoef(A, C);   % 2x2 symmetric matrix
            title(['R = ',num2str(R(1, 2))]);          % Pearson correlation coefficient
        end
    end
end
withinReplicaVariability = mean(std(repScale,'omitnan')./mean(repScale,'omitnan'))
betweenReplicaVariability = mean(std(repScale','omitnan')./mean(repScale','omitnan'))
% From these analyses, we note two concerns:
%  1) The number of mRNA is correlated with DAPI signal.
        % ---> we will need to gate on this to remove extrinsic noise.
%  2) The DAPI signal is highly variable among replicas.
        % ---> we should normalize over this to remove replica variations.

%% Add Column to Data Table that contains the Normalized DAPI Signal
unReps = unique(X.replica);
unTimes = unique(X.time);
normalizedDapi = zeros(length(X.time),1);
for i = 1:length(unTimes)
    for j = 1:length(unReps)
        rowMask = X.time==unTimes(i) & strcmp(X.replica,unReps(j));
        dapiValues = X.avg_dapi_int(rowMask);
        normalizedDapi(rowMask) = (dapiValues - mean(dapiValues))/std(dapiValues);
    end
end
X.normalized_dapi = normalizedDapi;
X.num_nuc_noTS = X.num_nuc_spots-X.num_spots_ts;

%% Write to File
writetable(X,'DUSP1_Data_DAPInormalized.csv');

%% Find 25 and 75-percentiles
dapiPercentiles = prctile(X.normalized_dapi,[25 75])

%% Plots 100nM Dex Histograms after gating and compare to previous version.
XOld = readtable('DUSP1_SSITcellresults_Final_Sep18.csv');
X1Old = XOld((XOld.dex_conc==100|(XOld.dex_conc==0&XOld.time==0))&isnan(XOld.time_tpl),:);
X = readtable('DUSP1_Data_DAPInormalized.csv');
X1 = X((X.dex_conc==100|(X.dex_conc==0&X.time==0))&isnan(X.time_tpl),:);

unTimes = unique(X1Old.time);


figure(4); clf;
for i = 1:length(unTimes)
    A = X1Old.num_nuc_spots(X1Old.time==unTimes(i)&X1Old.cyto_area_px>=12593&X1Old.cyto_area_px<=17685);
    subplot(3,4,i)
    histogram(A,'BinEdges',[0:5:200],'DisplayStyle','stairs','Normalization','PDF'); hold on

    B = X1.num_nuc_spots(X1.time==unTimes(i)&X1.cyto_area_px>=12593&X1.cyto_area_px<=17685);
    histogram(B,'BinEdges',[0:5:200],'DisplayStyle','stairs','Normalization','PDF','LineStyle','--')

    % B = X1.num_nuc_spots(X1.time==unTimes(i)&X1.cyto_area_px>=12593&X1.cyto_area_px<=17685);
    C = X1.num_nuc_spots(X1.time==unTimes(i)&X1.cyto_area_px>=12593&X1.cyto_area_px<=17685&...
        X1.normalized_dapi>-7.2586e-01&X1.normalized_dapi<5.7325e-01);
    histogram(C,'BinEdges',[0:5:200],'DisplayStyle','stairs','Normalization','PDF')

    [mean(A),min(A),max(A),std(A);mean(C),min(C),max(C),std(C)]

end

