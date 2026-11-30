%% Linear mixed-effects analysis of DMN FC before/after TMS (GSR data)
% Model: FC ~ Time + FD + (1|Subject)
%   FD is time-varying: preFD for Pre rows, postFD for Post rows.
% Effect sizes: Cohen's dz and standardized beta.
% FDR: Whole DMN is a single prespecified outcome (p_FDR = p);
%      the six subsystem metrics are corrected as one BH-FDR family.

clear; clc;

%% ========= Paths =========
preDir  = 'C:\Users\10532\Documents\phase3_TMS\DMN_Subsys\DMN_V4\PairedT\Pre\';
postDir = 'C:\Users\10532\Documents\phase3_TMS\DMN_Subsys\DMN_V4\PairedT\Post\';
labelFile = 'C:\Users\10532\Documents\phase3_TMS\DMN_Subsys\DMN_V4\DMN_SubNetworks123.mat';
preFDFile = 'C:\Users\10532\Documents\phase3_TMS\DMN_Subsys\DMN_V4\PairedT\HeadMotion\FD_Jenkson_pre.txt';
postFDFile = 'C:\Users\10532\Documents\phase3_TMS\DMN_Subsys\DMN_V4\PairedT\HeadMotion\FD_Jenkson_post.txt';
outFile = fullfile(fileparts(mfilename('fullpath')), ...
                   'DMN_FC_Table2_LMM_with_effect_size.csv');

%% ========= Load subsystem labels =========
load(labelFile, 'DMN_YeoNetwork');
subsystem_labels = DMN_YeoNetwork;
if numel(subsystem_labels) ~= 77
    error('DMN label length must be 77, got %d.', numel(subsystem_labels));
end
if ~all(ismember(unique(subsystem_labels(:)), [1;2;3]))
    error('DMN labels must contain only 1/2/3.');
end

%% ========= Subject files =========
preFiles = dir(fullfile(preDir, 'NetworkMatrix_sub-*.mat'));
if isempty(preFiles)
    error('No pre-treatment NetworkMatrix_sub-*.mat files found.');
end
[~, idx] = sort({preFiles.name});
preFiles = preFiles(idx);
nSub = numel(preFiles);
fprintf('Found %d pre-treatment files.\n', nSub);

%% ========= Head motion (time-varying) =========
% The FD text files contain no subject IDs. Row order is assumed to match
% the alphabetically sorted pre-treatment file list; verify if subjects change.
preFD = load(preFDFile); preFD = preFD(:);
postFD = load(postFDFile); postFD = postFD(:);
if isempty(preFD) || isempty(postFD)
    error('FD files are empty.');
end
if numel(preFD) ~= nSub || numel(postFD) ~= nSub
    error('FD row count (%d pre, %d post) does not match subject count (%d).', ...
          numel(preFD), numel(postFD), nSub);
end
fprintf('FD range: pre [%.4f, %.4f], post [%.4f, %.4f]\n', ...
        min(preFD), max(preFD), min(postFD), max(postFD));

%% ========= FC metrics =========
nROI = 77;
triuIdx = triu(true(nROI), 1);
[row, col] = find(triuIdx);
nPairs = numel(row);
pairLabels = [subsystem_labels(row), subsystem_labels(col)];

% 1 = Core, 2 = DMPFC, 3 = MTL
idx_all        = true(nPairs, 1);
idx_core       = (pairLabels(:,1)==1 & pairLabels(:,2)==1);
idx_dmpfc      = (pairLabels(:,1)==2 & pairLabels(:,2)==2);
idx_mtl        = (pairLabels(:,1)==3 & pairLabels(:,2)==3);
idx_core_dmpfc = ((pairLabels(:,1)==1 & pairLabels(:,2)==2) | (pairLabels(:,1)==2 & pairLabels(:,2)==1));
idx_core_mtl   = ((pairLabels(:,1)==1 & pairLabels(:,2)==3) | (pairLabels(:,1)==3 & pairLabels(:,2)==1));
idx_dmpfc_mtl  = ((pairLabels(:,1)==2 & pairLabels(:,2)==3) | (pairLabels(:,1)==3 & pairLabels(:,2)==2));

indices = {idx_all, idx_core, idx_dmpfc, idx_mtl, idx_core_dmpfc, idx_core_mtl, idx_dmpfc_mtl};
metricNames = {'WholeDMN','Core','DMPFC','MTL','Core-DMPFC','Core-MTL','DMPFC-MTL'};
nMetrics = numel(metricNames);

pre_metrics = NaN(nSub, nMetrics);
post_metrics = NaN(nSub, nMetrics);
subj_ids = cell(nSub, 1);

for i = 1:nSub
    preFileName = preFiles(i).name;
    tokens = regexp(preFileName, 'Sub(\d{3})', 'tokens', 'once');
    if isempty(tokens)
        error('Cannot extract subject ID from %s.', preFileName);
    end
    subjID = tokens{1};
    subj_ids{i} = subjID;
    fprintf('Processing %d/%d: %s\n', i, nSub, subjID);

    S = load(fullfile(preDir, preFileName), 'NetworkMatrix');
    preMat = S.NetworkMatrix;
    if ~isequal(size(preMat), [nROI nROI])
        error('Pre matrix for %s has size %s, expected 77x77.', subjID, mat2str(size(preMat)));
    end
    preVec = preMat(triuIdx);

    postFiles = dir(fullfile(postDir, ['*', subjID, '*.mat']));
    if numel(postFiles) ~= 1
        warning('Expected exactly one post file for %s, found %d. Subject skipped.', ...
                subjID, numel(postFiles));
        continue;
    end
    S = load(fullfile(postDir, postFiles(1).name), 'NetworkMatrix');
    postMat = S.NetworkMatrix;
    if ~isequal(size(postMat), [nROI nROI])
        warning('Post matrix for %s has size %s, expected 77x77. Subject skipped.', ...
                subjID, mat2str(size(postMat)));
        continue;
    end
    postVec = postMat(triuIdx);
    clear S preMat postMat

    for m = 1:nMetrics
        pre_metrics(i,m)  = mean(preVec(indices{m}), 'omitnan');
        post_metrics(i,m) = mean(postVec(indices{m}), 'omitnan');
    end
end

%% ========= Apply the same validity mask to data and FD =========
valid = all(~isnan(pre_metrics) & ~isnan(post_metrics), 2);
if any(~valid)
    warning('Removing %d unmatched subjects.', sum(~valid));
    pre_metrics  = pre_metrics(valid, :);
    post_metrics = post_metrics(valid, :);
    subj_ids     = subj_ids(valid);
    preFD        = preFD(valid);
    postFD       = postFD(valid);
end
nSub_final = size(pre_metrics, 1);
if nSub_final == 0
    error('No valid subjects remain.');
end
fprintf('Final valid sample size: %d\n', nSub_final);

%% ========= Fit LMM with time-varying FD =========
tStats_LMM   = NaN(1, nMetrics);
pVals_LMM    = NaN(1, nMetrics);
timeCoef_LMM = NaN(1, nMetrics);

for m = 1:nMetrics
    data = zeros(2*nSub_final, 4);
    for i = 1:nSub_final
        data(2*i-1, :) = [i, 0, pre_metrics(i,m),  preFD(i)];
        data(2*i,   :) = [i, 1, post_metrics(i,m), postFD(i)];
    end
    T = array2table(data, 'VariableNames', {'Subject','Time','FC','FD'});
    T.Subject = categorical(T.Subject);
    T.Time = categorical(T.Time, [0 1]);   % reference level = 0 (Pre)

    lme = fitlme(T, 'FC ~ Time + FD + (1|Subject)');
    fixed = lme.Coefficients;
    rowIdx = find(strcmp(fixed.Name, 'Time_1'));
    if isempty(rowIdx)
        rowIdx = find(startsWith(fixed.Name, 'Time'));
    end
    if isempty(rowIdx)
        error('Time coefficient not found for %s. Coefficients: %s', ...
              metricNames{m}, strjoin(fixed.Name, ', '));
    end
    timeCoef_LMM(m) = fixed.Estimate(rowIdx);
    tStats_LMM(m)   = fixed.tStat(rowIdx);
    pVals_LMM(m)    = fixed.pValue(rowIdx);
end

%% ========= FDR correction =========
% Whole DMN: single prespecified outcome; BH-FDR on one p-value leaves it unchanged.
% Subsystems: BH-FDR across the six subsystem metrics.
p_whole_FDR = pVals_LMM(1);
p_subsys_FDR = bh_fdr(pVals_LMM(2:end));
pFDR_LMM = [p_whole_FDR, p_subsys_FDR];

fprintf('FDR scheme: Whole DMN = single prespecified test (p_FDR = p); ');
fprintf('six subsystem metrics = BH-FDR family.\n');

%% ========= Descriptive statistics =========
pre_mean  = mean(pre_metrics, 1);
pre_std   = std(pre_metrics, 0, 1);
post_mean = mean(post_metrics, 1);
post_std  = std(post_metrics, 0, 1);

%% ========= Effect sizes =========
Cohen_dz = zeros(1, nMetrics);
dz_CI_low = zeros(1, nMetrics);
dz_CI_high = zeros(1, nMetrics);
Std_Beta = zeros(1, nMetrics);
sdTime = std([zeros(nSub_final,1); ones(nSub_final,1)], 1);  % 0.5 for 0/1 coding

for m = 1:nMetrics
    diff = post_metrics(:,m) - pre_metrics(:,m);
    dz = mean(diff, 'omitnan') / std(diff, 0, 'omitnan');
    Cohen_dz(m) = dz;
    se_dz = sqrt(1/nSub_final + dz^2/(2*nSub_final));  % large-sample approximation
    t_crit = tinv(0.975, nSub_final-1);
    dz_CI_low(m) = dz - t_crit * se_dz;
    dz_CI_high(m) = dz + t_crit * se_dz;

    sd_allFC = std([pre_metrics(:,m); post_metrics(:,m)], 0, 'omitnan');
    Std_Beta(m) = timeCoef_LMM(m) * sdTime / sd_allFC;
end

groupLabels = {'Whole DMN', 'Within subsystem', 'Within subsystem', 'Within subsystem', ...
               'Between subsystem', 'Between subsystem', 'Between subsystem'};

%% ========= Print table =========
fprintf('\n========== DMN FC metrics, LMM results, and effect sizes (GSR) ==========\n');
fprintf('%-18s %-14s %20s %20s %10s %10s %10s %10s %18s %10s\n', ...
        'Group', 'Metric', 'Pre', 'Post', 't', 'p', 'p_FDR', 'Cohen_dz', 'dz_95%CI', 'Std_Beta');
for m = 1:nMetrics
    fprintf('%-18s %-14s %8.4f +/- %-7.4f %8.4f +/- %-7.4f %10.4f %10.4f %10.4f %10.4f [%6.3f, %6.3f] %10.4f\n', ...
            groupLabels{m}, metricNames{m}, ...
            pre_mean(m), pre_std(m), post_mean(m), post_std(m), ...
            tStats_LMM(m), pVals_LMM(m), pFDR_LMM(m), ...
            Cohen_dz(m), dz_CI_low(m), dz_CI_high(m), Std_Beta(m));
end

%% ========= Save CSV =========
Tout = table(groupLabels', metricNames', pre_mean', pre_std', post_mean', post_std', ...
             tStats_LMM', pVals_LMM', pFDR_LMM', ...
             Cohen_dz', dz_CI_low', dz_CI_high', Std_Beta', ...
    'VariableNames', {'Group','Metric','Pre_Mean','Pre_SD','Post_Mean','Post_SD', ...
                      't','p','p_FDR','Cohen_dz','dz_CI_low','dz_CI_high','Std_Beta'});
writetable(Tout, outFile);
fprintf('\nTable saved to: %s\n', outFile);

%% ========= Local function: Benjamini-Hochberg FDR =========
function p_adj = bh_fdr(p)
    p = p(:)';
    n = numel(p);
    [sp, si] = sort(p);
    adj = min(sp * n ./ (1:n), 1);
    for k = n-1:-1:1
        adj(k) = min(adj(k), adj(k+1));
    end
    p_adj = zeros(size(p));
    p_adj(si) = adj;
end
