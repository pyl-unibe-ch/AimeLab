%% Fig6_GroupAnalysis.m
% Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep
% Aime et al. | Figure 6
% Sleep, Memory & Emotions Lab, University of Bern, Switzerland
% Within-drug analysis of matched PRE and POST REM activity.
% See README.md for input requirements and analysis workflow.

clear; clc; close all;

%% ------------------------------------------------------------------------
% PUBLICATION-STYLE DEFAULTS
% -------------------------------------------------------------------------
set(groot,'defaultAxesFontName','Arial');
set(groot,'defaultAxesFontSize',11);
set(groot,'defaultAxesLineWidth',1);
set(groot,'defaultLineLineWidth',1.5);
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesBox','off');


%% ------------------------------------------------------------------------
% 1. SELECT SINGLE-MOUSE ANALYSIS FILES
% -------------------------------------------------------------------------

[files, folder] = uigetfile( ...
    '*_BLA_PharmAnalysis_Local20s.mat', ...
    'Select single-mouse BLA pharmacology analysis files', ...
    'MultiSelect','on');

if isequal(files,0)
    error('No files selected.');
end

if ischar(files)
    files = {files};
end

nMice = numel(files);

fprintf('\nSelected %d mouse files.\n', nMice);

%% ------------------------------------------------------------------------
% 2. LOAD + VALIDATE
% -------------------------------------------------------------------------

MouseResults = cell(nMice,1);
mouseIDs = strings(nMice,1);
drugs = strings(nMice,1);
fpsAll = nan(nMice,1);
nBoutonsEach = nan(nMice,1);
matchedWindowSecEach = nan(nMice,1);
matchedWindowFramesEach = nan(nMice,1);

for m = 1:nMice

    S = load(fullfile(folder,files{m}));

    if ~isfield(S,'Results')
        error('File %s does not contain a variable named Results.', files{m});
    end

    R = S.Results;

    requiredFields = {'mouseID','drug','fps','DFF','hypnogram', ...
                      'trigger','REM','BoutonMetrics'};

    for k = 1:numel(requiredFields)
        if ~isfield(R,requiredFields{k})
            error('Missing Results.%s in %s.',requiredFields{k},files{m});
        end
    end

    MouseResults{m} = R;
    mouseIDs(m) = string(R.mouseID);
    drugs(m) = string(R.drug);
    fpsAll(m) = R.fps;
    nBoutonsEach(m) = R.nBoutons;
end

if numel(unique(mouseIDs)) ~= nMice
    warning('Some MouseIDs are duplicated. Please verify input files.');
end

uniqueDrugs = unique(drugs);
if numel(uniqueDrugs) ~= 1
    error(['Selected files contain more than one drug. ' ...
           'Run this pooled analysis separately for each drug.']);
end

drug = char(uniqueDrugs(1));

fprintf('Drug: %s\n',drug);
fprintf('Mice: %s\n',strjoin(cellstr(mouseIDs),', '));
fprintf('Boutons per mouse: %s\n',mat2str(nBoutonsEach'));
fprintf('Total boutons: %d\n\n',sum(nBoutonsEach));

%% ------------------------------------------------------------------------
% 3. BUILD POOLED BOUTON TABLE
% -------------------------------------------------------------------------

PooledBoutons = table();

for m = 1:nMice

    R = MouseResults{m};
    T = R.BoutonMetrics;

    % ---------------------------------------------------------------------
    % STRICT LOCAL MATCHING AROUND DRUG TRIGGER
    % ---------------------------------------------------------------------
    % Target: 20 s immediately before vs the same duration immediately after
    % the drug trigger, constrained to the SAME REM episode.
    %
    % If PRE has <20 s available, use all available PRE and shorten POST to
    % exactly the same duration. Likewise, if POST is shorter, shorten PRE.
    %
    % Frame convention:
    %   PRE  = frames immediately BEFORE trigger.frame
    %   POST = trigger.frame and subsequent frames
    maxLocalSec = 20;

    nFramesDFF = size(R.DFF,1);
    nBoutonsDFF = size(R.DFF,2);

    if nBoutonsDFF ~= height(T)
        error(['Bouton count mismatch in %s: DFF has %d boutons but ' ...
               'BoutonMetrics has %d rows.'], ...
               files{m},nBoutonsDFF,height(T));
    end

    remStart = max(1,round(R.REM.startFrame));
    remEnd   = min(nFramesDFF,round(R.REM.endFrame));
    trig     = round(R.trigger.frame);

    if trig <= remStart || trig > remEnd
        error(['Drug trigger is not inside the selected REM episode in %s ' ...
               '(REM %d:%d, trigger %d).'], ...
               files{m},remStart,remEnd,trig);
    end

    targetFrames = max(1,round(maxLocalSec * R.fps));
    preAvailFrames  = trig - remStart;
    postAvailFrames = remEnd - trig + 1;

    nMatchFrames = min([targetFrames,preAvailFrames,postAvailFrames]);

    if nMatchFrames < 1
        error('No valid matched PRE/POST frames available in %s.',files{m});
    end

    preIdx  = (trig-nMatchFrames):(trig-1);
    postIdx = trig:(trig+nMatchFrames-1);

    preMatchedLocal  = mean(R.DFF(preIdx,:),1,'omitnan')';
    postMatchedLocal = mean(R.DFF(postIdx,:),1,'omitnan')';
    deltaMatchedLocal = postMatchedLocal - preMatchedLocal;

    % Overwrite the fields used throughout the group analysis so every
    % PRE-vs-POST statistic/figure is based on these strictly matched windows.
    T.MeanDFF_PRE_Matched = preMatchedLocal;
    T.MeanDFF_POST_Matched = postMatchedLocal;
    T.DeltaDFF_Matched = deltaMatchedLocal;

    % Extra source-data columns for transparency/reproducibility.
    matchedSec = nMatchFrames / R.fps;
    T.MatchedWindowSec = repmat(matchedSec,height(T),1);
    T.MatchedWindowFrames = repmat(nMatchFrames,height(T),1);
    T.MatchedPRE_StartFrame = repmat(preIdx(1),height(T),1);
    T.MatchedPRE_EndFrame = repmat(preIdx(end),height(T),1);
    T.MatchedPOST_StartFrame = repmat(postIdx(1),height(T),1);
    T.MatchedPOST_EndFrame = repmat(postIdx(end),height(T),1);

    matchedWindowSecEach(m) = matchedSec;
    matchedWindowFramesEach(m) = nMatchFrames;

    fprintf('%s matched window: %.2f s (%d frames) PRE vs POST\n', ...
            char(mouseIDs(m)),matchedSec,nMatchFrames);

    thisMouse = repmat(mouseIDs(m),height(T),1);
    thisDrug  = repmat(string(drug),height(T),1);

    T.MouseID = thisMouse;
    T.Drug = thisDrug;

    T = movevars(T,{'MouseID','Drug'},'Before',1);

    PooledBoutons = [PooledBoutons; T]; %#ok<AGROW>
end

nTotalBoutons = height(PooledBoutons);

pre  = PooledBoutons.MeanDFF_PRE_Matched;
post = PooledBoutons.MeanDFF_POST_Matched;
delta = PooledBoutons.DeltaDFF_Matched;

validPair = isfinite(pre) & isfinite(post);
validDelta = isfinite(pre) & isfinite(delta);

% Valid paired bouton values reused by multiple figures/statistics
preV = pre(validPair);
postV = post(validPair);

%% ------------------------------------------------------------------------
% 4. POOLED DESCRIPTIVE STATS
% -------------------------------------------------------------------------

try
    pooledWilcoxonP = signrank(pre(validPair),post(validPair));
catch
    pooledWilcoxonP = NaN;
end

if sum(validDelta) >= 3
    [pooledPearsonR,pooledPearsonP] = corr( ...
        pre(validDelta),delta(validDelta),'Type','Pearson');
else
    pooledPearsonR = NaN;
    pooledPearsonP = NaN;
end

%% ------------------------------------------------------------------------
% 5. FIGURE 1 - MOUSE-LEVEL PAIRED PRE vs POST WITH BOXPLOTS
% -------------------------------------------------------------------------
% Paper-oriented summary:
%   - boxplots show distribution across mice
%   - individual mice are plotted and paired with colored lines
%   - same mouse colors are reused in the individual-fit panel
%   - paired t-test annotation is added later after Stats is calculated

mousePrePlot = nan(nMice,1);
mousePostPlot = nan(nMice,1);

for m = 1:nMice
    idxM = PooledBoutons.MouseID == mouseIDs(m);
    mousePrePlot(m) = median(pre(idxM),'omitnan');
    mousePostPlot(m) = median(post(idxM),'omitnan');
end

fig1 = figure('Name','Mouse-level paired PRE vs POST','Color','w');
hold on;

mouseColors = lines(nMice);

% Boxplots first so raw paired data remain visually dominant
valsMouse = [mousePrePlot; mousePostPlot];
grpMouse = [ones(nMice,1); 2*ones(nMice,1)];

boxplot(valsMouse,grpMouse, ...
    'Labels',{'PRE',drug}, ...
    'Symbol','', ...
    'Widths',0.42);

% Make boxplot visually lighter
hBoxes = findobj(gca,'Tag','Box');
for k = 1:numel(hBoxes)
    set(hBoxes(k),'LineWidth',1.0,'Color',[0.55 0.55 0.55]);
end

hMedians = findobj(gca,'Tag','Median');
for k = 1:numel(hMedians)
    set(hMedians(k),'LineWidth',1.3,'Color',[0.25 0.25 0.25]);
end

hWhiskers = findobj(gca,'Tag','Whisker');
for k = 1:numel(hWhiskers)
    set(hWhiskers(k),'LineWidth',0.9,'Color',[0.65 0.65 0.65]);
end

hCaps = findobj(gca,'Tag','Cap');
for k = 1:numel(hCaps)
    set(hCaps(k),'LineWidth',0.9,'Color',[0.65 0.65 0.65]);
end

% Individual paired mice on top
for m = 1:nMice
    plot([1 2],[mousePrePlot(m) mousePostPlot(m)],'-', ...
        'Color',mouseColors(m,:), ...
        'LineWidth',1.8);

    scatter(1,mousePrePlot(m),70, ...
        'MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor','w', ...
        'LineWidth',0.7);

    scatter(2,mousePostPlot(m),70, ...
        'MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor','w', ...
        'LineWidth',0.7);
end

xlim([0.65 2.35]);
xticks([1 2]);
xticklabels({'PRE',drug});
ylabel('Median bouton DFF per mouse');
title(sprintf('%s | N = %d mice',drug,nMice),'Interpreter','none');
box off;

%% ------------------------------------------------------------------------
% 6. FIGURE 2 - POOLED PRE vs POST SCATTER
% -------------------------------------------------------------------------

fig2 = figure('Name','Pooled PRE vs POST','Color','w');

scatter(preV,postV,25,'filled');
hold on;

allVals = [preV;postV];
mn = min(allVals);
mx = max(allVals);

if mn == mx
    mn = mn - 1;
    mx = mx + 1;
end

plot([mn mx],[mn mx],'--','LineWidth',1.2);

xlabel('Mean DFF PRE drug');
ylabel('Mean DFF POST drug');
title(sprintf('%s | pooled | %d boutons from %d mice', ...
    drug,nTotalBoutons,nMice),'Interpreter','none');
axis square;
box off;

%% ------------------------------------------------------------------------
% 6B. FIGURE 2B - FRACTION OF BOUTONS DECREASED / INCREASED
% -------------------------------------------------------------------------
%
% A 100% stacked bar is shown for each mouse plus the pooled dataset.
% Classification is intentionally simple and transparent:
%   Decreased = POST < PRE
%   Increased = POST > PRE
% Exact equality is counted separately and reported, but not expected often.

ResponseSummary = table();

labelsResp = [mouseIDs; "POOLED"];
nBarsResp = numel(labelsResp);

pctDecrease = nan(nBarsResp,1);
pctIncrease = nan(nBarsResp,1);
pctEqual = nan(nBarsResp,1);

nDecrease = nan(nBarsResp,1);
nIncrease = nan(nBarsResp,1);
nEqual = nan(nBarsResp,1);
nTotalResp = nan(nBarsResp,1);

for m = 1:nMice

    idxM = PooledBoutons.MouseID == mouseIDs(m);

    preM = PooledBoutons.MeanDFF_PRE_Matched(idxM);
    postM = PooledBoutons.MeanDFF_POST_Matched(idxM);

    okM = isfinite(preM) & isfinite(postM);
    preM = preM(okM);
    postM = postM(okM);

    nTotalResp(m) = numel(preM);
    nDecrease(m) = sum(postM < preM);
    nIncrease(m) = sum(postM > preM);
    nEqual(m) = sum(postM == preM);

    pctDecrease(m) = 100*nDecrease(m)/nTotalResp(m);
    pctIncrease(m) = 100*nIncrease(m)/nTotalResp(m);
    pctEqual(m) = 100*nEqual(m)/nTotalResp(m);
end

% pooled
preP = pre(validPair);
postP = post(validPair);

m = nBarsResp;
nTotalResp(m) = numel(preP);
nDecrease(m) = sum(postP < preP);
nIncrease(m) = sum(postP > preP);
nEqual(m) = sum(postP == preP);

pctDecrease(m) = 100*nDecrease(m)/nTotalResp(m);
pctIncrease(m) = 100*nIncrease(m)/nTotalResp(m);
pctEqual(m) = 100*nEqual(m)/nTotalResp(m);

ResponseSummary = table( ...
    labelsResp, ...
    nTotalResp, ...
    nDecrease, ...
    pctDecrease, ...
    nIncrease, ...
    pctIncrease, ...
    nEqual, ...
    pctEqual, ...
    'VariableNames', { ...
    'MouseID', ...
    'N_Boutons', ...
    'N_Decreased', ...
    'Pct_Decreased', ...
    'N_Increased', ...
    'Pct_Increased', ...
    'N_Unchanged', ...
    'Pct_Unchanged'});

fig2b = figure('Name','Bouton direction fractions','Color','w');

stackVals = [pctDecrease pctIncrease];

bar(1:nBarsResp,stackVals,'stacked','BarWidth',0.72);
hold on;

ylim([0 100]);
xlim([0.4 nBarsResp+0.6]);
xticks(1:nBarsResp);
xticklabels(cellstr(labelsResp));
ylabel('% boutons');
title(sprintf('%s | direction of bouton change',drug),'Interpreter','none');
box off;

% Add percent labels inside each stack
for i = 1:nBarsResp

    if pctDecrease(i) > 6
        text(i,pctDecrease(i)/2, ...
            sprintf('%.1f%%\n%d/%d', ...
            pctDecrease(i),nDecrease(i),nTotalResp(i)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontSize',9);
    end

    if pctIncrease(i) > 6
        text(i,pctDecrease(i)+pctIncrease(i)/2, ...
            sprintf('%.1f%%\n%d/%d', ...
            pctIncrease(i),nIncrease(i),nTotalResp(i)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontSize',9);
    end
end

legend({'Decreased (POST < PRE)','Increased (POST > PRE)'}, ...
    'Location','southoutside');

%% ------------------------------------------------------------------------
% 7. FIGURE 3 - POOLED PRE ACTIVITY vs DeltaDFF
% -------------------------------------------------------------------------

fig3 = figure('Name','Pooled baseline vs drug effect','Color','w');

x = pre(validDelta);
y = delta(validDelta);

scatter(x,y,24,'filled');
hold on;
yline(0,'--');

pooledFit = [];

if numel(x) >= 3

    pooledFit = fitlm(x,y);

    xFit = linspace(min(x),max(x),250)';
    [yFit,yCI] = predict(pooledFit,xFit,'Alpha',0.05);

    fill([xFit;flipud(xFit)], ...
         [yCI(:,1);flipud(yCI(:,2))], ...
         [0.85 0.85 0.85], ...
         'EdgeColor','none', ...
         'FaceAlpha',0.5);

    scatter(x,y,24,'filled');
    plot(xFit,yFit,'k-','LineWidth',2);

    text(0.03,0.97, ...
        sprintf('Pearson r = %.3f, p = %.4g', ...
        pooledPearsonR,pooledPearsonP), ...
        'Units','normalized','VerticalAlignment','top');
end

xlabel('Mean DFF PRE drug');
ylabel('\DeltaDFF (POST - PRE)');
title(sprintf('%s | pooled boutons',drug),'Interpreter','none');
box off;

%% ------------------------------------------------------------------------
% 8. FIGURE 4 - PER-MOUSE PEARSON + FIT + 95% CI + 95% DATA ELLIPSE
% -------------------------------------------------------------------------

fig4 = figure('Name','Per-mouse baseline vs drug effect','Color','w');
hold on;
yline(0,'--','HandleVisibility','off');

mouseColors = lines(nMice);
legendHandles = gobjects(nMice,1);
legendText = strings(nMice,1);

MouseSummary = table();

for m = 1:nMice

    idx = PooledBoutons.MouseID == mouseIDs(m);

    xm = PooledBoutons.MeanDFF_PRE_Matched(idx);
    ym = PooledBoutons.DeltaDFF_Matched(idx);

    ok = isfinite(xm) & isfinite(ym);
    xm = xm(ok);
    ym = ym(ok);

    if numel(xm) >= 3

        [r,p] = corr(xm,ym,'Type','Pearson');
        mdl = fitlm(xm,ym);

        xFitM = linspace(min(xm),max(xm),160)';
        [yFitM,yCIM] = predict(mdl,xFitM,'Alpha',0.05);

        % 95% CI of fitted mean response
        fill([xFitM;flipud(xFitM)], ...
             [yCIM(:,1);flipud(yCIM(:,2))], ...
             mouseColors(m,:), ...
             'EdgeColor','none', ...
             'FaceAlpha',0.10, ...
             'HandleVisibility','off');

        % Individual boutons
        scatter(xm,ym,20, ...
            'MarkerFaceColor',mouseColors(m,:), ...
            'MarkerEdgeColor','none', ...
            'MarkerFaceAlpha',0.25, ...
            'HandleVisibility','off');

        % 95% bivariate data ellipse
        XY = [xm ym];
        muXY = mean(XY,1,'omitnan');
        covXY = cov(XY);

        if all(isfinite(covXY(:))) && rank(covXY) == 2
            [V,D] = eig(covXY);
            theta = linspace(0,2*pi,240);
            chi2_95_df2 = 5.991464547; % chi-square 95%, df = 2
            ellipseXY = V * sqrt(D*chi2_95_df2) * [cos(theta);sin(theta)];
            ellipseXY = ellipseXY + muXY';

            plot(ellipseXY(1,:),ellipseXY(2,:), ...
                '--','Color',mouseColors(m,:), ...
                'LineWidth',1.25, ...
                'HandleVisibility','off');
        end

        % Linear fit
        legendHandles(m) = plot(xFitM,yFitM, ...
            'Color',mouseColors(m,:), ...
            'LineWidth',2.2);

        legendText(m) = sprintf('%s: r = %.3f, p = %.3g, n = %d', ...
            mouseIDs(m),r,p,numel(xm));

        slope = mdl.Coefficients.Estimate(2);
        intercept = mdl.Coefficients.Estimate(1);
        R2 = mdl.Rsquared.Ordinary;

    else
        r = NaN;
        p = NaN;
        slope = NaN;
        intercept = NaN;
        R2 = NaN;

        legendHandles(m) = plot(NaN,NaN, ...
            'Color',mouseColors(m,:), ...
            'LineWidth',2);

        legendText(m) = sprintf('%s: insufficient data',mouseIDs(m));
    end

    meanPreMouse = mean(PooledBoutons.MeanDFF_PRE_Matched(idx),'omitnan');
    meanPostMouse = mean(PooledBoutons.MeanDFF_POST_Matched(idx),'omitnan');
    medianPreMouse = median(PooledBoutons.MeanDFF_PRE_Matched(idx),'omitnan');
    medianPostMouse = median(PooledBoutons.MeanDFF_POST_Matched(idx),'omitnan');
    meanDeltaMouse = mean(PooledBoutons.DeltaDFF_Matched(idx),'omitnan');
    medianDeltaMouse = median(PooledBoutons.DeltaDFF_Matched(idx),'omitnan');

    row = table( ...
        mouseIDs(m), ...
        nBoutonsEach(m), ...
        meanPreMouse,meanPostMouse,meanDeltaMouse, ...
        medianPreMouse,medianPostMouse,medianDeltaMouse, ...
        r,p,slope,intercept,R2, ...
        'VariableNames', { ...
        'MouseID','nBoutons', ...
        'MeanPRE','MeanPOST','MeanDelta', ...
        'MedianPRE','MedianPOST','MedianDelta', ...
        'PearsonR','PearsonP','Slope','Intercept','R2'});

    MouseSummary = [MouseSummary;row]; %#ok<AGROW>
end

xlabel('Mean DFF PRE drug');
ylabel('\DeltaDFF (POST - PRE)');
title(sprintf('%s | individual mouse fits + 95%% CI / ellipse',drug), ...
    'Interpreter','none');
legend(legendHandles,cellstr(legendText), ...
    'Location','best','Interpreter','none');
box off;

%% ------------------------------------------------------------------------
% 9. FIGURE 5 - MOUSE-LEVEL DELTA DFF
% -------------------------------------------------------------------------

fig5 = figure('Name','Mouse-level DeltaDFF','Color','w');
hold on;
yline(0,'--');

for m = 1:nMice
    scatter(m,MouseSummary.MedianDelta(m),70, ...
        'MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor',mouseColors(m,:));
end

xlim([0.5 nMice+0.5]);
xticks(1:nMice);
xticklabels(cellstr(mouseIDs));
ylabel('Median \DeltaDFF (POST - PRE)');
title(sprintf('%s | mouse-level effect size | N = %d mice',drug,nMice), ...
    'Interpreter','none');
box off;

%% ------------------------------------------------------------------------
% 10. FIGURE 6 - POOLED REM BEFORE vs REM+DRUG vs WAKE AFTER
% -------------------------------------------------------------------------

hasThreeStateVars = all(ismember( ...
    {'MeanDFF_REMBefore_3State', ...
     'MeanDFF_REMDrug_3State', ...
     'MeanDFF_WakeAfter_3State'}, ...
     PooledBoutons.Properties.VariableNames));

fig6 = [];

if hasThreeStateVars

    a = PooledBoutons.MeanDFF_REMBefore_3State;
    b = PooledBoutons.MeanDFF_REMDrug_3State;
    c = PooledBoutons.MeanDFF_WakeAfter_3State;

    ok3 = isfinite(a) & isfinite(b) & isfinite(c);

    a = a(ok3);
    b = b(ok3);
    c = c(ok3);

    fig6 = figure('Name','Pooled REM drug Wake','Color','w');
    hold on;

    for i = 1:numel(a)
        plot([1 2 3],[a(i) b(i) c(i)],'-','LineWidth',0.2);
    end

    scatter(ones(size(a)),a,14,'filled');
    scatter(2*ones(size(b)),b,14,'filled');
    scatter(3*ones(size(c)),c,14,'filled');

    vals3 = [a;b;c];
    grp3 = [ones(numel(a),1); ...
            2*ones(numel(b),1); ...
            3*ones(numel(c),1)];

    boxplot(vals3,grp3, ...
        'Labels',{'REM before','REM + drug','Wake after'}, ...
        'Symbol','');

    ylabel('Mean DFF');
    title(sprintf('%s | pooled boutons | %d mice',drug,nMice), ...
        'Interpreter','none');
    xlim([0.5 3.5]);
    box off;

    try
        pAB = signrank(a,b);
        pBC = signrank(b,c);
        pAC = signrank(a,c);

        text(0.03,0.97, ...
            sprintf(['Bouton-level descriptive tests\n' ...
                     'REM before vs REM+drug: p = %.4g\n' ...
                     'REM+drug vs Wake: p = %.4g\n' ...
                     'REM before vs Wake: p = %.4g'], ...
                     pAB,pBC,pAC), ...
            'Units','normalized','VerticalAlignment','top');
    catch
        pAB = NaN; pBC = NaN; pAC = NaN;
    end
else
    warning('Three-state variables not found. Figure 6 skipped.');
end

%% ------------------------------------------------------------------------
% 11. FIGURE 7 - POOLED DRUG-ALIGNED HEATMAP
% -------------------------------------------------------------------------

preAvailSec = nan(nMice,1);
postAvailSec = nan(nMice,1);

wakeDisplaySec = 30;

for m = 1:nMice

    R = MouseResults{m};

    preAvailSec(m) = ...
        (R.trigger.frame - R.REM.startFrame) / R.fps;

    if isfield(R,'controlStates') && ...
       isfield(R.controlStates,'nextWake') && ...
       isfinite(R.controlStates.nextWake.startFrame)

        wakeEndFrame = min( ...
            R.controlStates.nextWake.endFrame, ...
            R.controlStates.nextWake.startFrame + round(wakeDisplaySec*R.fps)-1);

        postAvailSec(m) = ...
            (wakeEndFrame - R.trigger.frame) / R.fps;
    else
        postAvailSec(m) = ...
            (R.REM.endFrame - R.trigger.frame) / R.fps;
    end
end

commonPreSec = min(preAvailSec);
commonPostSec = min(postAvailSec);

commonFPS = min(fpsAll);
commonTime = (-commonPreSec : 1/commonFPS : commonPostSec)';

heatmapAll = [];
heatmapMouse = strings(0,1);
preForSort = [];

wakeOnsetsSec = nan(nMice,1);

for m = 1:nMice

    R = MouseResults{m};

    originalTime = ((1:R.nFrames)' - R.trigger.frame) ./ R.fps;

    interpDFF = interp1(originalTime,R.DFF,commonTime,'linear',NaN);

    heatmapAll = [heatmapAll,interpDFF]; %#ok<AGROW>
    heatmapMouse = [heatmapMouse; ...
        repmat(mouseIDs(m),R.nBoutons,1)]; %#ok<AGROW>

    preForSort = [preForSort; ...
        R.BoutonMetrics.MeanDFF_PRE_Matched]; %#ok<AGROW>

    if isfield(R,'controlStates') && ...
       isfield(R.controlStates,'nextWake') && ...
       isfinite(R.controlStates.nextWake.startFrame)
        wakeOnsetsSec(m) = ...
            (R.controlStates.nextWake.startFrame-R.trigger.frame)/R.fps;
    end
end

[~,pooledOrder] = sort(preForSort,'descend');

fig7 = figure('Name','Pooled aligned heatmap','Color','w');

imagesc(commonTime,1:nTotalBoutons,heatmapAll(:,pooledOrder)');
axis xy;
hold on;
xline(0,'--','Drug','LineWidth',1.5);

if any(isfinite(wakeOnsetsSec))
    medianWakeOnset = median(wakeOnsetsSec,'omitnan');
    xline(medianWakeOnset,':','Median wake onset','LineWidth',1.5);
else
    medianWakeOnset = NaN;
end

xlabel('Time relative to drug trigger (s)');
ylabel('Pooled boutons (sorted by PRE-drug activity)');
title(sprintf('%s | pooled drug-aligned DFF heatmap | %d boutons / %d mice', ...
    drug,nTotalBoutons,nMice),'Interpreter','none');
colorbar;

%% ------------------------------------------------------------------------
% 11B. COMPREHENSIVE STATISTICS
% -------------------------------------------------------------------------
%
% Statistical hierarchy:
%   A) Bouton-level pooled tests = descriptive
%   B) Mouse-level tests = biological replication (N mice)
%   C) Linear mixed-effects models = main hierarchical inference
%
% Mixed models account for boutons nested within mouse.

Stats = struct;

%% A. Bouton-level pooled descriptive statistics

Stats.boutonLevel.nBoutons = nTotalBoutons;
Stats.boutonLevel.Wilcoxon_PREvsPOST_p = pooledWilcoxonP;
Stats.boutonLevel.Pearson_PREvsDelta_r = pooledPearsonR;
Stats.boutonLevel.Pearson_PREvsDelta_p = pooledPearsonP;

if ~isempty(pooledFit)
    Stats.boutonLevel.LinearFit_slope = pooledFit.Coefficients.Estimate(2);
    Stats.boutonLevel.LinearFit_intercept = pooledFit.Coefficients.Estimate(1);
    Stats.boutonLevel.LinearFit_R2 = pooledFit.Rsquared.Ordinary;
else
    Stats.boutonLevel.LinearFit_slope = NaN;
    Stats.boutonLevel.LinearFit_intercept = NaN;
    Stats.boutonLevel.LinearFit_R2 = NaN;
end

%% B. Mouse-level PRE vs POST statistics

mousePre = MouseSummary.MedianPRE;
mousePost = MouseSummary.MedianPOST;
mouseDelta = MouseSummary.MedianDelta;

validMouse = isfinite(mousePre) & isfinite(mousePost);
mousePreV = mousePre(validMouse);
mousePostV = mousePost(validMouse);
mouseDeltaV = mousePostV - mousePreV;

Stats.mouseLevel.N = numel(mousePreV);
Stats.mouseLevel.MedianPRE = median(mousePreV,'omitnan');
Stats.mouseLevel.MedianPOST = median(mousePostV,'omitnan');
Stats.mouseLevel.MeanDelta = mean(mouseDeltaV,'omitnan');
Stats.mouseLevel.MedianDelta = median(mouseDeltaV,'omitnan');

% Paired t-test
try
    [~,pMouseT,ciMouseT,statsMouseT] = ttest(mousePostV,mousePreV);
    Stats.mouseLevel.PairedT_p = pMouseT;
    Stats.mouseLevel.PairedT_t = statsMouseT.tstat;
    Stats.mouseLevel.PairedT_df = statsMouseT.df;
    Stats.mouseLevel.PairedT_CI95 = ciMouseT;
catch
    Stats.mouseLevel.PairedT_p = NaN;
    Stats.mouseLevel.PairedT_t = NaN;
    Stats.mouseLevel.PairedT_df = NaN;
    Stats.mouseLevel.PairedT_CI95 = [NaN NaN];
end

% Wilcoxon signed-rank
try
    Stats.mouseLevel.Wilcoxon_p = signrank(mousePostV,mousePreV);
catch
    Stats.mouseLevel.Wilcoxon_p = NaN;
end

% Paired Cohen's dz
sdDelta = std(mouseDeltaV,0,'omitnan');
if isfinite(sdDelta) && sdDelta > 0
    Stats.mouseLevel.Cohens_dz = mean(mouseDeltaV,'omitnan') / sdDelta;
else
    Stats.mouseLevel.Cohens_dz = NaN;
end

% Exact sign-flip permutation test on mean mouse delta
% With N=4 there are only 2^4 = 16 possible sign configurations.
nMouseStats = numel(mouseDeltaV);

if nMouseStats >= 1 && nMouseStats <= 20
    signs = dec2bin(0:(2^nMouseStats-1)) - '0';
    signs(signs==0) = -1;
    permMeans = mean(signs .* mouseDeltaV',2);
    observedMean = mean(mouseDeltaV,'omitnan');

    Stats.mouseLevel.SignFlip_observedMeanDelta = observedMean;
    Stats.mouseLevel.SignFlip_twoSided_p = ...
        mean(abs(permMeans) >= abs(observedMean) - eps);
else
    Stats.mouseLevel.SignFlip_observedMeanDelta = NaN;
    Stats.mouseLevel.SignFlip_twoSided_p = NaN;
end

%% C. Mixed-effects model 1:
% DFF ~ Condition + (1|MouseID)
%
% Main hierarchical test of PRE vs POST while accounting for boutons
% nested within mouse.

nRowsLME = 2*nTotalBoutons;

MouseID_long = [PooledBoutons.MouseID; PooledBoutons.MouseID];
Condition_long = [repmat("PRE",nTotalBoutons,1); ...
                  repmat("POST",nTotalBoutons,1)];
DFF_long = [pre; post];

LMEtable = table( ...
    categorical(MouseID_long), ...
    categorical(Condition_long,{'PRE','POST'}), ...
    DFF_long, ...
    'VariableNames',{'MouseID','Condition','DFF'});

LMEtable = rmmissing(LMEtable);

try
    lmeCondition = fitlme(LMEtable, ...
        'DFF ~ Condition + (1|MouseID)', ...
        'FitMethod','REML');

    Stats.mixedModel.Condition.formula = ...
        'DFF ~ Condition + (1|MouseID)';
    Stats.mixedModel.Condition.model = lmeCondition;

    coefCond = lmeCondition.Coefficients;

    % POST coefficient relative to PRE reference
    rowPost = contains(string(coefCond.Name),'Condition_POST');

    if any(rowPost)
        Stats.mixedModel.Condition.POST_Estimate = coefCond.Estimate(rowPost);
        Stats.mixedModel.Condition.POST_SE = coefCond.SE(rowPost);
        Stats.mixedModel.Condition.POST_t = coefCond.tStat(rowPost);
        Stats.mixedModel.Condition.POST_df = coefCond.DF(rowPost);
        Stats.mixedModel.Condition.POST_p = coefCond.pValue(rowPost);
        Stats.mixedModel.Condition.POST_CI95 = ...
            [coefCond.Lower(rowPost),coefCond.Upper(rowPost)];
    else
        Stats.mixedModel.Condition.POST_Estimate = NaN;
        Stats.mixedModel.Condition.POST_SE = NaN;
        Stats.mixedModel.Condition.POST_t = NaN;
        Stats.mixedModel.Condition.POST_df = NaN;
        Stats.mixedModel.Condition.POST_p = NaN;
        Stats.mixedModel.Condition.POST_CI95 = [NaN NaN];
    end

catch ME
    warning('BLAPharm:ConditionMixedModelFailed','%s',ME.message);
    lmeCondition = [];
    Stats.mixedModel.Condition.formula = ...
        'DFF ~ Condition + (1|MouseID)';
    Stats.mixedModel.Condition.POST_Estimate = NaN;
    Stats.mixedModel.Condition.POST_SE = NaN;
    Stats.mixedModel.Condition.POST_t = NaN;
    Stats.mixedModel.Condition.POST_df = NaN;
    Stats.mixedModel.Condition.POST_p = NaN;
    Stats.mixedModel.Condition.POST_CI95 = [NaN NaN];
end

%% D. Mixed-effects model 2:
% DeltaDFF ~ PRE + (1|MouseID)
%
% Tests whether pre-drug REM activity predicts pharmacological suppression
% while accounting for clustering of boutons within mouse.

DeltaTable = table( ...
    categorical(PooledBoutons.MouseID), ...
    pre, ...
    delta, ...
    'VariableNames',{'MouseID','PRE','DeltaDFF'});

DeltaTable = rmmissing(DeltaTable);

try
    lmeBaseline = fitlme(DeltaTable, ...
        'DeltaDFF ~ PRE + (1|MouseID)', ...
        'FitMethod','REML');

    Stats.mixedModel.Baseline.formula = ...
        'DeltaDFF ~ PRE + (1|MouseID)';
    Stats.mixedModel.Baseline.model = lmeBaseline;

    coefBase = lmeBaseline.Coefficients;
    rowPRE = strcmp(string(coefBase.Name),'PRE');

    Stats.mixedModel.Baseline.PRE_Estimate = coefBase.Estimate(rowPRE);
    Stats.mixedModel.Baseline.PRE_SE = coefBase.SE(rowPRE);
    Stats.mixedModel.Baseline.PRE_t = coefBase.tStat(rowPRE);
    Stats.mixedModel.Baseline.PRE_df = coefBase.DF(rowPRE);
    Stats.mixedModel.Baseline.PRE_p = coefBase.pValue(rowPRE);
    Stats.mixedModel.Baseline.PRE_CI95 = ...
        [coefBase.Lower(rowPRE),coefBase.Upper(rowPRE)];

catch ME
    warning('BLAPharm:BaselineMixedModelFailed','%s',ME.message);
    lmeBaseline = [];
    Stats.mixedModel.Baseline.formula = ...
        'DeltaDFF ~ PRE + (1|MouseID)';
    Stats.mixedModel.Baseline.PRE_Estimate = NaN;
    Stats.mixedModel.Baseline.PRE_SE = NaN;
    Stats.mixedModel.Baseline.PRE_t = NaN;
    Stats.mixedModel.Baseline.PRE_df = NaN;
    Stats.mixedModel.Baseline.PRE_p = NaN;
    Stats.mixedModel.Baseline.PRE_CI95 = [NaN NaN];
end

%% E. Optional mixed model with random slope for PRE
%
% This is exploratory. With only 4 mice it may be singular/unstable.
% The simpler random-intercept model above remains the default.

try
    lmeBaselineRandomSlope = fitlme(DeltaTable, ...
        'DeltaDFF ~ PRE + (PRE|MouseID)', ...
        'FitMethod','REML');

    Stats.mixedModel.BaselineRandomSlope.formula = ...
        'DeltaDFF ~ PRE + (PRE|MouseID)';
    Stats.mixedModel.BaselineRandomSlope.model = lmeBaselineRandomSlope;

    coefRS = lmeBaselineRandomSlope.Coefficients;
    rowPRERS = strcmp(string(coefRS.Name),'PRE');

    Stats.mixedModel.BaselineRandomSlope.PRE_Estimate = ...
        coefRS.Estimate(rowPRERS);
    Stats.mixedModel.BaselineRandomSlope.PRE_p = ...
        coefRS.pValue(rowPRERS);

catch
    lmeBaselineRandomSlope = [];
    Stats.mixedModel.BaselineRandomSlope.formula = ...
        'DeltaDFF ~ PRE + (PRE|MouseID)';
    Stats.mixedModel.BaselineRandomSlope.PRE_Estimate = NaN;
    Stats.mixedModel.BaselineRandomSlope.PRE_p = NaN;
end

%% F. Three-state hierarchical analysis:
% DFF ~ State + (1|MouseID)
%
% REM before / REM + drug / Wake after.

Stats.threeState = struct;

if hasThreeStateVars

    remBeforeAll = PooledBoutons.MeanDFF_REMBefore_3State;
    remDrugAll   = PooledBoutons.MeanDFF_REMDrug_3State;
    wakeAll      = PooledBoutons.MeanDFF_WakeAfter_3State;

    MouseState = [PooledBoutons.MouseID; ...
                  PooledBoutons.MouseID; ...
                  PooledBoutons.MouseID];

    State = [repmat("REM_before",nTotalBoutons,1); ...
             repmat("REM_drug",nTotalBoutons,1); ...
             repmat("Wake_after",nTotalBoutons,1)];

    DFFstate = [remBeforeAll; remDrugAll; wakeAll];

    StateTable = table( ...
        categorical(MouseState), ...
        categorical(State,{'REM_before','REM_drug','Wake_after'}), ...
        DFFstate, ...
        'VariableNames',{'MouseID','State','DFF'});

    StateTable = rmmissing(StateTable);

    try
        lmeState = fitlme(StateTable, ...
            'DFF ~ State + (1|MouseID)', ...
            'FitMethod','REML');

        Stats.threeState.formula = ...
            'DFF ~ State + (1|MouseID)';
        Stats.threeState.model = lmeState;

        coefState = lmeState.Coefficients;

        rowDrug = contains(string(coefState.Name),'State_REM_drug');
        rowWake = contains(string(coefState.Name),'State_Wake_after');

        if any(rowDrug)
            Stats.threeState.REMdrug_vs_REMbefore_Estimate = ...
                coefState.Estimate(rowDrug);
            Stats.threeState.REMdrug_vs_REMbefore_p = ...
                coefState.pValue(rowDrug);
        else
            Stats.threeState.REMdrug_vs_REMbefore_Estimate = NaN;
            Stats.threeState.REMdrug_vs_REMbefore_p = NaN;
        end

        if any(rowWake)
            Stats.threeState.Wake_vs_REMbefore_Estimate = ...
                coefState.Estimate(rowWake);
            Stats.threeState.Wake_vs_REMbefore_p = ...
                coefState.pValue(rowWake);
        else
            Stats.threeState.Wake_vs_REMbefore_Estimate = NaN;
            Stats.threeState.Wake_vs_REMbefore_p = NaN;
        end

        % Direct REM_drug vs Wake contrast using fixed-effect estimates
        % Re-level state so REM_drug becomes reference.
        StateTable2 = StateTable;
        StateTable2.State = reordercats(StateTable2.State, ...
            {'REM_drug','Wake_after','REM_before'});

        lmeStateDrugRef = fitlme(StateTable2, ...
            'DFF ~ State + (1|MouseID)', ...
            'FitMethod','REML');

        coefState2 = lmeStateDrugRef.Coefficients;
        rowWakeVsDrug = contains(string(coefState2.Name),'State_Wake_after');

        if any(rowWakeVsDrug)
            Stats.threeState.Wake_vs_REMdrug_Estimate = ...
                coefState2.Estimate(rowWakeVsDrug);
            Stats.threeState.Wake_vs_REMdrug_p = ...
                coefState2.pValue(rowWakeVsDrug);
        else
            Stats.threeState.Wake_vs_REMdrug_Estimate = NaN;
            Stats.threeState.Wake_vs_REMdrug_p = NaN;
        end

    catch ME
        warning('BLAPharm:ThreeStateMixedModelFailed','%s',ME.message);
        lmeState = [];
        lmeStateDrugRef = [];
    end
end

%% G. Publication-style statistical summary table

StatName = strings(0,1);
Level = strings(0,1);
Estimate = nan(0,1);
Statistic = strings(0,1);
PValue = nan(0,1);
N = nan(0,1);

% bouton pooled paired
StatName(end+1,1) = "PRE vs POST";
Level(end+1,1) = "Bouton pooled descriptive";
Estimate(end+1,1) = median(postV-preV,'omitnan');
Statistic(end+1,1) = "Wilcoxon signed-rank";
PValue(end+1,1) = pooledWilcoxonP;
N(end+1,1) = numel(preV);

% mouse-level paired t
StatName(end+1,1) = "PRE vs POST";
Level(end+1,1) = "Mouse";
Estimate(end+1,1) = mean(mouseDeltaV,'omitnan');
Statistic(end+1,1) = "Paired t-test";
PValue(end+1,1) = Stats.mouseLevel.PairedT_p;
N(end+1,1) = Stats.mouseLevel.N;

% mouse-level Wilcoxon
StatName(end+1,1) = "PRE vs POST";
Level(end+1,1) = "Mouse";
Estimate(end+1,1) = median(mouseDeltaV,'omitnan');
Statistic(end+1,1) = "Wilcoxon signed-rank";
PValue(end+1,1) = Stats.mouseLevel.Wilcoxon_p;
N(end+1,1) = Stats.mouseLevel.N;

% exact sign flip
StatName(end+1,1) = "PRE vs POST";
Level(end+1,1) = "Mouse";
Estimate(end+1,1) = Stats.mouseLevel.SignFlip_observedMeanDelta;
Statistic(end+1,1) = "Exact sign-flip";
PValue(end+1,1) = Stats.mouseLevel.SignFlip_twoSided_p;
N(end+1,1) = Stats.mouseLevel.N;

% mixed model condition
StatName(end+1,1) = "PRE vs POST";
Level(end+1,1) = "Hierarchical";
Estimate(end+1,1) = Stats.mixedModel.Condition.POST_Estimate;
Statistic(end+1,1) = "LME: Condition + (1|Mouse)";
PValue(end+1,1) = Stats.mixedModel.Condition.POST_p;
N(end+1,1) = nTotalBoutons;

% pooled Pearson
StatName(end+1,1) = "PRE predicts DeltaDFF";
Level(end+1,1) = "Bouton pooled descriptive";
Estimate(end+1,1) = pooledPearsonR;
Statistic(end+1,1) = "Pearson r";
PValue(end+1,1) = pooledPearsonP;
N(end+1,1) = sum(validDelta);

% hierarchical baseline slope
StatName(end+1,1) = "PRE predicts DeltaDFF";
Level(end+1,1) = "Hierarchical";
Estimate(end+1,1) = Stats.mixedModel.Baseline.PRE_Estimate;
Statistic(end+1,1) = "LME: PRE + (1|Mouse)";
PValue(end+1,1) = Stats.mixedModel.Baseline.PRE_p;
N(end+1,1) = sum(validDelta);

StatisticalSummary = table( ...
    StatName,Level,Estimate,Statistic,PValue,N);


% Add statistics to key figures after models are fitted

% Figure 1: paired t-test is the displayed mouse-level statistic
if exist('fig1','var') && isgraphics(fig1)
    figure(fig1);
    ax = gca;

    yAll = [mousePreV;mousePostV];
    yr = max(yAll)-min(yAll);
    if yr == 0 || ~isfinite(yr), yr = 1; end
    yBracket = max(yAll) + 0.12*yr;
    yTick = 0.035*yr;

    plot(ax,[1 1 2 2], ...
        [yBracket-yTick yBracket yBracket yBracket-yTick], ...
        'k-','LineWidth',1.2);

    pT = Stats.mouseLevel.PairedT_p;
    if pT < 0.0001
        starText = '****';
    elseif pT < 0.001
        starText = '***';
    elseif pT < 0.01
        starText = '**';
    elseif pT < 0.05
        starText = '*';
    else
        starText = 'ns';
    end

    text(ax,1.5,yBracket+0.025*yr,starText, ...
        'HorizontalAlignment','center', ...
        'FontSize',14,'FontWeight','bold');

    text(ax,0.03,0.97, ...
        sprintf('Paired t-test: p = %.4g; d_z = %.2f', ...
        Stats.mouseLevel.PairedT_p,Stats.mouseLevel.Cohens_dz), ...
        'Units','normalized','VerticalAlignment','top');

    ylim(ax,[min(yAll)-0.10*yr, yBracket+0.18*yr]);
end

if exist('fig3','var') && isgraphics(fig3)
    figure(fig3);
    ax = gca;
    text(ax,0.03,0.91, ...
        sprintf('LME PRE effect: p = %.4g', ...
        Stats.mixedModel.Baseline.PRE_p), ...
        'Units','normalized','VerticalAlignment','top');
end

if exist('fig5','var') && isgraphics(fig5)
    figure(fig5);
    ax = gca;
    text(ax,0.03,0.97, ...
        sprintf(['N = %d mice | mean \\Delta = %.3f\n' ...
                 'Paired t p = %.4g | d_z = %.2f'], ...
        Stats.mouseLevel.N, ...
        Stats.mouseLevel.MeanDelta, ...
        Stats.mouseLevel.PairedT_p, ...
        Stats.mouseLevel.Cohens_dz), ...
        'Units','normalized','VerticalAlignment','top');
end

%% ------------------------------------------------------------------------
% 12. SAVE GROUP OUTPUT
% -------------------------------------------------------------------------

safeDrug = regexprep(drug,'[^a-zA-Z0-9_-]','_');
baseName = sprintf('%s_GroupAnalysis_%dMice_%dBoutons', ...
    safeDrug,nMice,nTotalBoutons);

GroupResults = struct;
GroupResults.drug = drug;
GroupResults.nMice = nMice;
GroupResults.mouseIDs = mouseIDs;
GroupResults.nBoutonsEach = nBoutonsEach;
GroupResults.nTotalBoutons = nTotalBoutons;
GroupResults.matchedWindowSecEach = matchedWindowSecEach;
GroupResults.matchedWindowFramesEach = matchedWindowFramesEach;
GroupResults.matchedWindowTargetSec = 20;
GroupResults.PooledBoutons = PooledBoutons;
GroupResults.MouseSummary = MouseSummary;
GroupResults.ResponseSummary = ResponseSummary;
GroupResults.Stats = Stats;
GroupResults.StatisticalSummary = StatisticalSummary;

GroupResults.pooled.boutonWilcoxonP = pooledWilcoxonP;
GroupResults.pooled.PearsonR = pooledPearsonR;
GroupResults.pooled.PearsonP = pooledPearsonP;

if ~isempty(pooledFit)
    GroupResults.pooled.fitSlope = pooledFit.Coefficients.Estimate(2);
    GroupResults.pooled.fitIntercept = pooledFit.Coefficients.Estimate(1);
    GroupResults.pooled.R2 = pooledFit.Rsquared.Ordinary;
else
    GroupResults.pooled.fitSlope = NaN;
    GroupResults.pooled.fitIntercept = NaN;
    GroupResults.pooled.R2 = NaN;
end

GroupResults.heatmap.commonTime = commonTime;
GroupResults.heatmap.data = heatmapAll;
GroupResults.heatmap.order = pooledOrder;
GroupResults.heatmap.mouseID = heatmapMouse;
GroupResults.heatmap.medianWakeOnsetSec = medianWakeOnset;

save(fullfile(folder,[baseName '.mat']), ...
    'GroupResults','-v7.3');

writetable(PooledBoutons, ...
    fullfile(folder,[baseName '_PooledBoutons.csv']));

writetable(MouseSummary, ...
    fullfile(folder,[baseName '_MouseSummary.csv']));

writetable(StatisticalSummary, ...
    fullfile(folder,[baseName '_StatisticalSummary.csv']));

% -------------------------------------------------------------------------
% Excel source-data workbook (Prism-ready)
% -------------------------------------------------------------------------
excelFile = fullfile(folder,[baseName '_SourceData.xlsx']);

% Sheet 1: paired mouse data for GraphPad Prism
PrismPaired = table( ...
    MouseSummary.MouseID, ...
    MouseSummary.MedianPRE, ...
    MouseSummary.MedianPOST, ...
    MouseSummary.MedianDelta, ...
    'VariableNames',{'MouseID','PRE','POST','Delta_POST_minus_PRE'});

writetable(PrismPaired,excelFile,'Sheet','Mouse_Paired_Data');

% Sheet 2: full mouse statistics
writetable(MouseSummary,excelFile,'Sheet','Individual_Mouse_Fits');

% Sheet 3: statistical summary
writetable(StatisticalSummary,excelFile,'Sheet','Statistics');

% Sheet 4: all pooled bouton source data
writetable(PooledBoutons,excelFile,'Sheet','Pooled_Boutons');

% Sheet 5: bouton direction fractions
writetable(ResponseSummary,excelFile,'Sheet','Bouton_Direction');

% Sheet 6: matched-window metadata
MatchedWindows = table( ...
    mouseIDs, ...
    matchedWindowSecEach, ...
    matchedWindowFramesEach, ...
    'VariableNames',{'MouseID','MatchedWindowSec','MatchedWindowFrames'});

writetable(MatchedWindows,excelFile,'Sheet','Matched_Windows');

% Sheet 7: simple notes for Prism / source-data interpretation
Notes = table( ...
    ["Biological N"; ...
     "Primary mouse-level plot"; ...
     "GraphPad Prism test"; ...
     "Hierarchical analysis"; ...
     "Bouton-level pooled tests"], ...
    [sprintf("%d mice",nMice); ...
     "Median bouton DFF per mouse, paired PRE vs POST from strictly matched local windows"; ...
     "Two-tailed paired t-test on PRE and POST columns"; ...
     "Linear mixed-effects model with MouseID as random effect"; ...
     "Descriptive; boutons are nested within mice"], ...
    'VariableNames',{'Item','Description'});

writetable(Notes,excelFile,'Sheet','README');

saveas(fig1,fullfile(folder,[baseName '_01_PooledPaired.fig']));
saveas(fig2,fullfile(folder,[baseName '_02_PooledPrePost.fig']));
saveas(fig2b,fullfile(folder,[baseName '_02B_BoutonDirection.fig']));
saveas(fig3,fullfile(folder,[baseName '_03_PooledBaselineVsEffect.fig']));
saveas(fig4,fullfile(folder,[baseName '_04_IndividualMouseFits.fig']));
saveas(fig5,fullfile(folder,[baseName '_05_MouseLevelPrePost.fig']));
if ~isempty(fig6)
    saveas(fig6,fullfile(folder,[baseName '_06_PooledREMDrugWake.fig']));
end
saveas(fig7,fullfile(folder,[baseName '_07_PooledHeatmap.fig']));

exportgraphics(fig1,fullfile(folder,[baseName '_01_PooledPaired.png']), ...
    'Resolution',300);
exportgraphics(fig2,fullfile(folder,[baseName '_02_PooledPrePost.png']), ...
    'Resolution',300);
exportgraphics(fig2b,fullfile(folder,[baseName '_02B_BoutonDirection.png']), ...
    'Resolution',300);
exportgraphics(fig3,fullfile(folder,[baseName '_03_PooledBaselineVsEffect.png']), ...
    'Resolution',300);
exportgraphics(fig4,fullfile(folder,[baseName '_04_IndividualMouseFits.png']), ...
    'Resolution',300);
exportgraphics(fig5,fullfile(folder,[baseName '_05_MouseLevelPrePost.png']), ...
    'Resolution',300);
if ~isempty(fig6)
    exportgraphics(fig6,fullfile(folder,[baseName '_06_PooledREMDrugWake.png']), ...
        'Resolution',300);
end
exportgraphics(fig7,fullfile(folder,[baseName '_07_PooledHeatmap.png']), ...
    'Resolution',300);

% Vector PDF exports for paper figure assembly
exportgraphics(fig1,fullfile(folder,[baseName '_01_PooledPaired.pdf']), ...
    'ContentType','vector');
exportgraphics(fig2,fullfile(folder,[baseName '_02_PooledPrePost.pdf']), ...
    'ContentType','vector');
exportgraphics(fig2b,fullfile(folder,[baseName '_02B_BoutonDirection.pdf']), ...
    'ContentType','vector');
exportgraphics(fig3,fullfile(folder,[baseName '_03_PooledBaselineVsEffect.pdf']), ...
    'ContentType','vector');
exportgraphics(fig4,fullfile(folder,[baseName '_04_IndividualMouseFits.pdf']), ...
    'ContentType','vector');
exportgraphics(fig5,fullfile(folder,[baseName '_05_MouseLevelPrePost.pdf']), ...
    'ContentType','vector');
if ~isempty(fig6)
    exportgraphics(fig6,fullfile(folder,[baseName '_06_PooledREMDrugWake.pdf']), ...
        'ContentType','vector');
end
exportgraphics(fig7,fullfile(folder,[baseName '_07_PooledHeatmap.pdf']), ...
    'ContentType','vector');

%% ------------------------------------------------------------------------
% 13. COMMAND-WINDOW SUMMARY
% -------------------------------------------------------------------------

fprintf('\n============================================================\n');
fprintf(' BLA PHARMACOLOGY GROUP ANALYSIS\n');
fprintf('============================================================\n');
fprintf('Drug:             %s\n',drug);
fprintf('Mice:             %d\n',nMice);
fprintf('Total boutons:    %d\n',nTotalBoutons);
fprintf('Mouse IDs:        %s\n',strjoin(cellstr(mouseIDs),', '));
fprintf('Matched windows:  %s s\n',mat2str(matchedWindowSecEach',3));
fprintf('\nBouton-level pooled descriptive statistics:\n');
fprintf('PRE vs POST Wilcoxon p = %.4g\n',pooledWilcoxonP);
fprintf('PRE vs DeltaDFF Pearson r = %.4f, p = %.4g\n', ...
    pooledPearsonR,pooledPearsonP);

fprintf('\nHierarchical statistics:\n');
fprintf('LME PRE vs POST: beta = %.4f, p = %.4g\n', ...
    Stats.mixedModel.Condition.POST_Estimate, ...
    Stats.mixedModel.Condition.POST_p);
fprintf('LME PRE predicts DeltaDFF: beta = %.4f, p = %.4g\n', ...
    Stats.mixedModel.Baseline.PRE_Estimate, ...
    Stats.mixedModel.Baseline.PRE_p);

fprintf('\nMouse-level statistics (N = %d):\n',Stats.mouseLevel.N);
fprintf('Paired t-test p = %.4g, Cohen dz = %.3f\n', ...
    Stats.mouseLevel.PairedT_p,Stats.mouseLevel.Cohens_dz);
fprintf('Wilcoxon p = %.4g\n',Stats.mouseLevel.Wilcoxon_p);
fprintf('Exact sign-flip p = %.4g\n', ...
    Stats.mouseLevel.SignFlip_twoSided_p);

fprintf('\nBouton direction summary:\n');
for m = 1:height(ResponseSummary)
    fprintf('%s: decreased %.1f%% (%d/%d), increased %.1f%% (%d/%d)\n', ...
        char(ResponseSummary.MouseID(m)), ...
        ResponseSummary.Pct_Decreased(m), ...
        ResponseSummary.N_Decreased(m), ...
        ResponseSummary.N_Boutons(m), ...
        ResponseSummary.Pct_Increased(m), ...
        ResponseSummary.N_Increased(m), ...
        ResponseSummary.N_Boutons(m));
end

fprintf('\nIndividual mouse Pearson correlations:\n');
for m = 1:height(MouseSummary)
    fprintf('%s: r = %.4f, p = %.4g, slope = %.4f, n = %d boutons\n', ...
        char(MouseSummary.MouseID(m)), ...
        MouseSummary.PearsonR(m), ...
        MouseSummary.PearsonP(m), ...
        MouseSummary.Slope(m), ...
        MouseSummary.nBoutons(m));
end
fprintf('============================================================\n\n');

msgbox(sprintf(['Group analysis completed.\n\n' ...
                '%d mice\n%d pooled boutons\n\n' ...
                'Outputs saved in:\n%s'], ...
                nMice,nTotalBoutons,folder), ...
                'Done');
