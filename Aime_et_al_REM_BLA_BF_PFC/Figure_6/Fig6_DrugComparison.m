%% Fig6_DrugComparison.m
% Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep
% Aime et al. | Figure 6
% Sleep, Memory & Emotions Lab, University of Bern, Switzerland
% Paired mouse-level comparison of mecamylamine and AF-DX 384.
% See README.md for input requirements and analysis workflow.

clear; clc; close all;

%% ------------------------------------------------------------------------
% PUBLICATION STYLE
% -------------------------------------------------------------------------
set(groot,'defaultAxesFontName','Arial');
set(groot,'defaultAxesFontSize',11);
set(groot,'defaultAxesLineWidth',1);
set(groot,'defaultLineLineWidth',1.5);
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesBox','off');

%% ------------------------------------------------------------------------
% 1. SELECT THE FOLDER CONTAINING BOTH DRUGS
% -------------------------------------------------------------------------
folder = uigetdir(pwd,'Select folder containing Mecamylamine + AFDX384 .mat files');
if isequal(folder,0)
    error('No folder selected.');
end

% Locate input MAT files using the supported naming patterns.
D = dir(fullfile(folder,'*_BLA_PharmAnalysis_*.mat'));
if isempty(D)
    D = dir(fullfile(folder,'*_BLA_PharmAnalysis.mat'));
end
if isempty(D)
    error('No BLA pharmacology analysis .mat files found in selected folder.');
end

fprintf('\nFound %d candidate files.\n',numel(D));

%% ------------------------------------------------------------------------
% 2. LOAD + VALIDATE + BUILD MASTER BOUTON TABLE
% -------------------------------------------------------------------------
AllBoutons = table();
FileSummary = table();

for i = 1:numel(D)

    fpath = fullfile(folder,D(i).name);
    S = load(fpath);

    if ~isfield(S,'Results')
        warning('BLAPharmCompare:SkipNoResults', ...
            'Skipping %s: variable Results not found.',D(i).name);
        continue;
    end

    R = S.Results;

    req = {'mouseID','drug','BoutonMetrics'};
    missingReq = req(~isfield(R,req));
    if ~isempty(missingReq)
        warning('BLAPharmCompare:SkipMissingFields', ...
            'Skipping %s: missing %s.',D(i).name,strjoin(missingReq,', '));
        continue;
    end

    T = R.BoutonMetrics;
    varsNeeded = {'MeanDFF_PRE_Matched','MeanDFF_POST_Matched','DeltaDFF_Matched'};
    if ~all(ismember(varsNeeded,T.Properties.VariableNames))
        warning('BLAPharmCompare:SkipMissingMetrics', ...
            'Skipping %s: matched PRE/POST/Delta fields not found.',D(i).name);
        continue;
    end

    mouseID = string(R.mouseID);
    drugRaw = string(R.drug);
    drug = normalizeDrugName(drugRaw,D(i).name);

    if ~(drug == "Mecamylamine" || drug == "AFDX384")
        fprintf('Skipping unrelated drug file: %s (%s)\n',D(i).name,drugRaw);
        continue;
    end

    nB = height(T);
    T.MouseID = repmat(mouseID,nB,1);
    T.Drug = repmat(drug,nB,1);
    T.FileName = repmat(string(D(i).name),nB,1);
    T.OriginalBoutonID = (1:nB)';

    T = movevars(T,{'MouseID','Drug','FileName','OriginalBoutonID'},'Before',1);
    AllBoutons = [AllBoutons; T]; %#ok<AGROW>

    pre = T.MeanDFF_PRE_Matched;
    post = T.MeanDFF_POST_Matched;
    delta = T.DeltaDFF_Matched;

    ok = isfinite(pre) & isfinite(post) & isfinite(delta);
    pre = pre(ok); post = post(ok); delta = delta(ok);

    nValid = numel(delta);
    nInc = sum(delta > 0);
    nDec = sum(delta < 0);
    nEq  = sum(delta == 0);

    row = table(mouseID,drug,string(D(i).name),nValid, ...
        median(pre,'omitnan'),median(post,'omitnan'),median(delta,'omitnan'), ...
        mean(delta,'omitnan'), ...
        nInc,100*nInc/max(nValid,1), ...
        nDec,100*nDec/max(nValid,1), ...
        nEq,100*nEq/max(nValid,1), ...
        'VariableNames',{'MouseID','Drug','FileName','nBoutons', ...
        'MedianPRE','MedianPOST','MedianDelta','MeanDelta', ...
        'N_Increased','Pct_Increased','N_Decreased','Pct_Decreased', ...
        'N_Unchanged','Pct_Unchanged'});

    FileSummary = [FileSummary; row]; %#ok<AGROW>
end

if isempty(FileSummary)
    error('No valid Mecamylamine/AFDX384 files were loaded.');
end

% Prevent accidental duplicate mouse-drug sessions.
key = FileSummary.MouseID + "|" + FileSummary.Drug;
if numel(unique(key)) ~= height(FileSummary)
    error(['Duplicate MouseID + Drug combinations found. ' ...
        'Keep only one final analysis file per mouse/drug in this folder.']);
end

%% ------------------------------------------------------------------------
% 3. MATCH THE SAME MICE ACROSS DRUGS
% -------------------------------------------------------------------------
mecaRows = FileSummary.Drug == "Mecamylamine";
afdxRows = FileSummary.Drug == "AFDX384";

mecaMice = FileSummary.MouseID(mecaRows);
afdxMice = FileSummary.MouseID(afdxRows);

commonMice = intersect(mecaMice,afdxMice,'stable');

if isempty(commonMice)
    error('No mice have both Mecamylamine and AFDX384 data.');
end

fprintf('Matched mice across drugs: %s\n',strjoin(cellstr(commonMice),', '));
fprintf('N matched mice = %d\n\n',numel(commonMice));

MouseCompare = table();

for m = 1:numel(commonMice)

    id = commonMice(m);
    rM = FileSummary(FileSummary.MouseID==id & FileSummary.Drug=="Mecamylamine",:);
    rA = FileSummary(FileSummary.MouseID==id & FileSummary.Drug=="AFDX384",:);

    row = table(id, ...
        rM.nBoutons,rM.MedianPRE,rM.MedianPOST,rM.MedianDelta,rM.MeanDelta, ...
        rM.Pct_Increased,rM.Pct_Decreased, ...
        rA.nBoutons,rA.MedianPRE,rA.MedianPOST,rA.MedianDelta,rA.MeanDelta, ...
        rA.Pct_Increased,rA.Pct_Decreased, ...
        rA.MedianDelta-rM.MedianDelta, ...
        'VariableNames',{'MouseID', ...
        'Meca_nBoutons','Meca_PRE','Meca_POST','Meca_Delta','Meca_MeanDelta', ...
        'Meca_PctIncreased','Meca_PctDecreased', ...
        'AFDX_nBoutons','AFDX_PRE','AFDX_POST','AFDX_Delta','AFDX_MeanDelta', ...
        'AFDX_PctIncreased','AFDX_PctDecreased', ...
        'Difference_AFDX_minus_Meca'});

    MouseCompare = [MouseCompare;row]; %#ok<AGROW>
end

nMice = height(MouseCompare);
mecaDelta = MouseCompare.Meca_Delta;
afdxDelta = MouseCompare.AFDX_Delta;
drugDiff = afdxDelta - mecaDelta;

%% ------------------------------------------------------------------------
% 4. PRIMARY MOUSE-LEVEL STATISTICS
% -------------------------------------------------------------------------
Stats = struct();
Stats.nMatchedMice = nMice;

% Paired t-test: AFDX delta vs Meca delta
try
    [~,pDrugT,ciDrugT,stDrugT] = ttest(afdxDelta,mecaDelta);
catch
    pDrugT=NaN; ciDrugT=[NaN NaN];
    stDrugT=struct('tstat',NaN,'df',NaN);
end

sdDiff = std(drugDiff,0,'omitnan');
if isfinite(sdDiff) && sdDiff>0
    dzDrug = mean(drugDiff,'omitnan')/sdDiff;
else
    dzDrug = NaN;
end

try
    pDrugWilcoxon = signrank(afdxDelta,mecaDelta);
catch
    pDrugWilcoxon = NaN;
end

pDrugSignFlip = exactSignFlipP(drugDiff);

Stats.mouseLevel.MeanDifference_AFDXminusMeca = mean(drugDiff,'omitnan');
Stats.mouseLevel.MedianDifference_AFDXminusMeca = median(drugDiff,'omitnan');
Stats.mouseLevel.PairedT_p = pDrugT;
Stats.mouseLevel.PairedT_t = stDrugT.tstat;
Stats.mouseLevel.PairedT_df = stDrugT.df;
Stats.mouseLevel.PairedT_CI95 = ciDrugT;
Stats.mouseLevel.Cohens_dz = dzDrug;
Stats.mouseLevel.Wilcoxon_p = pDrugWilcoxon;
Stats.mouseLevel.ExactSignFlip_p = pDrugSignFlip;

% Mouse-level comparison of % increased boutons
pctM = MouseCompare.Meca_PctIncreased;
pctA = MouseCompare.AFDX_PctIncreased;
try
    [~,pPctT,ciPctT,stPctT] = ttest(pctA,pctM);
catch
    pPctT=NaN; ciPctT=[NaN NaN];
    stPctT=struct('tstat',NaN,'df',NaN);
end
try
    pPctW = signrank(pctA,pctM);
catch
    pPctW = NaN;
end

Stats.mouseLevel.PctIncreased.PairedT_p = pPctT;
Stats.mouseLevel.PctIncreased.PairedT_t = stPctT.tstat;
Stats.mouseLevel.PctIncreased.PairedT_df = stPctT.df;
Stats.mouseLevel.PctIncreased.PairedT_CI95 = ciPctT;
Stats.mouseLevel.PctIncreased.Wilcoxon_p = pPctW;

%% ------------------------------------------------------------------------
% 5. HIERARCHICAL DRUG x CONDITION MODEL
% -------------------------------------------------------------------------
% Boutons are different across drug days, therefore BoutonUnit is unique
% within Mouse x Drug. PRE and POST remain paired within each bouton.
valid = isfinite(AllBoutons.MeanDFF_PRE_Matched) & ...
        isfinite(AllBoutons.MeanDFF_POST_Matched) & ...
        (AllBoutons.Drug=="Mecamylamine" | AllBoutons.Drug=="AFDX384");

TB = AllBoutons(valid,:);

n = height(TB);
mouseLong = [TB.MouseID; TB.MouseID];
drugLong = [TB.Drug; TB.Drug];
condLong = [repmat("PRE",n,1); repmat("POST",n,1)];
dffLong = [TB.MeanDFF_PRE_Matched; TB.MeanDFF_POST_Matched];

boutonUnitBase = TB.MouseID + "_" + TB.Drug + "_B" + string(TB.OriginalBoutonID);
boutonUnitLong = [boutonUnitBase; boutonUnitBase];

LMEinteractionTable = table( ...
    categorical(mouseLong), ...
    categorical(drugLong,{'Mecamylamine','AFDX384'}), ...
    categorical(condLong,{'PRE','POST'}), ...
    categorical(boutonUnitLong), ...
    dffLong, ...
    'VariableNames',{'MouseID','Drug','Condition','BoutonUnit','DFF'});
LMEinteractionTable = rmmissing(LMEinteractionTable);

try
    lmeDrugCondition = fitlme(LMEinteractionTable, ...
        'DFF ~ Drug*Condition + (1|MouseID) + (1|BoutonUnit)', ...
        'FitMethod','REML');

    coefDC = lmeDrugCondition.Coefficients;
    interactionRow = contains(string(coefDC.Name),'Drug_AFDX384:Condition_POST') | ...
                     contains(string(coefDC.Name),'Condition_POST:Drug_AFDX384');

    if any(interactionRow)
        Stats.hierarchical.DrugConditionInteraction_Estimate = coefDC.Estimate(interactionRow);
        Stats.hierarchical.DrugConditionInteraction_SE = coefDC.SE(interactionRow);
        Stats.hierarchical.DrugConditionInteraction_t = coefDC.tStat(interactionRow);
        Stats.hierarchical.DrugConditionInteraction_df = coefDC.DF(interactionRow);
        Stats.hierarchical.DrugConditionInteraction_p = coefDC.pValue(interactionRow);
        Stats.hierarchical.DrugConditionInteraction_CI95 = ...
            [coefDC.Lower(interactionRow) coefDC.Upper(interactionRow)];
    else
        Stats.hierarchical.DrugConditionInteraction_Estimate = NaN;
        Stats.hierarchical.DrugConditionInteraction_p = NaN;
    end
catch ME
    warning('BLAPharmCompare:DrugConditionLME','%s',ME.message);
    lmeDrugCondition = [];
    Stats.hierarchical.DrugConditionInteraction_Estimate = NaN;
    Stats.hierarchical.DrugConditionInteraction_p = NaN;
end

%% ------------------------------------------------------------------------
% 6. HIERARCHICAL BASELINE-DEPENDENCE: PRE x DRUG
% -------------------------------------------------------------------------
okD = isfinite(TB.MeanDFF_PRE_Matched) & isfinite(TB.DeltaDFF_Matched);

SlopeTable = table( ...
    categorical(TB.MouseID(okD)), ...
    categorical(TB.Drug(okD),{'Mecamylamine','AFDX384'}), ...
    TB.MeanDFF_PRE_Matched(okD), ...
    TB.DeltaDFF_Matched(okD), ...
    'VariableNames',{'MouseID','Drug','PRE','DeltaDFF'});

try
    lmeSlope = fitlme(SlopeTable, ...
        'DeltaDFF ~ PRE*Drug + (1|MouseID)', ...
        'FitMethod','REML');

    coefSlope = lmeSlope.Coefficients;
    intSlopeRow = contains(string(coefSlope.Name),'PRE:Drug_AFDX384') | ...
                  contains(string(coefSlope.Name),'Drug_AFDX384:PRE');

    if any(intSlopeRow)
        Stats.hierarchical.PREbyDrugInteraction_Estimate = coefSlope.Estimate(intSlopeRow);
        Stats.hierarchical.PREbyDrugInteraction_SE = coefSlope.SE(intSlopeRow);
        Stats.hierarchical.PREbyDrugInteraction_t = coefSlope.tStat(intSlopeRow);
        Stats.hierarchical.PREbyDrugInteraction_df = coefSlope.DF(intSlopeRow);
        Stats.hierarchical.PREbyDrugInteraction_p = coefSlope.pValue(intSlopeRow);
        Stats.hierarchical.PREbyDrugInteraction_CI95 = ...
            [coefSlope.Lower(intSlopeRow) coefSlope.Upper(intSlopeRow)];
    else
        Stats.hierarchical.PREbyDrugInteraction_Estimate = NaN;
        Stats.hierarchical.PREbyDrugInteraction_p = NaN;
    end
catch ME
    warning('BLAPharmCompare:SlopeLME','%s',ME.message);
    lmeSlope = [];
    Stats.hierarchical.PREbyDrugInteraction_Estimate = NaN;
    Stats.hierarchical.PREbyDrugInteraction_p = NaN;
end

%% ------------------------------------------------------------------------
% COLORS
% -------------------------------------------------------------------------
mouseColors = lines(nMice);
drugColors = lines(2);
mecaColor = drugColors(1,:);
afdxColor = drugColors(2,:);

%% ------------------------------------------------------------------------
% FIGURE 1 - PRIMARY: PAIRED DRUG EFFECT AT MOUSE LEVEL
% -------------------------------------------------------------------------
fig1 = figure('Name','Mecamylamine vs AFDX384 - mouse Delta','Color','w');
hold on;

vals = [mecaDelta; afdxDelta];
grp  = [ones(nMice,1); 2*ones(nMice,1)];
boxplot(vals,grp,'Labels',{'Mecamylamine','AFDX384'},'Symbol','','Widths',0.42);

lightenBoxplot(gca);

for m = 1:nMice
    plot([1 2],[mecaDelta(m) afdxDelta(m)],'-', ...
        'Color',mouseColors(m,:),'LineWidth',1.8);
    scatter(1,mecaDelta(m),75,'filled', ...
        'MarkerFaceColor',mouseColors(m,:),'MarkerEdgeColor','w');
    scatter(2,afdxDelta(m),75,'filled', ...
        'MarkerFaceColor',mouseColors(m,:),'MarkerEdgeColor','w');
end

yline(0,'--','HandleVisibility','off');
ylabel('Median \DeltaDFF (POST - PRE)');
title(sprintf('Direct drug comparison | N = %d matched mice',nMice));

addPBracket(gca,1,2,pDrugT);
text(0.03,0.97,sprintf(['Paired t-test: p = %.4g, d_z = %.2f\n' ...
    'Mean AFDX - Meca = %.3f\nExact sign-flip p = %.4g'], ...
    pDrugT,dzDrug,mean(drugDiff,'omitnan'),pDrugSignFlip), ...
    'Units','normalized','VerticalAlignment','top');

xlim([0.65 2.35]); box off;

%% ------------------------------------------------------------------------
% FIGURE 2 - WITHIN-MOUSE QUADRANT PLOT
% -------------------------------------------------------------------------
fig2 = figure('Name','Within-mouse opposite drug effects','Color','w');
hold on;

for m = 1:nMice
    scatter(mecaDelta(m),afdxDelta(m),90,'filled', ...
        'MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor','w','LineWidth',0.7);
    text(mecaDelta(m),afdxDelta(m),['  ' char(MouseCompare.MouseID(m))], ...
        'FontSize',9,'VerticalAlignment','middle');
end

xline(0,'--'); yline(0,'--');
xlabel('Mecamylamine median \DeltaDFF');
ylabel('AFDX384 median \DeltaDFF');
title('Within-mouse pharmacological effect');

allQ = [mecaDelta;afdxDelta];
qMin = min(allQ); qMax = max(allQ);
pad = max(0.1,0.12*(qMax-qMin+eps));
xlim([min(mecaDelta)-pad max(mecaDelta)+pad]);
ylim([min(afdxDelta)-pad max(afdxDelta)+pad]);
axis square; box off;

%% ------------------------------------------------------------------------
% FIGURE 3 - PRE vs POST BOUTON SCATTERS SIDE-BY-SIDE
% SAME X/Y SCALE AND SAME LIMITS FOR BOTH DRUGS
% -------------------------------------------------------------------------
fig3 = figure('Name','PRE vs POST by drug','Color','w');
tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

drugsPlot = ["Mecamylamine","AFDX384"];

% Determine one common range using PRE and POST values from BOTH drugs.
allXY = [];
for d = 1:2
    idx = TB.Drug == drugsPlot(d);
    xTmp = TB.MeanDFF_PRE_Matched(idx);
    yTmp = TB.MeanDFF_POST_Matched(idx);
    okTmp = isfinite(xTmp) & isfinite(yTmp);
    allXY = [allXY; xTmp(okTmp); yTmp(okTmp)]; %#ok<AGROW>
end

globalMin = min(allXY);
globalMax = max(allXY);

if globalMax == globalMin
    globalMin = globalMin - 1;
    globalMax = globalMax + 1;
end

% Add a small symmetric visual margin.
padXY = 0.04 * (globalMax - globalMin);
commonLims = [globalMin-padXY, globalMax+padXY];

for d = 1:2
    nexttile;
    idx = TB.Drug == drugsPlot(d);
    x = TB.MeanDFF_PRE_Matched(idx);
    y = TB.MeanDFF_POST_Matched(idx);
    ok = isfinite(x)&isfinite(y); x=x(ok); y=y(ok);

    scatter(x,y,20,'filled','MarkerFaceAlpha',0.55);
    hold on;

    % Identity line across the exact common plotting range.
    plot(commonLims,commonLims,'--','LineWidth',1.2);

    xlabel('Mean DFF PRE');
    ylabel('Mean DFF POST');
    title(sprintf('%s | n = %d boutons',drugsPlot(d),numel(x)),'Interpreter','none');

    % Crucial: identical numerical limits on x and y, in BOTH panels.
    xlim(commonLims);
    ylim(commonLims);

    % One unit on x has the same physical size as one unit on y.
    axis square;
    axis equal;

    % axis equal can slightly modify limits, so force them once more.
    xlim(commonLims);
    ylim(commonLims);

    box off;
end

title(tl,'Bouton-level PRE \rightarrow POST shift');

%% ------------------------------------------------------------------------
% FIGURE 4 - ECDF OF BOUTON DeltaDFF
% -------------------------------------------------------------------------
fig4 = figure('Name','DeltaDFF ECDF comparison','Color','w');
hold on;

for d = 1:2
    idx = TB.Drug == drugsPlot(d);
    x = TB.DeltaDFF_Matched(idx);
    x = sort(x(isfinite(x)));
    F = (1:numel(x))'/numel(x);

    if d==1, c=mecaColor; else, c=afdxColor; end
    stairs(x,F,'Color',c,'LineWidth',2.2);
end

xline(0,'--','HandleVisibility','off');
xlabel('\DeltaDFF (POST - PRE)');
ylabel('Cumulative fraction of boutons');
title('Distribution of pharmacological effects');
legend({'Mecamylamine','AFDX384'},'Location','best');
ylim([0 1]); box off;

%% ------------------------------------------------------------------------
% FIGURE 5 - MOUSE-LEVEL % INCREASED BOUTONS
% -------------------------------------------------------------------------
fig5 = figure('Name','Responder fraction by mouse','Color','w');
hold on;

valsPct = [pctM; pctA];
grpPct = [ones(nMice,1);2*ones(nMice,1)];
boxplot(valsPct,grpPct,'Labels',{'Mecamylamine','AFDX384'},'Symbol','','Widths',0.42);
lightenBoxplot(gca);

for m = 1:nMice
    plot([1 2],[pctM(m) pctA(m)],'-', ...
        'Color',mouseColors(m,:),'LineWidth',1.8);
    scatter(1,pctM(m),75,'filled','MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor','w');
    scatter(2,pctA(m),75,'filled','MarkerFaceColor',mouseColors(m,:), ...
        'MarkerEdgeColor','w');
end

ylabel('% boutons increased (POST > PRE)');
title('Direction of bouton response | mouse-level comparison');
ylim([0 100]); xlim([0.65 2.35]); box off;

text(0.03,0.97,sprintf('Paired t-test: p = %.4g\nWilcoxon: p = %.4g', ...
    pPctT,pPctW),'Units','normalized','VerticalAlignment','top');

%% ------------------------------------------------------------------------
% FIGURE 6 - BASELINE DEPENDENCE BY DRUG
% -------------------------------------------------------------------------
fig6 = figure('Name','Baseline dependence by drug','Color','w');
tl6 = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

for d = 1:2

    nexttile;
    idx = TB.Drug == drugsPlot(d);
    x = TB.MeanDFF_PRE_Matched(idx);
    y = TB.DeltaDFF_Matched(idx);
    ok = isfinite(x)&isfinite(y); x=x(ok); y=y(ok);

    scatter(x,y,18,'filled','MarkerFaceAlpha',0.45);
    hold on;
    yline(0,'--');

    if numel(x)>=3
        mdl = fitlm(x,y);
        xF = linspace(min(x),max(x),200)';
        [yF,yCI] = predict(mdl,xF,'Alpha',0.05);
        fill([xF;flipud(xF)],[yCI(:,1);flipud(yCI(:,2))], ...
            [0.85 0.85 0.85],'EdgeColor','none','FaceAlpha',0.5);
        scatter(x,y,18,'filled','MarkerFaceAlpha',0.45);
        plot(xF,yF,'k-','LineWidth',2);

        [r,p] = corr(x,y,'Type','Pearson');
        text(0.03,0.97,sprintf('r = %.3f, p = %.4g',r,p), ...
            'Units','normalized','VerticalAlignment','top');
    end

    xlabel('Mean DFF PRE');
    ylabel('\DeltaDFF (POST - PRE)');
    title(drugsPlot(d),'Interpreter','none');
    box off;
end

title(tl6,sprintf('Baseline dependence | PRE x Drug interaction p = %.4g', ...
    Stats.hierarchical.PREbyDrugInteraction_p));

%% ------------------------------------------------------------------------
% 7. SAVE SOURCE TABLES + RESULTS
% -------------------------------------------------------------------------
baseName = sprintf('Mecamylamine_vs_AFDX384_%dMatchedMice',nMice);

ComparisonResults = struct();
ComparisonResults.MouseCompare = MouseCompare;
ComparisonResults.FileSummary = FileSummary;
ComparisonResults.AllBoutons = AllBoutons;
ComparisonResults.Stats = Stats;

if exist('lmeDrugCondition','var') && ~isempty(lmeDrugCondition)
    ComparisonResults.Models.DrugCondition = lmeDrugCondition;
else
    ComparisonResults.Models.DrugCondition = [];
end
if exist('lmeSlope','var') && ~isempty(lmeSlope)
    ComparisonResults.Models.BaselineDrug = lmeSlope;
else
    ComparisonResults.Models.BaselineDrug = [];
end

save(fullfile(folder,[baseName '.mat']),'ComparisonResults','-v7.3');

csvFile = fullfile(folder,[baseName '_MouseComparison.csv']);
writetable(MouseCompare,csvFile);

excelFile = fullfile(folder,[baseName '_SourceData.xlsx']);
writetable(MouseCompare,excelFile,'Sheet','Mouse_Comparison');
writetable(FileSummary,excelFile,'Sheet','File_Summary');

% Bouton source sheets split by drug
BoutonMeca = AllBoutons(AllBoutons.Drug=="Mecamylamine",:);
BoutonAFDX = AllBoutons(AllBoutons.Drug=="AFDX384",:);
writetable(BoutonMeca,excelFile,'Sheet','Meca_Boutons');
writetable(BoutonAFDX,excelFile,'Sheet','AFDX_Boutons');

% Compact statistics sheet
StatName = [ ...
    "Mouse Delta: AFDX vs Meca"; ...
    "Mouse Delta: AFDX vs Meca"; ...
    "Mouse Delta: AFDX vs Meca"; ...
    "Hierarchical Drug x Condition"; ...
    "Mouse % increased: AFDX vs Meca"; ...
    "Baseline dependence PRE x Drug"];

Test = [ ...
    "Paired t-test"; ...
    "Wilcoxon signed-rank"; ...
    "Exact sign-flip"; ...
    "LME interaction"; ...
    "Paired t-test"; ...
    "LME interaction"];

Estimate = [ ...
    mean(drugDiff,'omitnan'); ...
    median(drugDiff,'omitnan'); ...
    mean(drugDiff,'omitnan'); ...
    Stats.hierarchical.DrugConditionInteraction_Estimate; ...
    mean(pctA-pctM,'omitnan'); ...
    Stats.hierarchical.PREbyDrugInteraction_Estimate];

PValue = [ ...
    pDrugT; ...
    pDrugWilcoxon; ...
    pDrugSignFlip; ...
    Stats.hierarchical.DrugConditionInteraction_p; ...
    pPctT; ...
    Stats.hierarchical.PREbyDrugInteraction_p];

N = [nMice;nMice;nMice;height(LMEinteractionTable);nMice;height(SlopeTable)];

StatisticsTable = table(StatName,Test,Estimate,PValue,N);
writetable(StatisticsTable,excelFile,'Sheet','Statistics');

%% ------------------------------------------------------------------------
% 8. SAVE FIGURES
% -------------------------------------------------------------------------
figs = {fig1,fig2,fig3,fig4,fig5,fig6};
names = { ...
    '01_MousePairedDelta', ...
    '02_WithinMouseQuadrant', ...
    '03_PrePostByDrug', ...
    '04_DeltaECDF', ...
    '05_PctIncreased_MouseLevel', ...
    '06_BaselineDependence'};

for k = 1:numel(figs)
    savefig(figs{k},fullfile(folder,[baseName '_' names{k} '.fig']));
    exportgraphics(figs{k},fullfile(folder,[baseName '_' names{k} '.png']), ...
        'Resolution',300);
    exportgraphics(figs{k},fullfile(folder,[baseName '_' names{k} '.pdf']), ...
        'ContentType','vector');
end

%% ------------------------------------------------------------------------
% 9. COMMAND-WINDOW SUMMARY
% -------------------------------------------------------------------------
fprintf('\n============================================================\n');
fprintf(' MECAMYLAMINE vs AFDX384 DIRECT COMPARISON\n');
fprintf('============================================================\n');
fprintf('Matched mice: %d\n',nMice);
fprintf('Mouse IDs: %s\n\n',strjoin(cellstr(MouseCompare.MouseID),', '));

fprintf('PRIMARY MOUSE-LEVEL COMPARISON OF MEDIAN DeltaDFF\n');
fprintf('Mecamylamine mean mouse Delta = %.4f\n',mean(mecaDelta,'omitnan'));
fprintf('AFDX384      mean mouse Delta = %.4f\n',mean(afdxDelta,'omitnan'));
fprintf('AFDX - Meca mean difference   = %.4f\n',mean(drugDiff,'omitnan'));
fprintf('Paired t-test: t(%g) = %.4f, p = %.4g\n', ...
    stDrugT.df,stDrugT.tstat,pDrugT);
fprintf('Cohen dz = %.3f\n',dzDrug);
fprintf('Wilcoxon p = %.4g\n',pDrugWilcoxon);
fprintf('Exact sign-flip p = %.4g\n\n',pDrugSignFlip);

fprintf('HIERARCHICAL DRUG x CONDITION INTERACTION\n');
fprintf('Estimate = %.4f, p = %.4g\n\n', ...
    Stats.hierarchical.DrugConditionInteraction_Estimate, ...
    Stats.hierarchical.DrugConditionInteraction_p);

fprintf('MOUSE-LEVEL %% INCREASED BOUTONS\n');
fprintf('Mecamylamine = %.1f%% +/- %.1f%% SD\n',mean(pctM),std(pctM));
fprintf('AFDX384      = %.1f%% +/- %.1f%% SD\n',mean(pctA),std(pctA));
fprintf('Paired t-test p = %.4g\n\n',pPctT);

fprintf('BASELINE DEPENDENCE: PRE x DRUG INTERACTION\n');
fprintf('Estimate = %.4f, p = %.4g\n', ...
    Stats.hierarchical.PREbyDrugInteraction_Estimate, ...
    Stats.hierarchical.PREbyDrugInteraction_p);

fprintf('\nOutputs saved in:\n%s\n',folder);
fprintf('============================================================\n\n');

msgbox(sprintf(['Mecamylamine vs AFDX384 comparison completed.\n\n' ...
    '%d matched mice\n\nOutputs saved in:\n%s'],nMice,folder), ...
    'Done');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function drug = normalizeDrugName(drugRaw,fileName)
    s = lower(string(drugRaw) + " " + string(fileName));
    if contains(s,'mecam')
        drug = "Mecamylamine";
    elseif contains(s,'afdx') || contains(s,'af-dx')
        drug = "AFDX384";
    else
        drug = string(drugRaw);
    end
end

function p = exactSignFlipP(x)
    x = x(isfinite(x));
    n = numel(x);
    if n<1 || n>20
        p = NaN;
        return;
    end
    signs = dec2bin(0:(2^n-1))-'0';
    signs(signs==0) = -1;
    permMeans = mean(signs.*x',2);
    obs = mean(x);
    p = mean(abs(permMeans)>=abs(obs)-eps);
end

function lightenBoxplot(ax)
    hBoxes = findobj(ax,'Tag','Box');
    for k=1:numel(hBoxes)
        set(hBoxes(k),'LineWidth',1.0,'Color',[0.55 0.55 0.55]);
    end
    hMed = findobj(ax,'Tag','Median');
    for k=1:numel(hMed)
        set(hMed(k),'LineWidth',1.3,'Color',[0.25 0.25 0.25]);
    end
    hWh = findobj(ax,'Tag','Whisker');
    for k=1:numel(hWh)
        set(hWh(k),'LineWidth',0.9,'Color',[0.65 0.65 0.65]);
    end
    hCap = findobj(ax,'Tag','Cap');
    for k=1:numel(hCap)
        set(hCap(k),'LineWidth',0.9,'Color',[0.65 0.65 0.65]);
    end
end

function addPBracket(ax,x1,x2,p)
    yl = ylim(ax);
    yr = yl(2)-yl(1);
    if yr<=0 || ~isfinite(yr), yr=1; end

    dataMax = max(ylim(ax));
    y = dataMax + 0.04*yr;
    tick = 0.025*yr;

    plot(ax,[x1 x1 x2 x2],[y-tick y y y-tick],'k-','LineWidth',1.2);

    if p<0.0001
        txt='****';
    elseif p<0.001
        txt='***';
    elseif p<0.01
        txt='**';
    elseif p<0.05
        txt='*';
    else
        txt='ns';
    end

    text(ax,(x1+x2)/2,y+0.02*yr,txt,'HorizontalAlignment','center', ...
        'FontSize',14,'FontWeight','bold');

    ylim(ax,[yl(1), y+0.10*yr]);
end
