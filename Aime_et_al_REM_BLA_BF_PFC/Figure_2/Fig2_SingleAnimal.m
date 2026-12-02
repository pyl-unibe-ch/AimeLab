%% Figure 2: single-animal cue classification and REM event detection
% Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep
% Aime et al. | Sleep, Memory & Emotions Lab, University of Bern
% Contact: mattia.aime@unibe.ch
% Original analysis preserved; see README.md for input and output details.
% Definition C (z >= 2.5 for >= 3 frames) is used in the manuscript.
% Definition B is retained for additional exploratory outputs only.
% Run once per animal on the prepared FC + REM DFF matrix.

clear; clc; close all;

%% =========================================================
% 1) PARAMETERS
%% =========================================================
fs = 3;
FC_end = 2596;
REM_start = 2597;

SI_threshold = 0.1;
activity_percentile = 60;
nLastTrials = 3;

defs = struct( ...
    'name',      {'A_z2_1s','B_z2_1p33s','C_z2p5_1s'}, ...
    'label',     {'z>=2 for >=1.0 s','z>=2 for >=1.33 s','z>=2.5 for >=1.0 s'}, ...
    'zThr',      {2.0,2.0,2.5}, ...
    'minFrames', {3,4,3});

defaultDef = 2; % B = z>=2 for >=4 frames (~1.33 s)

%% =========================================================
% 2) LOAD DFF
%% =========================================================
[file,path] = uigetfile('*.mat','Select DFF.mat');
if isequal(file,0), error('No file selected.'); end

S = load(fullfile(path,file));
fn = fieldnames(S);

DFF = [];
loadedName = '';
for k = 1:numel(fn)
    x = S.(fn{k});
    if isnumeric(x) && ismatrix(x)
        DFF = x;
        loadedName = fn{k};
        break
    end
end

if isempty(DFF)
    error('No numeric 2D matrix found in selected MAT file.');
end

[n1,n2] = size(DFF);
if n1 < n2
    DFF = DFF';
end
[nFrames,nROI] = size(DFF);

if nFrames < REM_start
    error('The file has fewer than %d frames.',REM_start);
end

fprintf('\nLoaded: %s\n',file);
fprintf('Variable: %s\n',loadedName);
fprintf('Final size: %d frames x %d ROI\n',nFrames,nROI);

DFF_FC  = DFF(1:FC_end,:);
DFF_REM = DFF(REM_start:end,:);
nFramesREM = size(DFF_REM,1);
REM_duration_s = nFramesREM/fs;

%% =========================================================
% 3) FC TIMELINE
%% =========================================================
labels = { ...
    'BSL_pre', ...
    'CSplus_1','SHK_1','ITI_1', ...
    'CSminus_1','ITI_2', ...
    'CSplus_2','SHK_2','ITI_3', ...
    'CSminus_2','ITI_4', ...
    'CSplus_3','SHK_3','ITI_5', ...
    'CSminus_3','ITI_6', ...
    'CSplus_4','SHK_4','ITI_7', ...
    'CSminus_4','ITI_8', ...
    'CSplus_5','SHK_5','ITI_9', ...
    'CSminus_5','BSL_post'};

durSec = [ ...
    60, ...
    30,2,70, ...
    30,40, ...
    30,2,65, ...
    30,35, ...
    30,2,55, ...
    30,45, ...
    30,2,75, ...
    30,40, ...
    30,2,60, ...
    30,10];

startSec = zeros(numel(durSec),1);
endSec = zeros(numel(durSec),1);
curr = 0;

for i = 1:numel(durSec)
    startSec(i) = curr;
    endSec(i) = curr + durSec(i);
    curr = endSec(i);
end

eventTable = table(labels(:),durSec(:),startSec,endSec, ...
    'VariableNames',{'Label','Duration_s','Start_s','End_s'});

eventTable.Start_frame = floor(eventTable.Start_s*fs)+1;
eventTable.End_frame   = floor(eventTable.End_s*fs);
eventTable.End_frame(eventTable.End_frame>FC_end)=FC_end;

CSplusTable  = eventTable(startsWith(eventTable.Label,'CSplus'),:);
CSminusTable = eventTable(startsWith(eventTable.Label,'CSminus'),:);

%% =========================================================
% 4) FC RESPONSES / SELECTIVITY
%% =========================================================
nCSplus = height(CSplusTable);
nCSminus = height(CSminusTable);

CSplus_trials  = nan(nROI,nCSplus);
CSminus_trials = nan(nROI,nCSminus);

for roi = 1:nROI
    for t = 1:nCSplus
        tr = DFF_FC(CSplusTable.Start_frame(t):CSplusTable.End_frame(t),roi);
        CSplus_trials(roi,t) = mean(max(tr,0),'omitnan');
    end

    for t = 1:nCSminus
        tr = DFF_FC(CSminusTable.Start_frame(t):CSminusTable.End_frame(t),roi);
        CSminus_trials(roi,t) = mean(max(tr,0),'omitnan');
    end
end

plusIdx  = (nCSplus-nLastTrials+1):nCSplus;
minusIdx = (nCSminus-nLastTrials+1):nCSminus;

CSplus_resp  = mean(CSplus_trials(:,plusIdx),2,'omitnan');
CSminus_resp = mean(CSminus_trials(:,minusIdx),2,'omitnan');

SI_fc = (CSplus_resp-CSminus_resp) ./ ...
        (abs(CSplus_resp)+abs(CSminus_resp)+eps);

maxResp_fc = max(CSplus_resp,CSminus_resp);
activity_thr = prctile(maxResp_fc,activity_percentile);

isActive = maxResp_fc > activity_thr;
isCSplus = isActive & SI_fc >  SI_threshold;
isCSminus = isActive & SI_fc < -SI_threshold;
isNeutral = isActive & ~isCSplus & ~isCSminus;
isSelective = isCSplus | isCSminus;

fprintf('\nFC classification:\n');
fprintf('  Active:  %d / %d\n',sum(isActive),nROI);
fprintf('  CS+:     %d\n',sum(isCSplus));
fprintf('  CS-:     %d\n',sum(isCSminus));
fprintf('  Neutral: %d\n',sum(isNeutral));

%% =========================================================
% 5) REM Z-SCORE
%% =========================================================
REM_z = nan(size(DFF_REM));

for roi = 1:nROI
    tr = DFF_REM(:,roi);
    mu = mean(tr,'omitnan');
    sd = std(tr,[],'omitnan');

    if sd==0 || isnan(sd)
        REM_z(:,roi)=0;
    else
        REM_z(:,roi)=(tr-mu)./sd;
    end
end

%% =========================================================
% 6) DETECT SUSTAINED EVENTS FOR EACH DEFINITION
%% =========================================================
nDefs = numel(defs);

EverActiveByDef = false(nROI,nDefs);
EventCountByDef = zeros(nROI,nDefs);
EventFractionByDef = zeros(nROI,nDefs);
TotalDurationByDef = zeros(nROI,nDefs);
MeanDurationByDef = zeros(nROI,nDefs);
MaxDurationByDef = zeros(nROI,nDefs);
PeakZByDef = nan(nROI,nDefs);
EventMagnitudeByDef = zeros(nROI,nDefs);

EventStartsByDef = cell(nROI,nDefs);
EventEndsByDef = cell(nROI,nDefs);

for d = 1:nDefs
    zThr = defs(d).zThr;
    minF = defs(d).minFrames;

    for roi = 1:nROI
        z = REM_z(:,roi);

        above = z >= zThr;
        dd = diff([false; above; false]);
        starts = find(dd==1);
        stops = find(dd==-1)-1;
        lens = stops-starts+1;

        keep = lens >= minF;
        starts = starts(keep);
        stops = stops(keep);
        lens = stops-starts+1;

        accepted = false(nFramesREM,1);
        peakList = [];

        for e = 1:numel(starts)
            accepted(starts(e):stops(e)) = true;
            peakList(end+1,1) = max(z(starts(e):stops(e)),[],'omitnan'); %#ok<AGROW>
        end

        EventStartsByDef{roi,d} = starts;
        EventEndsByDef{roi,d} = stops;

        EverActiveByDef(roi,d) = ~isempty(starts);
        EventCountByDef(roi,d) = numel(starts);
        EventFractionByDef(roi,d) = mean(accepted);
        TotalDurationByDef(roi,d) = sum(lens)/fs;

        if ~isempty(lens)
            MeanDurationByDef(roi,d) = mean(lens)/fs;
            MaxDurationByDef(roi,d) = max(lens)/fs;
        end

        if ~isempty(peakList)
            PeakZByDef(roi,d) = max(peakList);
        end

        mag = max(z-zThr,0);
        mag(~accepted)=0;
        EventMagnitudeByDef(roi,d) = sum(mag,'omitnan')/nFramesREM;
    end
end

%% =========================================================
% 7) DEFAULT DEFINITION B
%% =========================================================
REM_Robust = EverActiveByDef(:,defaultDef);
REM_RobustEventCount = EventCountByDef(:,defaultDef);
REM_RobustEventFraction = EventFractionByDef(:,defaultDef);
REM_RobustTotalDuration_s = TotalDurationByDef(:,defaultDef);
REM_RobustMeanDuration_s = MeanDurationByDef(:,defaultDef);
REM_RobustMaxDuration_s = MaxDurationByDef(:,defaultDef);
REM_RobustPeakZ = PeakZByDef(:,defaultDef);
REM_RobustEventMagnitude = EventMagnitudeByDef(:,defaultDef);

%% =========================================================
% 8) MAIN BOUTON TABLE
%% =========================================================
ROI = (1:nROI)';

FC_Identity = strings(nROI,1);
FC_Identity(:) = "Inactive";
FC_Identity(isNeutral) = "Neutral";
FC_Identity(isCSplus) = "CS+";
FC_Identity(isCSminus) = "CS-";

BoutonTable = table( ...
    ROI,FC_Identity,logical(isActive),logical(isSelective), ...
    CSplus_resp,CSminus_resp,SI_fc, ...
    EverActiveByDef(:,1),EverActiveByDef(:,2),EverActiveByDef(:,3), ...
    EventCountByDef(:,1),EventCountByDef(:,2),EventCountByDef(:,3), ...
    EventFractionByDef(:,1),EventFractionByDef(:,2),EventFractionByDef(:,3), ...
    TotalDurationByDef(:,1),TotalDurationByDef(:,2),TotalDurationByDef(:,3), ...
    EventMagnitudeByDef(:,1),EventMagnitudeByDef(:,2),EventMagnitudeByDef(:,3), ...
    REM_Robust,REM_RobustEventCount,REM_RobustEventFraction, ...
    REM_RobustTotalDuration_s,REM_RobustMeanDuration_s, ...
    REM_RobustMaxDuration_s,REM_RobustPeakZ,REM_RobustEventMagnitude, ...
    'VariableNames',{ ...
    'DFF_ROI_Number','FC_Identity','IsActive','IsSelective', ...
    'CSplus_Response','CSminus_Response','FC_SelectivityIndex', ...
    'A_Reactivated','B_Reactivated','C_Reactivated', ...
    'A_EventCount','B_EventCount','C_EventCount', ...
    'A_EventFraction','B_EventFraction','C_EventFraction', ...
    'A_TotalDuration_s','B_TotalDuration_s','C_TotalDuration_s', ...
    'A_EventMagnitude','B_EventMagnitude','C_EventMagnitude', ...
    'Robust_Reactivated_B','Robust_EventCount_B','Robust_EventFraction_B', ...
    'Robust_TotalDuration_s_B','Robust_MeanDuration_s_B', ...
    'Robust_MaxDuration_s_B','Robust_PeakZ_B','Robust_EventMagnitude_B'});

%% =========================================================
% 9) SUMMARY TABLE
%% =========================================================
defName = string({defs.name})';
defLabel = string({defs.label})';

Nplus = repmat(sum(isCSplus),nDefs,1);
Nminus = repmat(sum(isCSminus),nDefs,1);

ReactPlus = zeros(nDefs,1);
ReactMinus = zeros(nDefs,1);
Pplus = zeros(nDefs,1);
Pminus = zeros(nDefs,1);

MedianCountPlus = zeros(nDefs,1);
MedianCountMinus = zeros(nDefs,1);
MedianBurdenPlus = zeros(nDefs,1);
MedianBurdenMinus = zeros(nDefs,1);

for d=1:nDefs
    ReactPlus(d) = sum(isCSplus & EverActiveByDef(:,d));
    ReactMinus(d) = sum(isCSminus & EverActiveByDef(:,d));

    Pplus(d) = mean(EverActiveByDef(isCSplus,d));
    Pminus(d) = mean(EverActiveByDef(isCSminus,d));

    MedianCountPlus(d) = median(EventCountByDef(isCSplus,d),'omitnan');
    MedianCountMinus(d) = median(EventCountByDef(isCSminus,d),'omitnan');

    MedianBurdenPlus(d) = median(EventFractionByDef(isCSplus,d),'omitnan');
    MedianBurdenMinus(d) = median(EventFractionByDef(isCSminus,d),'omitnan');
end

DefinitionSummary = table( ...
    defName,defLabel,Nminus,ReactMinus,Pminus,Nplus,ReactPlus,Pplus, ...
    MedianCountMinus,MedianCountPlus,MedianBurdenMinus,MedianBurdenPlus, ...
    'VariableNames',{ ...
    'Definition','Criterion', ...
    'N_CSminus','Reactivated_CSminus','P_CSminus', ...
    'N_CSplus','Reactivated_CSplus','P_CSplus', ...
    'MedianEventCount_CSminus','MedianEventCount_CSplus', ...
    'MedianEventFraction_CSminus','MedianEventFraction_CSplus'});

%% =========================================================
% 10) EXPLORATORY STATS FOR DEFINITION B
%% =========================================================
try
    a = sum(isCSplus & REM_Robust);
    b = sum(isCSplus & ~REM_Robust);
    c = sum(isCSminus & REM_Robust);
    d = sum(isCSminus & ~REM_Robust);
    [~,pRobustProbability] = fishertest([a b;c d]);
catch
    pRobustProbability = NaN;
end

if any(isCSplus) && any(isCSminus)
    pCountB = ranksum(REM_RobustEventCount(isCSplus),REM_RobustEventCount(isCSminus));
    pBurdenB = ranksum(REM_RobustEventFraction(isCSplus),REM_RobustEventFraction(isCSminus));
    pMagnitudeB = ranksum(REM_RobustEventMagnitude(isCSplus),REM_RobustEventMagnitude(isCSminus));
else
    pCountB=NaN; pBurdenB=NaN; pMagnitudeB=NaN;
end

StatsB = table( ...
    ["Reactivation probability";"Event count";"Event fraction";"Event magnitude"], ...
    [pRobustProbability;pCountB;pBurdenB;pMagnitudeB], ...
    'VariableNames',{'Metric','P_value_exploratory'});

%% =========================================================
% 11) FIGURE 1 - THREE DEFINITIONS
%% =========================================================
f1 = figure('Color','w','Position',[80 80 1100 680]);

bar([Pminus Pplus]);
set(gca,'XTick',1:nDefs,'XTickLabel', ...
    {'A: z>=2, >=1.0 s','B: z>=2, >=1.33 s','C: z>=2.5, >=1.0 s'});
ylabel('Fraction with >=1 sustained REM event');
ylim([0 1]);
legend({'CS-','CS+'},'Location','best');
title('Sustained REM recruitment across three event definitions');
box off;

exportgraphics(f1,fullfile(path,'01_V16_reactivation_probability.jpg'),'Resolution',300);

%% =========================================================
% 12) FIGURE 2 - EVENT COUNT, DEFINITION B
%% =========================================================
f2 = figure('Color','w','Position',[100 100 1050 650]);

x1=1+0.08*randn(sum(isCSminus),1);
x2=2+0.08*randn(sum(isCSplus),1);

scatter(x1,REM_RobustEventCount(isCSminus),38,'filled','MarkerFaceAlpha',0.55);
hold on;
scatter(x2,REM_RobustEventCount(isCSplus),38,'filled','MarkerFaceAlpha',0.55);

set(gca,'XTick',[1 2],'XTickLabel',{'CS-','CS+'});
ylabel('Number of sustained REM events');
title(sprintf('Definition B: z>=2 for >=1.33 s | ranksum p = %.3g',pCountB));
box off;

exportgraphics(f2,fullfile(path,'02_V16_event_count.jpg'),'Resolution',300);

%% =========================================================
% 13) FIGURE 3 - BURDEN / MAGNITUDE, DEFINITION B
%% =========================================================
f3 = figure('Color','w','Position',[80 80 1300 650]);

subplot(1,2,1);
hold on;
x1=1+0.08*randn(sum(isCSminus),1);
x2=2+0.08*randn(sum(isCSplus),1);
scatter(x1,REM_RobustEventFraction(isCSminus),35,'filled','MarkerFaceAlpha',0.5);
scatter(x2,REM_RobustEventFraction(isCSplus),35,'filled','MarkerFaceAlpha',0.5);
plot([0.85 1.15],repmat(median(REM_RobustEventFraction(isCSminus),'omitnan'),1,2),'LineWidth',2);
plot([1.85 2.15],repmat(median(REM_RobustEventFraction(isCSplus),'omitnan'),1,2),'LineWidth',2);
set(gca,'XTick',[1 2],'XTickLabel',{'CS-','CS+'});
ylabel('Fraction of REM in sustained events');
title(sprintf('Event fraction | p = %.3g',pBurdenB));
box off;

subplot(1,2,2);
hold on;
scatter(x1,REM_RobustEventMagnitude(isCSminus),35,'filled','MarkerFaceAlpha',0.5);
scatter(x2,REM_RobustEventMagnitude(isCSplus),35,'filled','MarkerFaceAlpha',0.5);
plot([0.85 1.15],repmat(median(REM_RobustEventMagnitude(isCSminus),'omitnan'),1,2),'LineWidth',2);
plot([1.85 2.15],repmat(median(REM_RobustEventMagnitude(isCSplus),'omitnan'),1,2),'LineWidth',2);
set(gca,'XTick',[1 2],'XTickLabel',{'CS-','CS+'});
ylabel('Sustained-event magnitude');
title(sprintf('Event magnitude | p = %.3g',pMagnitudeB));
box off;

sgtitle('Definition B: robust sustained REM recruitment');
exportgraphics(f3,fullfile(path,'03_V16_event_burden.jpg'),'Resolution',300);

%% =========================================================
% 14) FIGURE 4 - HEATMAP SORTED BY DEFINITION B
%% =========================================================
selIdx = find(isSelective);

sortKey = [double(isCSplus(selIdx)) REM_Robust(selIdx) ...
           REM_RobustEventCount(selIdx) REM_RobustEventFraction(selIdx)];

[~,ord] = sortrows(sortKey,[1 -2 -3 -4]);
selSorted = selIdx(ord);

f4 = figure('Color','w','Position',[80 80 1500 720]);

imagesc((0:nFramesREM-1)/fs,1:numel(selSorted),REM_z(:,selSorted)');
axis xy;
caxis([-2.5 2.5]);
colormap(redblue_local(256));
cb=colorbar; ylabel(cb,'REM z-score');
xlabel('Time in REM (s)');
ylabel('FC-selective boutons');

nMinus = sum(isCSminus(selSorted));
if nMinus>0 && nMinus<numel(selSorted)
    yline(nMinus+0.5,'k-','LineWidth',1.5);
end

title('REM activity | CS- then CS+ | sorted by sustained-event recruitment (Definition B)');
box off;

exportgraphics(f4,fullfile(path,'04_V16_heatmap_definition_B.jpg'),'Resolution',300);

%% =========================================================
% 15) SAVE
%% =========================================================
outMat = fullfile(path,'Bouton_V16_REM_Reactivation.mat');
outCsv = fullfile(path,'Bouton_V16_REM_Reactivation.csv');

save(outMat, ...
    'BoutonTable','DefinitionSummary','StatsB','defs','defaultDef', ...
    'DFF','DFF_FC','DFF_REM','REM_z', ...
    'CSplus_trials','CSminus_trials','CSplus_resp','CSminus_resp','SI_fc', ...
    'isActive','isSelective','isCSplus','isCSminus','isNeutral', ...
    'EverActiveByDef','EventCountByDef','EventFractionByDef', ...
    'TotalDurationByDef','MeanDurationByDef','MaxDurationByDef', ...
    'PeakZByDef','EventMagnitudeByDef','EventStartsByDef','EventEndsByDef', ...
    'REM_Robust','REM_RobustEventCount','REM_RobustEventFraction', ...
    'REM_RobustTotalDuration_s','REM_RobustMeanDuration_s', ...
    'REM_RobustMaxDuration_s','REM_RobustPeakZ','REM_RobustEventMagnitude', ...
    'eventTable','CSplusTable','CSminusTable', ...
    'fs','FC_end','REM_start','REM_duration_s');

writetable(BoutonTable,outCsv);
writetable(DefinitionSummary,fullfile(path,'V16_DefinitionSummary.csv'));
writetable(StatsB,fullfile(path,'V16_Stats_DefinitionB.csv'));

%% =========================================================
% 16) PRINT RESULTS
%% =========================================================
fprintf('\n============================================================\n');
fprintf('V16 SUSTAINED REM RECRUITMENT\n');
fprintf('REM duration: %.1f s\n',REM_duration_s);

for d=1:nDefs
    fprintf('\n%s\n',defs(d).label);
    fprintf('  CS-: %d/%d = %.1f%%\n', ...
        ReactMinus(d),Nminus(d),100*Pminus(d));
    fprintf('  CS+: %d/%d = %.1f%%\n', ...
        ReactPlus(d),Nplus(d),100*Pplus(d));
end

fprintf('\nDEFAULT ROBUST DEFINITION B:\n');
fprintf('z >= 2 for >= 4 consecutive frames = >= %.2f s\n',4/fs);
fprintf('Fisher p (reactivation probability): %.4g\n',pRobustProbability);
fprintf('ranksum p event count: %.4g\n',pCountB);
fprintf('ranksum p event fraction: %.4g\n',pBurdenB);
fprintf('ranksum p event magnitude: %.4g\n',pMagnitudeB);

fprintf('\nSaved:\n%s\n%s\n',outMat,outCsv);
fprintf('============================================================\n');

disp(DefinitionSummary);
disp(StatsB);

%% =========================================================
% LOCAL FUNCTION
%% =========================================================
function cmap = redblue_local(n)
    if nargin<1, n=256; end
    x=linspace(0,1,n)';
    r=interp1([0 0.5 1],[0 1 1],x);
    g=interp1([0 0.5 1],[0 1 0],x);
    b=interp1([0 0.5 1],[1 1 0],x);
    cmap=[r g b];
end
