%% Figure 1: Sleep-state-dependent BLA-PFC bouton activity
% Aime et al. | Acetylcholine bidirectionally tunes emotion-encoding
% synapses during REM sleep
% Sleep, Memory & Emotions Lab, Institute of Physiology, University of Bern.
% Contact: mattia.aime@unibe.ch
%
% Public adaptation of Fig1_MainAnalysis_v13. Original analysis algorithms,
% resampling order, parameters and local functions are retained.
% Historical internal names containing "Escape" are retained for compatibility.
%
% INPUT: select a directory containing MA* mouse folders, each containing
% Hab, FC and (where available) Recall subfolders with DFF.mat and
% Hypnogram.mat. DFF is frames x boutons; hypnogram is one code per frame.
% Wake=1, NREM=2, REM=4. Sampling frequency: 3 Hz.
%
% Global activity: mean raw DFF per bouton, then median across boutons;
% duration-matched summaries are medians across 500 resampling iterations.
% REM-active classification: raw REM DFF >= max(Wake P95, NREM P95)
% for at least 3 consecutive frames, respecting segment boundaries.
% REM-active index: REM P95 - max(Wake P95, NREM P95).
% Separate exploratory event metrics use within-state z >= 2.5 for >=3 frames.
% Mouse is the biological replicate; bouton-level distributions are descriptive.
% Outputs: Fig1_Output_v13 under the selected data directory.
% See README_Figure1.md for input requirements and validation notes.

clear; clc; close all;

%% ============================ PARAMETERS ================================
rootDir = uigetdir(fileparts(mfilename('fullpath')), 'Select Figure 1 data folder (containing MA* folders)');
if isequal(rootDir,0), return; end

outDir = fullfile(rootDir, 'Fig1_Output_v13');
tableDir = fullfile(outDir, 'Tables');
figDir = fullfile(outDir, 'Figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
if ~exist(tableDir,'dir'), mkdir(tableDir); end
if ~exist(figDir,'dir'), mkdir(figDir); end

fps = 3;

stateNames = {'Wake','NREM','REM'};
stateCodes = [1 2 4];

sessionsWanted = {'Hab','FC','Recall'};

robustZ = 2.5;
robustMinFrames = 3;

% Duration matching.
% Preserve the original v13 resampling count and random seed.
nMatchReps = 500;
rngSeed = 18;

% Tail/concentration summaries for recurrent-event structure.
eventRatePercentile = 90;
topFractionForEventShare = 0.20; % descriptive concentration metric, not a classifier

% If true, save per-replicate matched values (useful for QC but larger CSV).
saveMatchedReplicates = true;

rng(rngSeed,'twister');

%% ========================== DISCOVER MICE ================================
D = dir(fullfile(rootDir,'MA*'));
D = D([D.isdir]);
mouseNames = sort({D.name});

if isempty(mouseNames)
    error('No MA* mouse folders found under: %s', rootDir);
end

fprintf('\nFound %d mouse folders:\n', numel(mouseNames));
fprintf('  %s\n', mouseNames{:});

%% ============================ CONTAINERS ================================
QC = table();
FullState = table();
BoutonMetrics = table();
MatchedSummary = table();
MatchedReplicates = table();

% REM session-matched analyses (Hab/FC/Recall matched within mouse).
REM3SessionMatched = table();      % complete-case mice with Hab+FC+Recall
REMHabFCMatched = table();         % all mice with Hab+FC
REM3SessionReplicates = table();
REMHabFCReplicates = table();

% V8 direct absolute REM-escape analysis.
EscapeSummary = table();
EscapeReplicates = table();
EscapeBoutonAll = table();   % V10 descriptive bouton-level escape-index table for Hab/FC/Recall



%% ============================= MAIN LOOP ================================
for im = 1:numel(mouseNames)
    mouse = mouseNames{im};

    for isess = 1:numel(sessionsWanted)
        session = sessionsWanted{isess};
        sessionDir = fullfile(rootDir,mouse,session);

        if ~exist(sessionDir,'dir')
            fprintf('SKIP: %s %s folder absent.\n',mouse,session);
            continue;
        end

        dffFile = fullfile(sessionDir,'DFF.mat');
        hypFile = fullfile(sessionDir,'Hypnogram.mat');

        % Conservative fallback for legacy naming, but DFF.mat is preferred.
        if ~exist(dffFile,'file')
            alt = dir(fullfile(sessionDir,'DFF*.mat'));
            if isempty(alt)
                warning('%s %s: no DFF.mat found. Session skipped.',mouse,session);
                continue;
            end
            dffFile = fullfile(sessionDir,alt(1).name);
            warning('%s %s: using %s because DFF.mat is absent.', ...
                mouse,session,alt(1).name);
        end

        if ~exist(hypFile,'file')
            warning('%s %s: Hypnogram.mat absent. Session skipped.',mouse,session);
            continue;
        end

        [DFF,hyp,dffVar,hypVar] = loadSessionData(dffFile,hypFile);

        nFrames = size(DFF,1);
        nBoutons = size(DFF,2);

        if numel(hyp) ~= nFrames
            error('%s %s: after orientation check, DFF has %d frames but hypnogram has %d.', ...
                mouse,session,nFrames,numel(hyp));
        end

        invalidCodes = setdiff(unique(hyp(~isnan(hyp))), stateCodes);
        if ~isempty(invalidCodes)
            warning('%s %s: hypnogram contains codes outside [1 2 4]: %s', ...
                mouse,session,mat2str(invalidCodes(:)'));
        end

        stateFrameCounts = arrayfun(@(c)sum(hyp==c),stateCodes);
        if any(stateFrameCounts==0)
            warning('%s %s: at least one state is absent; matched analysis skipped.',mouse,session);
        end

        % ---------------------------- QC row -----------------------------
        qrow = table({mouse},{session},{dffFile},{hypFile},{dffVar},{hypVar}, ...
            nFrames,nBoutons, ...
            stateFrameCounts(1),stateFrameCounts(2),stateFrameCounts(3), ...
            stateFrameCounts(1)/fps,stateFrameCounts(2)/fps,stateFrameCounts(3)/fps, ...
            'VariableNames',{'Mouse','Session','DFFfile','HypnogramFile', ...
            'DFFvariable','HypnogramVariable','Nframes','Nboutons', ...
            'WakeFrames','NREMFrames','REMFrames', ...
            'WakeSeconds','NREMSeconds','REMSeconds'});
        QC = [QC; qrow]; %#ok<AGROW>

        fprintf('\n%s %s: %d frames x %d boutons | W=%d N=%d R=%d\n', ...
            mouse,session,nFrames,nBoutons,stateFrameCounts);

        % Precompute state-specific z traces over the ORIGINAL timeline.
        ZbyState = cell(1,numel(stateCodes));

        % ---------------------- FULL STATE ANALYSIS ----------------------
        for ist = 1:numel(stateCodes)
            code = stateCodes(ist);
            sname = stateNames{ist};
            stateMask = (hyp==code);
            nStateFrames = sum(stateMask);

            if nStateFrames==0
                continue;
            end

            stateDFF = DFF(stateMask,:);
            boutonStateMean = mean(stateDFF,1,'omitnan');
            globalMedian = median(boutonStateMean,'omitnan');

            % State-specific z-score for sustained-event detection.
            mu = mean(stateDFF,1,'omitnan');
            sd = std(stateDFF,0,1,'omitnan');
            sd(sd==0 | ~isfinite(sd)) = NaN;

            Z = nan(size(DFF));
            Z(stateMask,:) = bsxfun(@rdivide, ...
                bsxfun(@minus,stateDFF,mu),sd);
            ZbyState{ist} = Z;

            E = detectEventsByBouts(DFF,Z,hyp,code,robustZ,robustMinFrames,fps);

            durationMin = nStateFrames/fps/60;
            eventRate = E.nEvents / durationMin;

            % Per-bouton descriptive table.
            nB = nBoutons;
            boutonP95Raw = percentileColumnsLocal(stateDFF,95);

            brow = table( ...
                repmat({mouse},nB,1), ...
                repmat({session},nB,1), ...
                repmat({sname},nB,1), ...
                (1:nB)', ...
                boutonStateMean(:), ...
                boutonP95Raw(:), ...
                E.nEvents(:), ...
                eventRate(:), ...
                E.ever(:), ...
                E.meanDurationSec(:), ...
                E.maxDurationSec(:), ...
                E.maxPeakZ(:), ...
                E.meanPeakZ(:), ...
                E.maxPeakRaw(:), ...
                E.meanPeakRaw(:), ...
                E.totalEventAUCz(:), ...
                'VariableNames',{'Mouse','Session','State','BoutonID', ...
                'MeanDFF','P95RawDFF','Nevents','EventRatePerMin','EverRecruited', ...
                'MeanEventDurationSec','MaxEventDurationSec', ...
                'MaxEventPeakZ','MeanEventPeakZ', ...
                'MaxEventPeakRawDFF','MeanEventPeakRawDFF','TotalEventAUCz'});
            BoutonMetrics = [BoutonMetrics; brow]; %#ok<AGROW>

            % Mouse/session/state descriptive summary.
            pTail = prctileLocal(eventRate,eventRatePercentile);
            topShare = topFractionEventShare(E.nEvents,topFractionForEventShare);
            giniRate = giniNonnegative(eventRate);

            fullStateConc50 = fractionBoutonsForHalfEvents(E.nEvents);

            fsrow = table({mouse},{session},{sname}, ...
                nBoutons,nStateFrames,nStateFrames/fps,globalMedian, ...
                mean(E.ever), ...
                median(eventRate,'omitnan'), ...
                mean(eventRate,'omitnan'), ...
                pTail, ...
                topShare, ...
                giniRate, ...
                mean(E.nEvents==0), ...
                mean(E.nEvents==1), ...
                mean(E.nEvents>=2), ...
                mean(E.nEvents>=3), ...
                fullStateConc50, ...
                'VariableNames',{'Mouse','Session','State','Nboutons', ...
                'Nframes','DurationSec','GlobalMedianDFF', ...
                'FractionEverRecruited','MedianEventRatePerMin', ...
                'MeanEventRatePerMin','P90EventRatePerMin', ...
                'Top20pctShareOfEvents','GiniEventRate', ...
                'FractionZeroEvents','FractionOneEvent', ...
                'FractionTwoPlusEvents','FractionThreePlusEvents', ...
                'FullStateBoutonsFor50pctEvents'});
            FullState = [FullState; fsrow]; %#ok<AGROW>
        end

        % --------------------- DURATION-MATCHED ANALYSIS -----------------
        if all(stateFrameCounts>0)
            targetFrames = min(stateFrameCounts);

            repGlobal = nan(nMatchReps,numel(stateCodes));
            repEver = nan(nMatchReps,numel(stateCodes));
            repConc50 = nan(nMatchReps,numel(stateCodes));
            repUpperTailP95 = nan(nMatchReps,numel(stateCodes));
            repMedianEventPeak = nan(nMatchReps,numel(stateCodes));
            repP90EventPeak = nan(nMatchReps,numel(stateCodes));

            for r = 1:nMatchReps
                for ist = 1:numel(stateCodes)
                    code = stateCodes(ist);

                    segs = sampleStateSegments(hyp,code,targetFrames);
                    idx = segmentsToIndices(segs);

                    boutonMeanMatched = mean(DFF(idx,:),1,'omitnan');
                    repGlobal(r,ist) = median(boutonMeanMatched,'omitnan');

                    HM = highActivityMetricsInSegments( ...
                        DFF,ZbyState{ist},segs,robustZ,robustMinFrames);
                    nEventsMatched = HM.nEvents;
                    repEver(r,ist) = mean(nEventsMatched>=1);
                    repConc50(r,ist) = fractionBoutonsForHalfEvents(nEventsMatched);

                    % Direct upper-tail measures. These complement the binary
                    % recruitment metric and ask whether absolute high activity
                    % remains in a subset despite global REM suppression.
                    boutonP95 = percentileColumnsLocal(DFF(idx,:),95);
                    repUpperTailP95(r,ist) = percentileVectorLocal(boutonP95,90);
                    repMedianEventPeak(r,ist) = median(HM.maxEventPeakRaw,'omitnan');
                    repP90EventPeak(r,ist) = percentileVectorLocal(HM.maxEventPeakRaw,90);
                end
            end

            for ist = 1:numel(stateCodes)
                sname = stateNames{ist};

                msrow = table({mouse},{session},{sname},targetFrames,targetFrames/fps, ...
                    median(repGlobal(:,ist),'omitnan'), ...
                    percentileFinite(repGlobal(:,ist),2.5), ...
                    percentileFinite(repGlobal(:,ist),97.5), ...
                    median(repEver(:,ist),'omitnan'), ...
                    percentileFinite(repEver(:,ist),2.5), ...
                    percentileFinite(repEver(:,ist),97.5), ...
                    median(repConc50(:,ist),'omitnan'), ...
                    percentileFinite(repConc50(:,ist),2.5), ...
                    percentileFinite(repConc50(:,ist),97.5), ...
                    median(repUpperTailP95(:,ist),'omitnan'), ...
                    percentileFinite(repUpperTailP95(:,ist),2.5), ...
                    percentileFinite(repUpperTailP95(:,ist),97.5), ...
                    median(repMedianEventPeak(:,ist),'omitnan'), ...
                    percentileFinite(repMedianEventPeak(:,ist),2.5), ...
                    percentileFinite(repMedianEventPeak(:,ist),97.5), ...
                    median(repP90EventPeak(:,ist),'omitnan'), ...
                    percentileFinite(repP90EventPeak(:,ist),2.5), ...
                    percentileFinite(repP90EventPeak(:,ist),97.5), ...
                    'VariableNames',{'Mouse','Session','State', ...
                    'MatchedFrames','MatchedDurationSec', ...
                    'MatchedGlobalMedianDFF','MatchedGlobal_CI2p5','MatchedGlobal_CI97p5', ...
                    'MatchedFractionEver','MatchedEver_CI2p5','MatchedEver_CI97p5', ...
                    'MatchedBoutonsFor50pctEvents','MatchedConc50_CI2p5','MatchedConc50_CI97p5', ...
                    'MatchedUpperTailP95DFF','UpperTailP95_CI2p5','UpperTailP95_CI97p5', ...
                    'MatchedMedianMaxEventPeakDFF','MedianEventPeak_CI2p5','MedianEventPeak_CI97p5', ...
                    'MatchedP90MaxEventPeakDFF','P90EventPeak_CI2p5','P90EventPeak_CI97p5'});
                MatchedSummary = [MatchedSummary; msrow]; %#ok<AGROW>
            end

            if saveMatchedReplicates
                for r = 1:nMatchReps
                    for ist = 1:numel(stateCodes)
                        rr = table({mouse},{session},{stateNames{ist}},r,targetFrames, ...
                            repGlobal(r,ist),repEver(r,ist),repConc50(r,ist), ...
                            repUpperTailP95(r,ist),repMedianEventPeak(r,ist),repP90EventPeak(r,ist), ...
                            'VariableNames',{'Mouse','Session','State','Replicate', ...
                            'MatchedFrames','GlobalMedianDFF','FractionEver','BoutonsFor50pctEvents', ...
                            'UpperTailP95DFF','MedianMaxEventPeakDFF','P90MaxEventPeakDFF'});
                        MatchedReplicates = [MatchedReplicates; rr]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end


%% ============== SECOND PASS: REM DURATION MATCHING ACROSS SESSIONS =====
% This analysis compares REM metrics across Hab, FC and Recall while matching
% the amount of REM observed within each mouse. This is essential for metrics
% such as "fraction with >=1 event", because the probability of observing an
% event increases with observation time.
%
% Two datasets are generated:
%   1) Hab+FC+Recall complete cases (N=5 expected)
%   2) Hab+FC pairs using all available mice (N=6 expected)
%
% For each mouse, REM is matched to that mouse's shortest relevant REM session.
% State-specific z-scoring is computed from ALL REM frames in each session,
% then contiguous REM segments are sampled for duration matching.

fprintf('\n\n===== REM duration matching across sessions =====\n');

for im = 1:numel(mouseNames)
    mouse = mouseNames{im};

    % ---------- complete Hab + FC + Recall ----------
    needed3 = {'Hab','FC','Recall'};
    has3 = true;
    for k = 1:numel(needed3)
        has3 = has3 && exist(fullfile(rootDir,mouse,needed3{k},'DFF.mat'),'file') ...
                    && exist(fullfile(rootDir,mouse,needed3{k},'Hypnogram.mat'),'file');
    end

    if has3
        [summary3,reps3] = analyzeREMAcrossSessions(rootDir,mouse,needed3, ...
            fps,robustZ,robustMinFrames,nMatchReps);
        REM3SessionMatched = [REM3SessionMatched; summary3]; %#ok<AGROW>
        if saveMatchedReplicates
            REM3SessionReplicates = [REM3SessionReplicates; reps3]; %#ok<AGROW>
        end
    end

    % ---------- Hab + FC in all available mice ----------
    needed2 = {'Hab','FC'};
    has2 = true;
    for k = 1:numel(needed2)
        has2 = has2 && exist(fullfile(rootDir,mouse,needed2{k},'DFF.mat'),'file') ...
                    && exist(fullfile(rootDir,mouse,needed2{k},'Hypnogram.mat'),'file');
    end

    if has2
        [summary2,reps2] = analyzeREMAcrossSessions(rootDir,mouse,needed2, ...
            fps,robustZ,robustMinFrames,nMatchReps);
        REMHabFCMatched = [REMHabFCMatched; summary2]; %#ok<AGROW>
        if saveMatchedReplicates
            REMHabFCReplicates = [REMHabFCReplicates; reps2]; %#ok<AGROW>
        end
    end
end


%% =================== V8: DIRECT REM ESCAPE POPULATION ==================
% This analysis intentionally does NOT use state-specific z-score amplitude
% to define "high activity". Instead, REM raw DFF is compared with each
% bouton's own non-REM high-activity distribution.
fprintf('\n\n===== REM-active bouton analysis =====\n');

for im = 1:numel(mouseNames)
    mouse = mouseNames{im};

    for isess = 1:numel(sessionsWanted)
        session = sessionsWanted{isess};

        dffFile = fullfile(rootDir,mouse,session,'DFF.mat');
        hypFile = fullfile(rootDir,mouse,session,'Hypnogram.mat');
        if ~exist(dffFile,'file') || ~exist(hypFile,'file')
            continue;
        end

        [DFFesc,hypEsc] = loadSessionData(dffFile,hypFile);
        countsEsc = [sum(hypEsc==1), sum(hypEsc==2), sum(hypEsc==4)];
        if any(countsEsc<=0)
            continue;
        end

        targetFramesEsc = min(countsEsc);
        nBoutonsEsc = size(DFFesc,2);

        repSustainedEscape = nan(nMatchReps,1);
        repP95Escape = nan(nMatchReps,1);
        repMedianEscapeIndex = nan(nMatchReps,1);
        repP90EscapeIndex = nan(nMatchReps,1);

        % V10 retains bouton-level escape index for every session so the
        % complete distribution can be inspected in Hab, FC and Recall.
        boutonEscapeIndexReps = nan(nMatchReps,nBoutonsEsc);

        for r = 1:nMatchReps
            segW = sampleStateSegments(hypEsc,1,targetFramesEsc);
            segN = sampleStateSegments(hypEsc,2,targetFramesEsc);
            segR = sampleStateSegments(hypEsc,4,targetFramesEsc);

            idxW = segmentsToIndices(segW);
            idxN = segmentsToIndices(segN);
            idxR = segmentsToIndices(segR);

            % V10.1 unified definition:
            % For every bouton, define the absolute non-REM high-activity
            % threshold as the HIGHER of its Wake P95 and NREM P95.
            % Thus a REM value above this threshold exceeds the bouton's
            % 95th-percentile activity in BOTH Wake and NREM.
            p95W = percentileColumnsLocal(DFFesc(idxW,:),95);
            p95N = percentileColumnsLocal(DFFesc(idxN,:),95);
            p95R = percentileColumnsLocal(DFFesc(idxR,:),95);
            nonREM_P95max = max([p95W; p95N],[],1);

            % Primary sustained-escape classification:
            % raw REM DFF >= max(Wake P95,NREM P95) for >=3 consecutive frames.
            % Segment boundaries are respected so runs cannot bridge REM bouts.
            sustainedEscape = sustainedAboveBoutonThresholdInSegments( ...
                DFFesc,segR,nonREM_P95max,robustMinFrames);
            repSustainedEscape(r) = mean(sustainedEscape);

            % Same reference is used for the continuous escape index.
            escapeIndex = p95R - nonREM_P95max;
            repP95Escape(r) = mean(escapeIndex>=0 & isfinite(escapeIndex));
            repMedianEscapeIndex(r) = median(escapeIndex,'omitnan');
            repP90EscapeIndex(r) = percentileVectorLocal(escapeIndex,90);

            boutonEscapeIndexReps(r,:) = escapeIndex;
        end

        boutonMedianEscape = median(boutonEscapeIndexReps,1,'omitnan')';
        btab = table(repmat({mouse},nBoutonsEsc,1),repmat({session},nBoutonsEsc,1), ...
            (1:nBoutonsEsc)',boutonMedianEscape, ...
            'VariableNames',{'Mouse','Session','Bouton','MedianMatchedEscapeIndex'});
        EscapeBoutonAll = [EscapeBoutonAll; btab]; %#ok<AGROW>

        row = table({mouse},{session},nBoutonsEsc,targetFramesEsc,targetFramesEsc/fps, ...
            median(repSustainedEscape,'omitnan'), ...
            percentileFinite(repSustainedEscape,2.5), ...
            percentileFinite(repSustainedEscape,97.5), ...
            median(repP95Escape,'omitnan'), ...
            percentileFinite(repP95Escape,2.5), ...
            percentileFinite(repP95Escape,97.5), ...
            median(repMedianEscapeIndex,'omitnan'), ...
            percentileFinite(repMedianEscapeIndex,2.5), ...
            percentileFinite(repMedianEscapeIndex,97.5), ...
            median(repP90EscapeIndex,'omitnan'), ...
            percentileFinite(repP90EscapeIndex,2.5), ...
            percentileFinite(repP90EscapeIndex,97.5), ...
            'VariableNames',{'Mouse','Session','Nboutons','MatchedFrames','MatchedDurationSec', ...
            'FractionSustainedEscape','SustainedEscape_CI2p5','SustainedEscape_CI97p5', ...
            'FractionP95Escape','P95Escape_CI2p5','P95Escape_CI97p5', ...
            'MedianP95EscapeIndex','MedianP95EscapeIndex_CI2p5','MedianP95EscapeIndex_CI97p5', ...
            'P90P95EscapeIndex','P90P95EscapeIndex_CI2p5','P90P95EscapeIndex_CI97p5'});
        EscapeSummary = [EscapeSummary; row]; %#ok<AGROW>

        if saveMatchedReplicates
            for r = 1:nMatchReps
                rr = table({mouse},{session},r,targetFramesEsc, ...
                    repSustainedEscape(r),repP95Escape(r), ...
                    repMedianEscapeIndex(r),repP90EscapeIndex(r), ...
                    'VariableNames',{'Mouse','Session','Replicate','MatchedFrames', ...
                    'FractionSustainedEscape','FractionP95Escape', ...
                    'MedianP95EscapeIndex','P90P95EscapeIndex'});
                EscapeReplicates = [EscapeReplicates; rr]; %#ok<AGROW>
            end
        end
    end
end

%% ============================== EXPORT =================================
writetable(QC,fullfile(tableDir,'QC_Sessions.csv'));
writetable(FullState,fullfile(tableDir,'FullStateSummary.csv'));
writetable(BoutonMetrics,fullfile(tableDir,'BoutonEventMetrics.csv'));
writetable(MatchedSummary,fullfile(tableDir,'MatchedStateSummary.csv'));
writetable(EscapeSummary,fullfile(tableDir,'REM_EscapePopulationSummary.csv'));
writetable(EscapeBoutonAll,fullfile(tableDir,'BoutonEscapeIndex_MatchedMedian_AllSessions.csv'));

if saveMatchedReplicates && ~isempty(EscapeReplicates)
    writetable(EscapeReplicates,fullfile(tableDir,'REM_EscapePopulationReplicates.csv'));
end

writetable(REM3SessionMatched,fullfile(tableDir,'REM_SessionMatched_Hab_FC_Recall.csv'));
writetable(REMHabFCMatched,fullfile(tableDir,'REM_SessionMatched_Hab_FC_AllMice.csv'));

if saveMatchedReplicates && ~isempty(MatchedReplicates)
    writetable(MatchedReplicates,fullfile(tableDir,'MatchedReplicates.csv'));
end
if saveMatchedReplicates && ~isempty(REM3SessionReplicates)
    writetable(REM3SessionReplicates,fullfile(tableDir,'REM_SessionMatched_Hab_FC_Recall_Replicates.csv'));
end
if saveMatchedReplicates && ~isempty(REMHabFCReplicates)
    writetable(REMHabFCReplicates,fullfile(tableDir,'REM_SessionMatched_Hab_FC_AllMice_Replicates.csv'));
end

REMtable = FullState(strcmp(FullState.State,'REM'),:);
writetable(REMtable,fullfile(tableDir,'REM_HabFCRecall.csv'));

writeParameters(fullfile(outDir,'AnalysisParameters.txt'),fps,robustZ, ...
    robustMinFrames,nMatchReps,rngSeed,eventRatePercentile,topFractionForEventShare);

%% ============================== FIGURES ================================
% Active figure and statistics exports.
makeFig1V11_GlobalSuppressionF(MatchedSummary,figDir);
makeFig1V12_GlobalSuppressionAcrossSessions(MatchedSummary,figDir);
exportAllGlobalStatePairwiseV12_2(MatchedSummary,outDir);
exportGraphPadGlobalMedianV13(MatchedSummary,outDir);
makeFig1V11_EscapeCompositeFC(EscapeSummary,EscapeBoutonAll,figDir);
makeFig1V11_EscapeAcrossSessions(EscapeSummary,EscapeBoutonAll,figDir);
makeFig1V11_StageComparisons(EscapeSummary,figDir);

%% ======================== FIGURE-EMBEDDED STATS ========================
% Global-activity statistics are exported separately and annotated on figures.
% The active global-activity plotting functions use Holm-Sidak correction.

fprintf('\n============================================================\n');
fprintf('Analysis complete.\n');
fprintf('Outputs written to:\n  %s\n',outDir);
fprintf('============================================================\n');

%% ============================ LOCAL FUNCTIONS ==========================

function [DFF,hyp,dffVar,hypVar] = loadSessionData(dffFile,hypFile)
    A = load(dffFile);
    B = load(hypFile);

    % -------- DFF --------
    preferredDFF = {'dataArrayEnv','DFF','dff','DeltaF_F','DeltaFF'};
    dffVar = '';
    for i = 1:numel(preferredDFF)
        if isfield(A,preferredDFF{i})
            x = A.(preferredDFF{i});
            if isnumeric(x) && ismatrix(x)
                DFF = double(x);
                dffVar = preferredDFF{i};
                break;
            end
        end
    end

    if isempty(dffVar)
        f = fieldnames(A);
        bestN = -Inf;
        DFF = [];
        for i = 1:numel(f)
            x = A.(f{i});
            if isnumeric(x) && ismatrix(x) && min(size(x))>1
                if numel(x)>bestN
                    DFF = double(x);
                    dffVar = f{i};
                    bestN = numel(x);
                end
            end
        end
    end
    if isempty(dffVar)
        error('Could not identify a numeric 2-D DFF matrix in %s',dffFile);
    end

    % -------- Hypnogram --------
    preferredHyp = {'Hypnogram','hypnogram','Hypno','hypno'};
    hypVar = '';
    for i = 1:numel(preferredHyp)
        if isfield(B,preferredHyp{i})
            x = B.(preferredHyp{i});
            if isnumeric(x) && isvector(x)
                hyp = double(x(:));
                hypVar = preferredHyp{i};
                break;
            end
        end
    end

    if isempty(hypVar)
        f = fieldnames(B);
        for i = 1:numel(f)
            x = B.(f{i});
            if isnumeric(x) && isvector(x)
                u = unique(double(x(:)));
                if all(ismember(u(~isnan(u)),[1 2 4]))
                    hyp = double(x(:));
                    hypVar = f{i};
                    break;
                end
            end
        end
    end
    if isempty(hypVar)
        error('Could not identify Hypnogram vector in %s',hypFile);
    end

    % Auto-orient DFF using hypnogram length.
    if size(DFF,1)==numel(hyp)
        % already frames x boutons
    elseif size(DFF,2)==numel(hyp)
        DFF = DFF';
        warning('DFF was transposed automatically to frames x boutons.');
    else
        error('Neither DFF dimension matches hypnogram length.');
    end
end

function E = detectEventsByBouts(DFF,Z,hyp,code,zThr,minFrames,fps)
    nB = size(DFF,2);

    nEvents = zeros(1,nB);
    totalEventFrames = zeros(1,nB);
    sumDurationSec = zeros(1,nB);
    maxDurationSec = nan(1,nB);

    peakZsum = zeros(1,nB);
    maxPeakZ = nan(1,nB);
    peakRawSum = zeros(1,nB);
    maxPeakRaw = nan(1,nB);
    totalEventAUCz = zeros(1,nB);

    [starts,ends_] = findBouts(hyp==code);

    for ibout = 1:numel(starts)
        s = starts(ibout);
        e = ends_(ibout);

        for b = 1:nB
            z = Z(s:e,b);
            raw = DFF(s:e,b);

            mask = isfinite(z) & z>=zThr;
            [rs,re] = findBouts(mask);

            for k = 1:numel(rs)
                L = re(k)-rs(k)+1;
                if L < minFrames
                    continue;
                end

                ii = rs(k):re(k);
                zEvent = z(ii);
                rawEvent = raw(ii);

                nEvents(b) = nEvents(b)+1;
                totalEventFrames(b) = totalEventFrames(b)+L;

                dur = L/fps;
                sumDurationSec(b) = sumDurationSec(b)+dur;

                if isnan(maxDurationSec(b)) || dur>maxDurationSec(b)
                    maxDurationSec(b) = dur;
                end

                pz = max(zEvent,[],'omitnan');
                pr = max(rawEvent,[],'omitnan');

                peakZsum(b) = peakZsum(b)+pz;
                peakRawSum(b) = peakRawSum(b)+pr;

                if isnan(maxPeakZ(b)) || pz>maxPeakZ(b)
                    maxPeakZ(b) = pz;
                end
                if isnan(maxPeakRaw(b)) || pr>maxPeakRaw(b)
                    maxPeakRaw(b) = pr;
                end

                % Area in z units * seconds, descriptive only.
                totalEventAUCz(b) = totalEventAUCz(b) + sum(zEvent,'omitnan')/fps;
            end
        end
    end

    meanDurationSec = nan(1,nB);
    meanPeakZ = nan(1,nB);
    meanPeakRaw = nan(1,nB);

    has = nEvents>0;
    meanDurationSec(has) = sumDurationSec(has)./nEvents(has);
    meanPeakZ(has) = peakZsum(has)./nEvents(has);
    meanPeakRaw(has) = peakRawSum(has)./nEvents(has);

    E.nEvents = nEvents;
    E.ever = has;
    E.totalEventFrames = totalEventFrames;
    E.meanDurationSec = meanDurationSec;
    E.maxDurationSec = maxDurationSec;
    E.maxPeakZ = maxPeakZ;
    E.meanPeakZ = meanPeakZ;
    E.maxPeakRaw = maxPeakRaw;
    E.meanPeakRaw = meanPeakRaw;
    E.totalEventAUCz = totalEventAUCz;
end

function [starts,ends_] = findBouts(mask)
    mask = logical(mask(:));
    d = diff([false; mask; false]);
    starts = find(d==1);
    ends_ = find(d==-1)-1;
end

function segs = sampleStateSegments(hyp,code,targetFrames)
    [starts,ends_] = findBouts(hyp==code);
    lens = ends_-starts+1;

    if sum(lens)<targetFrames
        error('Target frames exceed frames available for requested state.');
    end

    order = randperm(numel(starts));
    remaining = targetFrames;
    segs = zeros(0,2);

    for kk = 1:numel(order)
        j = order(kk);
        L = lens(j);

        if remaining<=0
            break;
        end

        if L<=remaining
            segs(end+1,:) = [starts(j) ends_(j)]; %#ok<AGROW>
            remaining = remaining-L;
        else
            % Contiguous partial segment within this bout.
            maxOffset = L-remaining;
            offset = randi(maxOffset+1)-1;
            ss = starts(j)+offset;
            ee = ss+remaining-1;
            segs(end+1,:) = [ss ee]; %#ok<AGROW>
            remaining = 0;
        end
    end

    if remaining~=0
        error('Could not construct matched state sample.');
    end

    % Sort chronologically. This is only for transparency; event detection
    % still treats each row as a separate contiguous segment.
    segs = sortrows(segs,1);
end

function idx = segmentsToIndices(segs)
    n = sum(segs(:,2)-segs(:,1)+1);
    idx = zeros(n,1);
    p = 1;
    for i = 1:size(segs,1)
        q = segs(i,2)-segs(i,1)+1;
        idx(p:p+q-1) = (segs(i,1):segs(i,2))';
        p = p+q;
    end
end

function frac = fractionEverInSegments(Z,segs,zThr,minFrames)
    nB = size(Z,2);
    ever = false(1,nB);

    kernel = ones(minFrames,1);

    for i = 1:size(segs,1)
        z = Z(segs(i,1):segs(i,2),:);
        if size(z,1)<minFrames
            continue;
        end

        mask = isfinite(z) & z>=zThr;

        % A bouton is robustly recruited if any window contains minFrames
        % consecutive above-threshold samples. Segment boundaries are never
        % bridged.
        c = conv2(double(mask),kernel,'valid');
        ever = ever | any(c>=minFrames,1);
    end

    frac = mean(ever);
end

function p = prctileLocal(x,q)
    x = x(isfinite(x));
    if isempty(x)
        p = NaN;
    else
        p = prctile(x,q);
    end
end

function p = percentileFinite(x,q)
    x = x(isfinite(x));
    if isempty(x)
        p = NaN;
    else
        p = prctile(x,q);
    end
end

function share = topFractionEventShare(nEvents,topFrac)
    x = nEvents(:);
    x = x(isfinite(x) & x>=0);

    if isempty(x) || sum(x)==0
        share = NaN;
        return;
    end

    nTop = max(1,ceil(numel(x)*topFrac));
    x = sort(x,'descend');
    share = sum(x(1:nTop))/sum(x);
end

function g = giniNonnegative(x)
    x = x(:);
    x = x(isfinite(x) & x>=0);

    if isempty(x) || all(x==0)
        g = NaN;
        return;
    end

    x = sort(x);
    n = numel(x);
    g = (2*sum((1:n)'.*x)/(n*sum(x))) - (n+1)/n;
end

function makeFCGlobalRobustFigure(T,figDir)
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    [mice,X1] = pivotMouseState(S,'MatchedGlobalMedianDFF');
    [~,X2] = pivotMouseState(S,'MatchedFractionEver');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 900 390]);

    subplot(1,2,1); hold on;
    boxplot(X1,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X1,1)
        plot(1:3,X1(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('Median bouton \DeltaF/F');
    title(sprintf('FC: duration-matched global activity (N=%d)',numel(mice)));
    box off;

    subplot(1,2,2); hold on;
    boxplot(100*X2,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X2,1)
        plot(1:3,100*X2(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('Boutons with \geq1 sustained high-activity event (%)');
    title('FC: duration-matched sustained-event recruitment');
    box off;

    print(f,fullfile(figDir,'Fig1_FC_Global_vs_Robust.png'),'-dpng','-r300');
    close(f);
end

function makeFCEventRateFigure(T,figDir)
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    [mice,Xmed] = pivotMouseState(S,'MedianEventRatePerMin');
    [~,Xp90] = pivotMouseState(S,'P90EventRatePerMin');
    [~,Xshare] = pivotMouseState(S,'Top20pctShareOfEvents');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 1250 390]);

    subplot(1,3,1); hold on;
    boxplot(Xmed,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xmed,1)
        plot(1:3,Xmed(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.3,'MarkerSize',5.5,'MarkerFaceColor','w');
    end
    ylabel('Median sustained-event rate (events/min)');
    title(sprintf('FC: median event rate (N=%d)',numel(mice)));
    box off;

    subplot(1,3,2); hold on;
    boxplot(Xp90,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xp90,1)
        plot(1:3,Xp90(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.3,'MarkerSize',5.5,'MarkerFaceColor','w');
    end
    ylabel('90th percentile event rate (events/min)');
    title('FC: upper tail of recurrent activity');
    box off;

    subplot(1,3,3); hold on;
    boxplot(100*Xshare,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xshare,1)
        plot(1:3,100*Xshare(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.3,'MarkerSize',5.5,'MarkerFaceColor','w');
    end
    ylabel('Events generated by top 20% boutons (%)');
    title('FC: concentration of sustained events');
    box off;

    print(f,fullfile(figDir,'Fig1_FC_EventRate_Concentration.png'),'-dpng','-r300');
    close(f);
end

function makeREMSessionFigure(T,figDir)
    S = T(strcmp(T.State,'REM'),:);
    if isempty(S), return; end

    [mice,Xglobal] = pivotMouseSession(S,'GlobalMedianDFF');
    [~,Xever] = pivotMouseSession(S,'FractionEverRecruited');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 900 390]);

    subplot(1,2,1); hold on;
    boxplot(Xglobal,'Labels',{'Hab','FC','Recall'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xglobal,1)
        plot(1:3,Xglobal(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('REM median bouton \DeltaF/F');
    title(sprintf('REM global activity (all available mice; max N=%d)',numel(mice)));
    box off;

    subplot(1,2,2); hold on;
    boxplot(100*Xever,'Labels',{'Hab','FC','Recall'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xever,1)
        plot(1:3,100*Xever(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('REM boutons with \geq1 sustained high-activity event (%)');
    title('REM sustained-event recruitment');
    box off;

    print(f,fullfile(figDir,'Fig1_REM_AcrossSessions.png'),'-dpng','-r300');
    close(f);
end

function makeREMHabFCSubpopulationFigure(T,figDir)
    S = T(strcmp(T.State,'REM'),:);
    if isempty(S), return; end

    [mice,Xp90] = pivotMouseSession(S,'P90EventRatePerMin');
    [~,Xshare] = pivotMouseSession(S,'Top20pctShareOfEvents');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 900 390]);

    subplot(1,2,1); hold on;
    boxplot(Xp90(:,1:2),'Labels',{'Hab','FC'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xp90,1)
        plot(1:2,Xp90(i,1:2),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('REM 90th percentile event rate (events/min)');
    title(sprintf('REM recurrent-event upper tail (N<=%d)',numel(mice)));
    box off;

    subplot(1,2,2); hold on;
    boxplot(100*Xshare(:,1:2),'Labels',{'Hab','FC'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(Xshare,1)
        plot(1:2,100*Xshare(i,1:2),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('Events generated by top 20% boutons (%)');
    title('REM event concentration');
    box off;

    print(f,fullfile(figDir,'Fig1_REM_Hab_vs_FC_Subpopulation.png'),'-dpng','-r300');
    close(f);
end

function makeConcentration50Figure(BoutonMetrics,figDir)
    S = BoutonMetrics(strcmp(BoutonMetrics.Session,'FC'),:);
    if isempty(S), return; end

    states = {'Wake','NREM','REM'};
    mice = unique(S.Mouse,'stable');
    cols = lines(numel(mice));
    X = nan(numel(mice),3);

    for i = 1:numel(mice)
        for j = 1:3
            k = strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
            X(i,j) = fractionBoutonsForHalfEvents(S.Nevents(k));
        end
    end

    f = figure('Color','w','Position',[100 100 470 390]); hold on;
    boxplot(100*X,'Labels',states,'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X,1)
        plot(1:3,100*X(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('Boutons accounting for 50% of sustained events (%)');
    title(sprintf('FC: event concentration (N=%d)',numel(mice)));
    box off;
    print(f,fullfile(figDir,'Fig1_FC_BoutonsFor50pctEvents.png'),'-dpng','-r300');
    close(f);
end

function makeEventRateECDFs(BoutonMetrics,figDir)
    S = BoutonMetrics(strcmp(BoutonMetrics.Session,'FC'),:);
    if isempty(S), return; end

    states = {'Wake','NREM','REM'};
    mice = unique(S.Mouse,'stable');

    f = figure('Color','w','Position',[100 100 1200 700]);
    for i = 1:numel(mice)
        subplot(2,ceil(numel(mice)/2),i); hold on;
        for j = 1:3
            k = strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
            x = S.EventRatePerMin(k);
            x = sort(x(isfinite(x)));
            if isempty(x), continue; end
            y = (1:numel(x))'/numel(x);
            plot(x,y,'LineWidth',1.5);
        end
        xlabel('Sustained-event rate (events/min)');
        ylabel('Cumulative fraction of boutons');
        title(mice{i});
        legend(states,'Location','southeast');
        box off;
    end
    sgtitle('FC bouton-by-bouton sustained-event-rate distributions');
    print(f,fullfile(figDir,'Fig1_FC_EventRate_ECDFs.png'),'-dpng','-r300');
    close(f);
end

function frac = fractionBoutonsForHalfEvents(nEvents)
    x = nEvents(:);
    x = x(isfinite(x) & x>=0);
    if isempty(x) || sum(x)==0
        frac = NaN;
        return;
    end
    x = sort(x,'descend');
    cs = cumsum(x);
    nNeeded = find(cs >= 0.5*sum(x),1,'first');
    frac = nNeeded/numel(x);
end


function [summaryTable,repTable] = analyzeREMAcrossSessions(rootDir,mouse,sessions, ...
    fps,zThr,minFrames,nReps)

    nS = numel(sessions);
    data = cell(1,nS);
    remFrames = nan(1,nS);

    for s = 1:nS
        dffFile = fullfile(rootDir,mouse,sessions{s},'DFF.mat');
        hypFile = fullfile(rootDir,mouse,sessions{s},'Hypnogram.mat');
        [DFF,hyp] = loadSessionData(dffFile,hypFile);

        remMask = hyp==4;
        remFrames(s) = sum(remMask);

        remDFF = DFF(remMask,:);
        mu = mean(remDFF,1,'omitnan');
        sd = std(remDFF,0,1,'omitnan');
        sd(sd==0 | ~isfinite(sd)) = NaN;

        Z = nan(size(DFF));
        Z(remMask,:) = bsxfun(@rdivide,bsxfun(@minus,remDFF,mu),sd);

        data{s}.DFF = DFF;
        data{s}.hyp = hyp;
        data{s}.Z = Z;
        data{s}.nBoutons = size(DFF,2);
    end

    if any(remFrames<=0)
        error('%s: at least one requested session has no REM.',mouse);
    end

    targetFrames = min(remFrames);

    % Replicate-level storage: each session can have a different number of boutons,
    % so only mouse-level summary metrics are compared.
    valsGlobal = nan(nReps,nS);
    valsEver = nan(nReps,nS);
    valsTwoPlus = nan(nReps,nS);
    vals50 = nan(nReps,nS);
    valsNevents = nan(nReps,nS);

    for r = 1:nReps
        for s = 1:nS
            segs = sampleStateSegments(data{s}.hyp,4,targetFrames);
            idxFrames = segmentsToIndices(segs);

            boutonMean = mean(data{s}.DFF(idxFrames,:),1,'omitnan');
            valsGlobal(r,s) = median(boutonMean,'omitnan');

            nEvents = eventCountsInSegments(data{s}.Z,segs,zThr,minFrames);
            valsNevents(r,s) = sum(nEvents,'omitnan');
            valsEver(r,s) = mean(nEvents>=1);
            valsTwoPlus(r,s) = mean(nEvents>=2);
            vals50(r,s) = fractionBoutonsForHalfEvents(nEvents);
        end
    end

    summaryTable = table();
    repTable = table();

    for s = 1:nS
        valid50 = sum(isfinite(vals50(:,s)));

        row = table({mouse},{sessions{s}},targetFrames,targetFrames/fps, ...
            data{s}.nBoutons, ...
            median(valsGlobal(:,s),'omitnan'), ...
            percentileFinite(valsGlobal(:,s),2.5), ...
            percentileFinite(valsGlobal(:,s),97.5), ...
            median(valsEver(:,s),'omitnan'), ...
            percentileFinite(valsEver(:,s),2.5), ...
            percentileFinite(valsEver(:,s),97.5), ...
            median(valsTwoPlus(:,s),'omitnan'), ...
            percentileFinite(valsTwoPlus(:,s),2.5), ...
            percentileFinite(valsTwoPlus(:,s),97.5), ...
            median(vals50(:,s),'omitnan'), ...
            percentileFinite(vals50(:,s),2.5), ...
            percentileFinite(vals50(:,s),97.5), ...
            valid50, ...
            median(valsNevents(:,s),'omitnan'), ...
            'VariableNames',{'Mouse','Session','MatchedREMFrames','MatchedREMDurationSec', ...
            'Nboutons','MatchedGlobalMedianDFF','Global_CI2p5','Global_CI97p5', ...
            'MatchedFractionEver','Ever_CI2p5','Ever_CI97p5', ...
            'FractionTwoPlusEvents','TwoPlus_CI2p5','TwoPlus_CI97p5', ...
            'BoutonsFor50pctEvents','Concentration_CI2p5','Concentration_CI97p5', ...
            'ValidConcentrationReplicates','MedianTotalEventsInWindow'});
        summaryTable = [summaryTable; row]; %#ok<AGROW>

        for r = 1:nReps
            rr = table({mouse},{sessions{s}},r,targetFrames, ...
                valsGlobal(r,s),valsEver(r,s),valsTwoPlus(r,s),vals50(r,s),valsNevents(r,s), ...
                'VariableNames',{'Mouse','Session','Replicate','MatchedREMFrames', ...
                'GlobalMedianDFF','FractionEver','FractionTwoPlusEvents', ...
                'BoutonsFor50pctEvents','TotalEvents'});
            repTable = [repTable; rr]; %#ok<AGROW>
        end
    end
end

function nEvents = eventCountsInSegments(Z,segs,zThr,minFrames)
    nB = size(Z,2);
    nEvents = zeros(1,nB);

    for i = 1:size(segs,1)
        z = Z(segs(i,1):segs(i,2),:);

        for b = 1:nB
            mask = isfinite(z(:,b)) & z(:,b)>=zThr;
            [rs,re] = findBouts(mask);
            if isempty(rs), continue; end
            lens = re-rs+1;
            nEvents(b) = nEvents(b) + sum(lens>=minFrames);
        end
    end
end




function HM = highActivityMetricsInSegments(DFF,Z,segs,zThr,minFrames)
    nB = size(DFF,2);
    nEvents = zeros(1,nB);
    maxEventPeakRaw = nan(1,nB);

    for i = 1:size(segs,1)
        z = Z(segs(i,1):segs(i,2),:);
        raw = DFF(segs(i,1):segs(i,2),:);
        for b = 1:nB
            mask = isfinite(z(:,b)) & z(:,b)>=zThr;
            [rs,re] = findBouts(mask);
            if isempty(rs), continue; end
            lens = re-rs+1;
            keep = find(lens>=minFrames);
            for kk = 1:numel(keep)
                j = keep(kk);
                ii = rs(j):re(j);
                nEvents(b) = nEvents(b)+1;
                pk = max(raw(ii,b),[],'omitnan');
                if isnan(maxEventPeakRaw(b)) || pk>maxEventPeakRaw(b)
                    maxEventPeakRaw(b)=pk;
                end
            end
        end
    end
    HM.nEvents = nEvents;
    HM.maxEventPeakRaw = maxEventPeakRaw;
end

function q = percentileVectorLocal(x,pct)
    x = x(:);
    x = x(isfinite(x));
    if isempty(x), q=NaN; return; end
    x = sort(x);
    if numel(x)==1, q=x; return; end
    pos = 1 + (pct/100)*(numel(x)-1);
    lo = floor(pos); hi = ceil(pos);
    if lo==hi
        q=x(lo);
    else
        q=x(lo)+(pos-lo)*(x(hi)-x(lo));
    end
end

function q = percentileColumnsLocal(X,pct)
    q = nan(1,size(X,2));
    for c=1:size(X,2)
        q(c)=percentileVectorLocal(X(:,c),pct);
    end
end








function exportGraphPadGlobalMedianV13(T,outDir)
    % Export the exact mouse-level values used for the duration-matched
    % global-activity statistics, in GraphPad-friendly wide format.
    %
    % Each row = one mouse.
    % Each state = one paired column.
    % Values are the final mouse-level summaries:
    %   median across duration-matching resampling repeats of
    %   median bouton DeltaF/F for that state.
    %
    % Separate files are written for Hab, FC and Recall, plus one combined
    % all-stage table. Missing Recall data remain NaN/blank.

    sessions = {'Hab','FC','Recall'};
    states = {'Wake','NREM','REM'};

    % Master mouse order across all sessions.
    allMice = unique(T.Mouse,'stable');
    nM = numel(allMice);

    % Combined wide table starts with mouse IDs.
    Combined = table(allMice,'VariableNames',{'Mouse'});

    for s = 1:numel(sessions)
        session = sessions{s};
        S = T(strcmp(T.Session,session),:);

        X = nan(nM,3);

        for i = 1:nM
            for st = 1:3
                k = strcmp(S.Mouse,allMice{i}) & strcmp(S.State,states{st});
                if any(k)
                    vals = S.MatchedGlobalMedianDFF(k);
                    vals = vals(isfinite(vals));
                    if ~isempty(vals)
                        % There should normally be exactly one summary value.
                        X(i,st) = vals(1);
                    end
                end
            end
        end

        % Session-specific table: keep only mice with at least one value.
        keep = any(isfinite(X),2);
        SessTable = table(allMice(keep),X(keep,1),X(keep,2),X(keep,3), ...
            'VariableNames',{'Mouse','Wake','NREM','REM'});

        writetable(SessTable,fullfile(outDir, ...
            sprintf('GraphPad_%s_MedianBoutonDFF_v13.csv',session)));

        % Add to combined table.
        Combined.([session '_Wake']) = X(:,1);
        Combined.([session '_NREM']) = X(:,2);
        Combined.([session '_REM']) = X(:,3);
    end

    writetable(Combined,fullfile(outDir,'GraphPad_AllStages_MedianBoutonDFF_v13.csv'));

    % Also export a long-format QC table containing exactly the same values.
    LongRows = {};
    for i = 1:height(T)
        LongRows(end+1,:) = {T.Mouse{i},T.Session{i},T.State{i}, ...
            T.MatchedGlobalMedianDFF(i)}; %#ok<AGROW>
    end
    LongTable = cell2table(LongRows,'VariableNames', ...
        {'Mouse','Session','State','MatchedGlobalMedianBoutonDFF'});
    writetable(LongTable,fullfile(outDir,'GraphPad_AllStages_MedianBoutonDFF_LONG_v13.csv'));

    % Human-readable note for Prism import.
    fid = fopen(fullfile(outDir,'GraphPad_GlobalMedianBoutonDFF_v13_README.txt'),'w');
    fprintf(fid,'GRAPH PAD / PRISM INPUT VALUES FOR FIGURE 1 GLOBAL ACTIVITY\n\n');
    fprintf(fid,'Each row is one biological replicate (mouse).\n');
    fprintf(fid,'For each session, enter Wake, NREM and REM as three matched columns.\n');
    fprintf(fid,'The values are the exact mouse-level summaries used by the MATLAB statistics:\n');
    fprintf(fid,'median across duration-matched resampling repeats of the median bouton DeltaF/F.\n\n');
    fprintf(fid,'Files:\n');
    fprintf(fid,'  GraphPad_Hab_MedianBoutonDFF_v13.csv\n');
    fprintf(fid,'  GraphPad_FC_MedianBoutonDFF_v13.csv\n');
    fprintf(fid,'  GraphPad_Recall_MedianBoutonDFF_v13.csv\n');
    fprintf(fid,'  GraphPad_AllStages_MedianBoutonDFF_v13.csv\n');
    fprintf(fid,'  GraphPad_AllStages_MedianBoutonDFF_LONG_v13.csv\n\n');
    fprintf(fid,'Recall contains N=5.\n');
    fprintf(fid,'Do not treat boutons as biological replicates; the paired rows are mice.\n');
    fclose(fid);

    % Display in command window for immediate copy/paste if desired.
    disp(' ');
    disp('===== V13 GraphPad-ready duration-matched global activity values =====');
    for s = 1:numel(sessions)
        session = sessions{s};
        fn = fullfile(outDir,sprintf('GraphPad_%s_MedianBoutonDFF_v13.csv',session));
        disp(session);
        disp(readtable(fn));
    end
end

function exportAllGlobalStatePairwiseV12_2(T,outDir)
    % Export exact omnibus and all pairwise P values (raw + Holm-Sidak)
    % for Hab, FC and Recall duration-matched global activity.
    sessions = {'Hab','FC','Recall'};
    rows = {};

    for s = 1:numel(sessions)
        session = sessions{s};
        S = T(strcmp(T.Session,session),:);
        if isempty(S), continue; end

        [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        complete = all(isfinite(X),2);
        Xc = X(complete,:);
        miceC = mice(complete); %#ok<NASGU>

        if size(Xc,1) < 2, continue; end

        [pOmni,omniLabel,Fomni,df1GG,df2GG,epsilonGG] = repeatedMeasuresOmnibusV5(Xc); %#ok<ASGLU>

        [p12,t12,df12] = pairedTtestV7(Xc(:,1),Xc(:,2));
        [p13,t13,df13] = pairedTtestV7(Xc(:,1),Xc(:,3));
        [p23,t23,df23] = pairedTtestV7(Xc(:,2),Xc(:,3));

        pRaw = [p12 p13 p23];
        pAdj = holmSidakAdjust(pRaw);

        pairs = {'Wake vs NREM','Wake vs REM','NREM vs REM'};
        tvals = [t12 t13 t23];
        dfs = [df12 df13 df23];

        for j = 1:3
            rows(end+1,:) = {session,size(Xc,1),pOmni, ...
                pairs{j},tvals(j),dfs(j),pRaw(j),pAdj(j)}; %#ok<AGROW>
        end
    end

    if isempty(rows), return; end

    PairwiseStats = cell2table(rows,'VariableNames', ...
        {'Session','N','RM_ANOVA_GG_P','Comparison','t','df','P_raw','P_HolmSidak'});

    writetable(PairwiseStats,fullfile(outDir,'GlobalStatePairwiseStats_v12_2.csv'));

    fid = fopen(fullfile(outDir,'GlobalStatePairwiseStats_v12_2.txt'),'w');
    fprintf(fid,'Duration-matched global activity: exact state statistics\n\n');
    for s = 1:numel(sessions)
        session = sessions{s};
        k = strcmp(PairwiseStats.Session,session);
        if ~any(k), continue; end
        Tsub = PairwiseStats(k,:);
        fprintf(fid,'%s | N=%d | RM-ANOVA (GG) P=%.8g\n', ...
            session,Tsub.N(1),Tsub.RM_ANOVA_GG_P(1));
        for r = 1:height(Tsub)
            fprintf(fid,'  %s: t(%d)=%.4f, raw P=%.8g, Holm-Sidak P=%.8g\n', ...
                Tsub.Comparison{r},Tsub.df(r),Tsub.t(r), ...
                Tsub.P_raw(r),Tsub.P_HolmSidak(r));
        end
        fprintf(fid,'\n');
    end
    fclose(fid);

    disp(PairwiseStats);
end

function makeFig1V12_GlobalSuppressionAcrossSessions(T,figDir)
    % V12: same duration-matched global Wake/NREM/REM analysis for
    % Habituation, post-FC and Recall. This explicitly shows whether the
    % REM-associated global suppression is stage dependent.
    sessions = {'Hab','FC','Recall'};

    f = figure('Color','w','Position',[60 100 1650 470]);

    for s = 1:numel(sessions)
        session = sessions{s};
        S = T(strcmp(T.Session,session),:);
        if isempty(S), continue; end

        [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        cols = lines(numel(mice));

        ax = subplot(1,3,s); hold(ax,'on');
        plotPairedBoxV5(ax,X,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax,'Median bouton \DeltaF/F');
        title(ax,sprintf('%s: duration-matched global activity (N=%d)', ...
            session,sum(all(isfinite(X),2))));
        addThreeLevelStatsCleanV10(ax,X,{'Wake','NREM','REM'});
        box(ax,'off');
    end

    saveFigureBothV11(f,figDir,'Fig1_v12_GlobalSuppression_Hab_FC_Recall');
    close(f);

    % Also save Hab and Recall as standalone editable figures, matching
    % the focused FC panel format.
    standaloneSessions = {'Hab','Recall'};
    for s = 1:numel(standaloneSessions)
        session = standaloneSessions{s};
        S = T(strcmp(T.Session,session),:);
        if isempty(S), continue; end

        [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        cols = lines(numel(mice));

        f2 = figure('Color','w','Position',[100 100 520 450]);
        ax2 = axes(f2); hold(ax2,'on');
        plotPairedBoxV5(ax2,X,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax2,'Median bouton \DeltaF/F');
        title(ax2,sprintf('%s: duration-matched global activity (N=%d)', ...
            session,sum(all(isfinite(X),2))));
        addThreeLevelStatsCleanV10(ax2,X,{'Wake','NREM','REM'});
        box(ax2,'off');

        saveFigureBothV11(f2,figDir, ...
            sprintf('Fig1_v12_%s_GlobalSuppression',session));
        close(f2);
    end
end

function makeFig1V11_GlobalSuppressionF(T,figDir)
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 520 450]);
    ax = axes(f); hold(ax,'on');

    plotPairedBoxV5(ax,X,{'Wake','NREM','REM'},mice,cols);
    ylabel(ax,'Median bouton \DeltaF/F');
    title(ax,sprintf('FC: duration-matched global activity (N=%d)', ...
        sum(all(isfinite(X),2))));
    addThreeLevelStatsCleanV10(ax,X,{'Wake','NREM','REM'});
    box(ax,'off');

    saveFigureBothV11(f,figDir,'Fig1_v11_F_GlobalSuppression');
    close(f);
end

function makeFig1V11_EscapeCompositeFC(EscapeSummary,EscapeBoutonAll,figDir)
    S = EscapeSummary(strcmp(EscapeSummary.Session,'FC'),:);
    if isempty(S), return; end

    mice = unique(S.Mouse,'stable');
    nM = numel(mice);
    cols = lines(nM);

    fracEscape = nan(nM,1);
    medIdx = nan(nM,1);
    p90Idx = nan(nM,1);

    for i = 1:nM
        k = strcmp(S.Mouse,mice{i});
        fracEscape(i) = S.FractionSustainedEscape(find(k,1,'first'));
        medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
        p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
    end

    f = figure('Color','w','Position',[60 100 1800 450]);

    % G1: per-mouse suppression heterogeneity.
    ax1 = subplot(1,4,1); hold(ax1,'on');
    suppressed = 100*(1-fracEscape);
    escaped = 100*fracEscape;
    barWidth = 0.72;
    for i = 1:nM
        rectangle(ax1,'Position',[i-barWidth/2,0,barWidth,suppressed(i)], ...
            'FaceColor',[0.88 0.88 0.88],'EdgeColor','none');
        rectangle(ax1,'Position',[i-barWidth/2,suppressed(i),barWidth,escaped(i)], ...
            'FaceColor',cols(i,:),'EdgeColor','none');
    end
    ylim(ax1,[0 100]); xlim(ax1,[0.4 nM+0.6]);
    set(ax1,'XTick',1:nM,'XTickLabel',mice);
    xtickangle(ax1,45);
    ylabel(ax1,'Boutons (%)');
    title(ax1,'FC REM: suppression heterogeneity');
    hSupp = plot(ax1,nan,nan,'s','MarkerSize',10,'MarkerFaceColor',[0.88 0.88 0.88], ...
        'MarkerEdgeColor','none');
    hEsc = plot(ax1,nan,nan,'s','MarkerSize',10,'MarkerFaceColor',[0.2 0.2 0.2], ...
        'MarkerEdgeColor','none');
    legend(ax1,[hSupp hEsc],{'Suppressed','Sustained escape'}, ...
        'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
    box(ax1,'off');

    % G2: direct fraction quantification.
    ax2 = subplot(1,4,2); hold(ax2,'on');
    boxplot(ax2,100*fracEscape,'Labels',{'FC REM'},'Symbol','','Widths',0.35, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:nM
        plot(ax2,1,100*fracEscape(i),'o','Color',cols(i,:), ...
            'MarkerSize',8,'LineWidth',1.6,'MarkerFaceColor','w');
    end
    medEsc = 100*median(fracEscape,'omitnan');
    ylabel(ax2,'Sustained absolute REM-escape boutons (%)');
    title(ax2,'REM >= max(Wake,NREM) P95 for \geq3 frames');
    text(ax2,0.05,0.95,sprintf('median = %.1f%%',medEsc), ...
        'Units','normalized','VerticalAlignment','top','FontSize',9);
    box(ax2,'off');

    % G3: median vs P90 escape index.
    ax3 = subplot(1,4,3); hold(ax3,'on');
    yline(ax3,0,'--','LineWidth',1,'HandleVisibility','off');
    for i = 1:nM
        plot(ax3,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
            'LineWidth',1.5,'MarkerSize',7,'MarkerFaceColor','w');
    end
    boxplot(ax3,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','', ...
        'Widths',0.38,'Colors',[0.35 0.35 0.35]);
    ylabel(ax3,'REM P95 - max non-REM P95 (\DeltaF/F)');
    title(ax3,'Escape index across bouton distribution');
    [pPair,tPair,dfPair] = pairedTtestV7(medIdx,p90Idx);
    text(ax3,0.04,0.96,sprintf('paired t(%d)=%.2f, P=%s', ...
        dfPair,tPair,pNumberV5(pPair)), ...
        'Units','normalized','VerticalAlignment','top','FontSize',9);
    box(ax3,'off');

    % G4: ECDF descriptive.
    ax4 = subplot(1,4,4); hold(ax4,'on');
    xline(ax4,0,'--','LineWidth',1.2,'HandleVisibility','off');
    allX = [];
    for i = 1:nM
        k = strcmp(EscapeBoutonAll.Mouse,mice{i}) & strcmp(EscapeBoutonAll.Session,'FC');
        x = EscapeBoutonAll.MedianMatchedEscapeIndex(k);
        x = sort(x(isfinite(x)));
        allX = [allX; x(:)]; %#ok<AGROW>
        if isempty(x), continue; end
        y = (1:numel(x))'/numel(x);
        plot(ax4,x,y,'Color',cols(i,:),'LineWidth',1.5);
    end
    xlabel(ax4,'Bouton escape index (\DeltaF/F)');
    ylabel(ax4,'Cumulative fraction of boutons');
    title(ax4,'Bouton-level escape-index distributions');
    legend(ax4,mice,'Location','southeast','FontSize',8,'Box','off');
    text(ax4,0.03,0.97,'descriptive only', ...
        'Units','normalized','VerticalAlignment','top','FontSize',8.5);
    if ~isempty(allX)
        lo = percentileVectorLocal(allX,1);
        hi = percentileVectorLocal(allX,99.5);
        if isfinite(lo) && isfinite(hi) && hi>lo
            xlim(ax4,[lo hi]);
        end
    end
    box(ax4,'off');

    saveFigureBothV11(f,figDir,'Fig1_v11_G_EscapeFromSuppression_FC');
    close(f);
end

function makeFig1V11_EscapeAcrossSessions(EscapeSummary,EscapeBoutonAll,figDir)
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 50 1400 1150]);

    for s = 1:3
        session = sessions{s};
        S = EscapeSummary(strcmp(EscapeSummary.Session,session),:);
        if isempty(S), continue; end

        mice = unique(S.Mouse,'stable');
        nM = numel(mice);
        cols = lines(nM);
        fracEscape = nan(nM,1);
        medIdx = nan(nM,1);
        p90Idx = nan(nM,1);

        for i = 1:nM
            k = strcmp(S.Mouse,mice{i});
            fracEscape(i) = S.FractionSustainedEscape(find(k,1,'first'));
            medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
            p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
        end

        ax1 = subplot(3,3,(s-1)*3+1); hold(ax1,'on');
        boxplot(ax1,100*fracEscape,'Labels',{session},'Symbol','','Widths',0.35, ...
            'Colors',[0.35 0.35 0.35]);
        for i = 1:nM
            plot(ax1,1,100*fracEscape(i),'o','Color',cols(i,:), ...
                'MarkerSize',7,'LineWidth',1.5,'MarkerFaceColor','w');
        end
        ylabel(ax1,'Sustained REM-escape boutons (%)');
        title(ax1,sprintf('%s: REM >= max(Wake,NREM) P95 for \\geq3 frames',session));
        text(ax1,0.04,0.95,sprintf('median = %.1f%%',100*median(fracEscape,'omitnan')), ...
            'Units','normalized','VerticalAlignment','top','FontSize',8.5);
        box(ax1,'off');

        ax2 = subplot(3,3,(s-1)*3+2); hold(ax2,'on');
        yline(ax2,0,'--','LineWidth',1,'HandleVisibility','off');
        for i = 1:nM
            plot(ax2,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
                'LineWidth',1.3,'MarkerSize',6,'MarkerFaceColor','w');
        end
        boxplot(ax2,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','', ...
            'Widths',0.35,'Colors',[0.35 0.35 0.35]);
        ylabel(ax2,'REM P95 - max non-REM P95 (\DeltaF/F)');
        title(ax2,sprintf('%s: escape-index summary',session));
        [pPair,tPair,dfPair] = pairedTtestV7(medIdx,p90Idx);
        text(ax2,0.04,0.96,sprintf('paired t(%d)=%.2f, P=%s', ...
            dfPair,tPair,pNumberV5(pPair)), ...
            'Units','normalized','VerticalAlignment','top','FontSize',8.5);
        box(ax2,'off');

        ax3 = subplot(3,3,(s-1)*3+3); hold(ax3,'on');
        xline(ax3,0,'--','LineWidth',1.1,'HandleVisibility','off');
        allX = [];
        for i = 1:nM
            k = strcmp(EscapeBoutonAll.Mouse,mice{i}) & strcmp(EscapeBoutonAll.Session,session);
            x = EscapeBoutonAll.MedianMatchedEscapeIndex(k);
            x = sort(x(isfinite(x)));
            allX = [allX; x(:)]; %#ok<AGROW>
            if isempty(x), continue; end
            y = (1:numel(x))'/numel(x);
            plot(ax3,x,y,'Color',cols(i,:),'LineWidth',1.2);
        end
        xlabel(ax3,'Bouton escape index (\DeltaF/F)');
        ylabel(ax3,'Cumulative fraction');
        title(ax3,sprintf('%s: bouton escape-index ECDF',session));
        text(ax3,0.03,0.96,'descriptive only', ...
            'Units','normalized','VerticalAlignment','top','FontSize',8);
        if ~isempty(allX)
            lo = percentileVectorLocal(allX,1);
            hi = percentileVectorLocal(allX,99.5);
            if isfinite(lo) && isfinite(hi) && hi>lo
                xlim(ax3,[lo hi]);
            end
        end
        box(ax3,'off');
    end

    saveFigureBothV11(f,figDir,'Fig1_v11_Escape_Hab_FC_Recall');
    close(f);
end

function makeFig1V11_StageComparisons(EscapeSummary,figDir)
    % Direct longitudinal stage comparison using complete cases only.
    sessions = {'Hab','FC','Recall'};

    [miceFrac,Xfrac] = pivotEscapeSessionsV8(EscapeSummary,'FractionSustainedEscape',sessions);
    [miceMed,Xmed] = pivotEscapeSessionsV8(EscapeSummary,'MedianP95EscapeIndex',sessions);
    [miceP90,Xp90] = pivotEscapeSessionsV8(EscapeSummary,'P90P95EscapeIndex',sessions);

    f = figure('Color','w','Position',[80 80 1450 430]);

    % A: sustained escape fraction across stages.
    ax1 = subplot(1,3,1); hold(ax1,'on');
    cols1 = lines(numel(miceFrac));
    plotPairedBoxV5(ax1,100*Xfrac,sessions,miceFrac,cols1);
    ylabel(ax1,'Sustained REM-escape boutons (%)');
    title(ax1,sprintf('Escape fraction across stages (complete N=%d)',sum(all(isfinite(Xfrac),2))));
    addThreeLevelStatsCleanV10(ax1,100*Xfrac,sessions);
    box(ax1,'off');

    % B: median escape index across stages.
    ax2 = subplot(1,3,2); hold(ax2,'on');
    cols2 = lines(numel(miceMed));
    plotPairedBoxV5(ax2,Xmed,sessions,miceMed,cols2);
    yline(ax2,0,'--','LineWidth',1,'HandleVisibility','off');
    ylabel(ax2,'Median escape index (\DeltaF/F)');
    title(ax2,sprintf('Median escape index across stages (complete N=%d)',sum(all(isfinite(Xmed),2))));
    addThreeLevelStatsCleanV10(ax2,Xmed,sessions);
    box(ax2,'off');

    % C: P90 escape index across stages.
    ax3 = subplot(1,3,3); hold(ax3,'on');
    cols3 = lines(numel(miceP90));
    plotPairedBoxV5(ax3,Xp90,sessions,miceP90,cols3);
    yline(ax3,0,'--','LineWidth',1,'HandleVisibility','off');
    ylabel(ax3,'P90 escape index (\DeltaF/F)');
    title(ax3,sprintf('Upper-tail escape index across stages (complete N=%d)',sum(all(isfinite(Xp90),2))));
    addThreeLevelStatsCleanV10(ax3,Xp90,sessions);
    box(ax3,'off');

    saveFigureBothV11(f,figDir,'Fig1_v11_StageComparisons_EscapeMetrics');
    close(f);
end

function saveFigureBothV11(f,figDir,baseName)
    % Save publication PNG and editable MATLAB figure.
    pngPath = fullfile(figDir,[baseName '.png']);
    figPath = fullfile(figDir,[baseName '.fig']);
    print(f,pngPath,'-dpng','-r300');
    try
        savefig(f,figPath);
    catch
        % Compatibility fallback for older MATLAB releases.
        hgsave(f,figPath);
    end
end

function makeFig1V10_GlobalSuppressionF(T,figDir)
    % Main Fig. 1F. Clean stats: omnibus shown once, significant
    % Holm-Sidak pairwise comparisons shown only as brackets.
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 520 450]);
    ax = axes(f); hold(ax,'on');

    plotPairedBoxV5(ax,X,{'Wake','NREM','REM'},mice,cols);
    ylabel(ax,'Median bouton \DeltaF/F');
    title(ax,sprintf('FC: duration-matched global activity (N=%d)', ...
        sum(all(isfinite(X),2))));
    addThreeLevelStatsCleanV10(ax,X,{'Wake','NREM','REM'});
    box(ax,'off');

    print(f,fullfile(figDir,'Fig1_v10_F_GlobalSuppression.png'),'-dpng','-r300');
    close(f);
end

function makeFig1V10_EscapeCompositeFC(EscapeSummary,EscapeBoutonAll,figDir)
    % Main Fig. 1G. Four complementary views of the post-FC escape population.
    S = EscapeSummary(strcmp(EscapeSummary.Session,'FC'),:);
    if isempty(S), return; end

    mice = unique(S.Mouse,'stable');
    nM = numel(mice);
    cols = lines(nM);

    fracEscape = nan(nM,1);
    medIdx = nan(nM,1);
    p90Idx = nan(nM,1);

    for i = 1:nM
        k = strcmp(S.Mouse,mice{i});
        fracEscape(i) = S.FractionSustainedEscape(find(k,1,'first'));
        medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
        p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
    end

    f = figure('Color','w','Position',[60 100 1800 450]);

    % G1: mouse-by-mouse suppressed vs sustained escape.
    ax1 = subplot(1,4,1); hold(ax1,'on');
    suppressed = 100*(1-fracEscape);
    escaped = 100*fracEscape;
    barWidth = 0.72;
    for i = 1:nM
        rectangle(ax1,'Position',[i-barWidth/2,0,barWidth,suppressed(i)], ...
            'FaceColor',[0.88 0.88 0.88],'EdgeColor','none');
        rectangle(ax1,'Position',[i-barWidth/2,suppressed(i),barWidth,escaped(i)], ...
            'FaceColor',cols(i,:),'EdgeColor','none');
    end
    ylim(ax1,[0 100]); xlim(ax1,[0.4 nM+0.6]);
    set(ax1,'XTick',1:nM,'XTickLabel',mice);
    xtickangle(ax1,45);
    ylabel(ax1,'Boutons (%)');
    title(ax1,'FC REM: suppression heterogeneity');
    box(ax1,'off');

    % simple legend proxies
    hSupp = plot(ax1,nan,nan,'s','MarkerSize',10,'MarkerFaceColor',[0.88 0.88 0.88], ...
        'MarkerEdgeColor','none');
    hEsc = plot(ax1,nan,nan,'s','MarkerSize',10,'MarkerFaceColor',[0.2 0.2 0.2], ...
        'MarkerEdgeColor','none');
    legend(ax1,[hSupp hEsc],{'Suppressed','Sustained escape'}, ...
        'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);

    % G2: direct mouse-level quantification the user requested.
    ax2 = subplot(1,4,2); hold(ax2,'on');
    boxplot(ax2,100*fracEscape,'Labels',{'FC REM'},'Symbol','','Widths',0.35, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:nM
        plot(ax2,1,100*fracEscape(i),'o','Color',cols(i,:), ...
            'MarkerSize',8,'LineWidth',1.6,'MarkerFaceColor','w');
    end
    medEsc = 100*median(fracEscape,'omitnan');
    ylabel(ax2,'Sustained absolute REM-escape boutons (%)');
    title(ax2,'REM >= max(Wake,NREM) P95 for \geq3 frames');
    text(ax2,0.05,0.95,sprintf('median = %.1f%%',medEsc), ...
        'Units','normalized','VerticalAlignment','top','FontSize',9);
    box(ax2,'off');

    % G3: typical bouton vs upper tail.
    ax3 = subplot(1,4,3); hold(ax3,'on');
    yline(ax3,0,'--','LineWidth',1,'HandleVisibility','off');
    for i = 1:nM
        plot(ax3,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
            'LineWidth',1.5,'MarkerSize',7,'MarkerFaceColor','w');
    end
    boxplot(ax3,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','', ...
        'Widths',0.38,'Colors',[0.35 0.35 0.35]);
    ylabel(ax3,'REM P95 - max non-REM P95 (\DeltaF/F)');
    title(ax3,'Escape index across bouton distribution');
    [pPair,tPair,dfPair] = pairedTtestV7(medIdx,p90Idx);
    text(ax3,0.04,0.96,sprintf('paired t(%d)=%.2f, P=%s', ...
        dfPair,tPair,pNumberV5(pPair)), ...
        'Units','normalized','VerticalAlignment','top','FontSize',9);
    box(ax3,'off');

    % G4: complete bouton-level ECDF; descriptive only.
    ax4 = subplot(1,4,4); hold(ax4,'on');
    xline(ax4,0,'--','LineWidth',1.2,'HandleVisibility','off');

    allX = [];
    for i = 1:nM
        k = strcmp(EscapeBoutonAll.Mouse,mice{i}) & strcmp(EscapeBoutonAll.Session,'FC');
        x = EscapeBoutonAll.MedianMatchedEscapeIndex(k);
        x = sort(x(isfinite(x)));
        allX = [allX; x(:)]; %#ok<AGROW>
        if isempty(x), continue; end
        y = (1:numel(x))'/numel(x);
        plot(ax4,x,y,'Color',cols(i,:),'LineWidth',1.5);
    end
    xlabel(ax4,'Bouton escape index (\DeltaF/F)');
    ylabel(ax4,'Cumulative fraction of boutons');
    title(ax4,'Bouton-level escape-index distributions');
    legend(ax4,mice,'Location','southeast','FontSize',8,'Box','off');
    text(ax4,0.03,0.97,'descriptive only', ...
        'Units','normalized','VerticalAlignment','top','FontSize',8.5);

    % Preserve full data but use a more informative main view if a very long
    % negative tail compresses the zero-crossing region.
    if ~isempty(allX)
        lo = percentileVectorLocal(allX,1);
        hi = percentileVectorLocal(allX,99.5);
        if isfinite(lo) && isfinite(hi) && hi>lo
            xlim(ax4,[lo hi]);
        end
    end
    box(ax4,'off');

    print(f,fullfile(figDir,'Fig1_v10_G_EscapeFromSuppression_FC.png'),'-dpng','-r300');
    close(f);
end

function makeFig1V10_EscapeAcrossSessions(EscapeSummary,EscapeBoutonAll,figDir)
    % Companion/QC figure: same analyses in Hab, FC and Recall.
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 50 1400 1150]);

    for s = 1:3
        session = sessions{s};
        S = EscapeSummary(strcmp(EscapeSummary.Session,session),:);
        if isempty(S), continue; end

        mice = unique(S.Mouse,'stable');
        nM = numel(mice);
        cols = lines(nM);
        fracEscape = nan(nM,1);
        medIdx = nan(nM,1);
        p90Idx = nan(nM,1);

        for i = 1:nM
            k = strcmp(S.Mouse,mice{i});
            fracEscape(i) = S.FractionSustainedEscape(find(k,1,'first'));
            medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
            p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
        end

        % Column 1: direct escape-fraction quantification.
        ax1 = subplot(3,3,(s-1)*3+1); hold(ax1,'on');
        boxplot(ax1,100*fracEscape,'Labels',{session},'Symbol','','Widths',0.35, ...
            'Colors',[0.35 0.35 0.35]);
        for i = 1:nM
            plot(ax1,1,100*fracEscape(i),'o','Color',cols(i,:), ...
                'MarkerSize',7,'LineWidth',1.5,'MarkerFaceColor','w');
        end
        ylabel(ax1,'Sustained REM-escape boutons (%)');
        title(ax1,sprintf('%s: REM > non-REM P95 for \\geq3 frames',session));
        text(ax1,0.04,0.95,sprintf('median = %.1f%%',100*median(fracEscape,'omitnan')), ...
            'Units','normalized','VerticalAlignment','top','FontSize',8.5);
        box(ax1,'off');

        % Column 2: median vs P90.
        ax2 = subplot(3,3,(s-1)*3+2); hold(ax2,'on');
        yline(ax2,0,'--','LineWidth',1,'HandleVisibility','off');
        for i = 1:nM
            plot(ax2,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
                'LineWidth',1.3,'MarkerSize',6,'MarkerFaceColor','w');
        end
        boxplot(ax2,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','', ...
            'Widths',0.35,'Colors',[0.35 0.35 0.35]);
        ylabel(ax2,'REM P95 - max non-REM P95 (\DeltaF/F)');
        title(ax2,sprintf('%s: escape-index summary',session));
        [pPair,tPair,dfPair] = pairedTtestV7(medIdx,p90Idx);
        text(ax2,0.04,0.96,sprintf('paired t(%d)=%.2f, P=%s', ...
            dfPair,tPair,pNumberV5(pPair)), ...
            'Units','normalized','VerticalAlignment','top','FontSize',8.5);
        box(ax2,'off');

        % Column 3: descriptive ECDF.
        ax3 = subplot(3,3,(s-1)*3+3); hold(ax3,'on');
        xline(ax3,0,'--','LineWidth',1.1,'HandleVisibility','off');
        allX = [];
        for i = 1:nM
            k = strcmp(EscapeBoutonAll.Mouse,mice{i}) & strcmp(EscapeBoutonAll.Session,session);
            x = EscapeBoutonAll.MedianMatchedEscapeIndex(k);
            x = sort(x(isfinite(x)));
            allX = [allX; x(:)]; %#ok<AGROW>
            if isempty(x), continue; end
            y = (1:numel(x))'/numel(x);
            plot(ax3,x,y,'Color',cols(i,:),'LineWidth',1.2);
        end
        xlabel(ax3,'Bouton escape index (\DeltaF/F)');
        ylabel(ax3,'Cumulative fraction');
        title(ax3,sprintf('%s: bouton escape-index ECDF',session));
        text(ax3,0.03,0.96,'descriptive only', ...
            'Units','normalized','VerticalAlignment','top','FontSize',8);
        if ~isempty(allX)
            lo = percentileVectorLocal(allX,1);
            hi = percentileVectorLocal(allX,99.5);
            if isfinite(lo) && isfinite(hi) && hi>lo
                xlim(ax3,[lo hi]);
            end
        end
        box(ax3,'off');
    end

    print(f,fullfile(figDir,'Fig1_v10_Escape_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function addThreeLevelStatsCleanV10(ax,X,labels)
    ok = all(isfinite(X),2);
    X = X(ok,:);
    if size(X,1)<2, return; end

    [pOmni,omniLabel] = repeatedMeasuresOmnibusV5(X);

    pairs = [1 2;1 3;2 3];
    pRaw = nan(3,1);
    for k = 1:3
        [pRaw(k),~,~] = pairedTtestV7(X(:,pairs(k,1)),X(:,pairs(k,2)));
    end
    pAdj = holmSidakAdjust(pRaw);

    yl = ylim(ax);
    yr = yl(2)-yl(1);
    if ~isfinite(yr) || yr<=0, yr=1; end
    dataMax = max(X(:));
    base = dataMax + 0.10*yr;
    step = 0.13*yr;
    lev = 0;

    for k = 1:3
        if isfinite(pAdj(k)) && pAdj(k)<0.05
            lev = lev+1;
            y = base + (lev-1)*step;
            x1 = pairs(k,1); x2 = pairs(k,2);
            plot(ax,[x1 x1 x2 x2],[y y+0.025*yr y+0.025*yr y],'k-','LineWidth',1);
            text(ax,mean([x1 x2]),y+0.04*yr,pTextV5(pAdj(k)), ...
                'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9);
        end
    end

    topNeeded = base + max(1,lev)*step + 0.10*yr;
    ylim(ax,[yl(1) max(yl(2),topNeeded)]);

    % Omnibus only once. Pairwise values are represented by brackets.
    text(ax,0.02,0.98,sprintf('%s P=%s',omniLabel,pNumberV5(pOmni)), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'FontSize',9);
end

function makeFig1V9_GlobalSuppressionF(T,figDir)
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    [mice,X] = pivotMouseState(S,'MatchedGlobalMedianDFF');
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 500 450]);
    ax = axes(f); hold(ax,'on');

    plotPairedBoxV5(ax,X,{'Wake','NREM','REM'},mice,cols);
    ylabel(ax,'Median bouton \DeltaF/F');
    title(ax,sprintf('FC: duration-matched global activity (N=%d)', ...
        sum(all(isfinite(X),2))));
    addThreeLevelStatsV5(ax,X,{'Wake','NREM','REM'});
    box(ax,'off');

    print(f,fullfile(figDir,'Fig1_v9_F_GlobalSuppression.png'),'-dpng','-r300');
    close(f);
end

function makeFig1V9_EscapeCompositeG(EscapeSummary,EscapeBoutonFC,figDir)
    S = EscapeSummary(strcmp(EscapeSummary.Session,'FC'),:);
    if isempty(S), return; end

    mice = unique(S.Mouse,'stable');
    nM = numel(mice);
    cols = lines(nM);

    fracEscape = nan(nM,1);
    medIdx = nan(nM,1);
    p90Idx = nan(nM,1);

    for i = 1:nM
        k = strcmp(S.Mouse,mice{i});
        fracEscape(i) = S.FractionSustainedEscape(find(k,1,'first'));
        medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
        p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
    end

    f = figure('Color','w','Position',[100 100 1450 450]);

    % G1 — each stacked bar is one mouse.
    ax1 = subplot(1,3,1); hold(ax1,'on');
    suppressed = 100*(1-fracEscape);
    escaped = 100*fracEscape;

    % Draw stacked bars manually for compatibility with older MATLAB
    % releases that do not support the Bar property 'bottom'.
    barWidth = 0.72;
    for i = 1:nM
        rectangle(ax1,'Position',[i-barWidth/2, 0, barWidth, suppressed(i)], ...
            'FaceColor',[0.88 0.88 0.88], ...
            'EdgeColor','none');
        rectangle(ax1,'Position',[i-barWidth/2, suppressed(i), barWidth, escaped(i)], ...
            'FaceColor',cols(i,:), ...
            'EdgeColor','none');
    end
    ylim(ax1,[0 100]); xlim(ax1,[0.4 nM+0.6]);
    set(ax1,'XTick',1:nM,'XTickLabel',mice);
    xtickangle(ax1,45);
    ylabel(ax1,'Boutons (%)');
    title(ax1,'FC REM: suppressed vs sustained escape');
    groupMedian = median(escaped,'omitnan');
    text(ax1,0.03,0.96,sprintf('median escape = %.1f%%',groupMedian), ...
        'Units','normalized','VerticalAlignment','top','FontSize',10);
    text(ax1,0.03,0.89, ...
        'escape = REM >= max(Wake,NREM) P95 for \geq3 frames', ...
        'Units','normalized','VerticalAlignment','top','FontSize',8.5);
    box(ax1,'off');

    % G2 — mouse-level distribution summary.
    ax2 = subplot(1,3,2); hold(ax2,'on');
    yline(ax2,0,'--','LineWidth',1);
    for i = 1:nM
        plot(ax2,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
            'LineWidth',1.5,'MarkerSize',7,'MarkerFaceColor','w');
    end
    boxplot(ax2,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','', ...
        'Widths',0.38,'Colors',[0.35 0.35 0.35]);
    ylabel(ax2,'REM P95 - max non-REM P95 (\DeltaF/F)');
    title(ax2,'Escape index: typical bouton vs upper tail');

    [pPair,tPair,dfPair] = pairedTtestV7(medIdx,p90Idx);
    text(ax2,0.03,0.97,sprintf('paired t(%d)=%.2f, P=%s', ...
        dfPair,tPair,pNumberV5(pPair)), ...
        'Units','normalized','VerticalAlignment','top','FontSize',9);
    box(ax2,'off');

    % G3 — bouton-level distribution; descriptive only.
    ax3 = subplot(1,3,3); hold(ax3,'on');
    xline(ax3,0,'--','LineWidth',1.2);

    for i = 1:nM
        k = strcmp(EscapeBoutonFC.Mouse,mice{i});
        x = EscapeBoutonFC.MedianMatchedEscapeIndex(k);
        x = sort(x(isfinite(x)));
        if isempty(x), continue; end
        y = (1:numel(x))'/numel(x);
        plot(ax3,x,y,'Color',cols(i,:),'LineWidth',1.5);
    end
    xlabel(ax3,'Bouton escape index (\DeltaF/F)');
    ylabel(ax3,'Cumulative fraction of boutons');
    title(ax3,'Bouton-level escape-index distributions');
    legend(ax3,mice,'Location','southeast','FontSize',8);
    text(ax3,0.03,0.97,'descriptive only', ...
        'Units','normalized','VerticalAlignment','top','FontSize',8.5);
    box(ax3,'off');

    print(f,fullfile(figDir,'Fig1_v9_G_EscapeFromSuppression.png'),'-dpng','-r300');
    close(f);
end

function escaped = sustainedAboveBoutonThresholdInSegments(DFF,segs,threshold,minFrames)
    nB = size(DFF,2);
    escaped = false(1,nB);

    if isempty(segs)
        return;
    end

    threshold = threshold(:)';

    for i = 1:size(segs,1)
        X = DFF(segs(i,1):segs(i,2),:);
        for b = 1:nB
            if escaped(b) || ~isfinite(threshold(b))
                continue;
            end
            mask = isfinite(X(:,b)) & X(:,b)>=threshold(b);
            [rs,re] = findBouts(mask);
            if ~isempty(rs) && any((re-rs+1)>=minFrames)
                escaped(b) = true;
            end
        end
    end
end

function makeREMEscapePopulationFigureV8(T,figDir)
    if isempty(T), return; end

    sessions = {'Hab','FC','Recall'};
    [mice,Xs] = pivotEscapeSessionsV8(T,'FractionSustainedEscape',sessions);
    [~,Xp] = pivotEscapeSessionsV8(T,'FractionP95Escape',sessions);
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 980 440]);

    ax1 = subplot(1,2,1); hold(ax1,'on');
    plotPairedBoxV5(ax1,100*Xs,sessions,mice,cols);
    ylabel(ax1,'REM boutons with sustained activity > non-REM P95 (%)');
    title(ax1,sprintf('Absolute sustained REM-escape population (max N=%d)',numel(mice)));
    addThreeLevelStatsV5(ax1,100*Xs,sessions);
    box(ax1,'off');

    ax2 = subplot(1,2,2); hold(ax2,'on');
    plotPairedBoxV5(ax2,100*Xp,sessions,mice,cols);
    ylabel(ax2,'Boutons with REM P95 \geq max(Wake,NREM) P95 (%)');
    title(ax2,'Upper-tail REM-escape population');
    addThreeLevelStatsV5(ax2,100*Xp,sessions);
    box(ax2,'off');

    print(f,fullfile(figDir,'Fig1_v8_REM_AbsoluteEscapePopulation.png'),'-dpng','-r300');
    close(f);
end

function makeFCEscapePopulationFigureV8(T,figDir)
    S = T(strcmp(T.Session,'FC'),:);
    if isempty(S), return; end

    mice = unique(S.Mouse,'stable');
    fracS = nan(numel(mice),1);
    fracP = nan(numel(mice),1);
    medIdx = nan(numel(mice),1);
    p90Idx = nan(numel(mice),1);

    for i = 1:numel(mice)
        k = strcmp(S.Mouse,mice{i});
        fracS(i) = S.FractionSustainedEscape(find(k,1,'first'));
        fracP(i) = S.FractionP95Escape(find(k,1,'first'));
        medIdx(i) = S.MedianP95EscapeIndex(find(k,1,'first'));
        p90Idx(i) = S.P90P95EscapeIndex(find(k,1,'first'));
    end

    cols = lines(numel(mice));
    f = figure('Color','w','Position',[100 100 1050 430]);

    ax1 = subplot(1,3,1); hold(ax1,'on');
    boxplot(ax1,100*fracS,'Labels',{'FC REM'},'Symbol','','Widths',0.35,'Colors',[0.35 0.35 0.35]);
    for i=1:numel(mice)
        plot(ax1,1,100*fracS(i),'o','Color',cols(i,:), ...
            'MarkerSize',7,'LineWidth',1.5,'MarkerFaceColor','w');
    end
    ylabel(ax1,'Sustained absolute REM-escape boutons (%)');
    title(ax1,'REM >= max(Wake,NREM) P95 for \geq3 frames');
    box(ax1,'off');

    ax2 = subplot(1,3,2); hold(ax2,'on');
    boxplot(ax2,100*fracP,'Labels',{'FC REM'},'Symbol','','Widths',0.35,'Colors',[0.35 0.35 0.35]);
    for i=1:numel(mice)
        plot(ax2,1,100*fracP(i),'o','Color',cols(i,:), ...
            'MarkerSize',7,'LineWidth',1.5,'MarkerFaceColor','w');
    end
    ylabel(ax2,'Upper-tail REM-escape boutons (%)');
    title(ax2,'REM P95 \geq max non-REM P95');
    box(ax2,'off');

    ax3 = subplot(1,3,3); hold(ax3,'on');
    yline(ax3,0,'--','LineWidth',1);
    for i=1:numel(mice)
        plot(ax3,[1 2],[medIdx(i) p90Idx(i)],'-o','Color',cols(i,:), ...
            'LineWidth',1.3,'MarkerSize',6,'MarkerFaceColor','w');
    end
    boxplot(ax3,[medIdx p90Idx],'Labels',{'Median','P90'},'Symbol','','Widths',0.35, ...
        'Colors',[0.35 0.35 0.35]);
    ylabel(ax3,'REM P95 - max non-REM P95 (\DeltaF/F)');
    title(ax3,'Bouton escape-index distribution');
    box(ax3,'off');

    print(f,fullfile(figDir,'Fig1_v8_FC_AbsoluteEscapePopulation.png'),'-dpng','-r300');
    close(f);
end

function [mice,X] = pivotEscapeSessionsV8(T,varName,sessions)
    mice = unique(T.Mouse,'stable');
    X = nan(numel(mice),numel(sessions));
    for i = 1:numel(mice)
        for j = 1:numel(sessions)
            k = strcmp(T.Mouse,mice{i}) & strcmp(T.Session,sessions{j});
            if any(k)
                X(i,j) = T.(varName)(find(k,1,'first'));
            end
        end
    end
end

function makeAllSessionStateMatchedFigureV7(T,figDir)
    sessions={'Hab','FC','Recall'};
    f=figure('Color','w','Position',[80 80 1050 1200]);
    for sidx=1:3
        S=T(strcmp(T.Session,sessions{sidx}),:);
        if isempty(S), continue; end
        [mice,Xg]=pivotMouseState(S,'MatchedGlobalMedianDFF');
        [~,Xe]=pivotMouseState(S,'MatchedFractionEver');
        cols=lines(numel(mice));

        ax1=subplot(3,2,(sidx-1)*2+1); hold(ax1,'on');
        plotPairedBoxV5(ax1,Xg,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax1,'Median bouton \DeltaF/F');
        title(ax1,sprintf('%s: duration-matched global activity (N=%d)',sessions{sidx},sum(all(isfinite(Xg),2))));
        addThreeLevelStatsV5(ax1,Xg,{'Wake','NREM','REM'}); box(ax1,'off');

        ax2=subplot(3,2,(sidx-1)*2+2); hold(ax2,'on');
        plotPairedBoxV5(ax2,100*Xe,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax2,'Boutons with \geq1 sustained event (%)');
        title(ax2,sprintf('%s: duration-matched sustained-event recruitment',sessions{sidx}));
        addThreeLevelStatsV5(ax2,100*Xe,{'Wake','NREM','REM'}); box(ax2,'off');
    end
    print(f,fullfile(figDir,'Fig1_v7_Global_and_Recruitment_Hab_FC_Recall.png'),'-dpng','-r300'); close(f);
end

function makeREMSessionMatchedFigureV7(T,figDir)
    if isempty(T), return; end
    [mice,X]=pivotGenericSession(T,'MatchedFractionEver',{'Hab','FC','Recall'});
    cols=lines(numel(mice));
    f=figure('Color','w','Position',[100 100 520 450]); ax=axes(f); hold(ax,'on');
    plotPairedBoxV5(ax,100*X,{'Hab','FC','Recall'},mice,cols);
    ylabel(ax,'REM boutons with \geq1 sustained event (%)');
    title(ax,sprintf('REM sustained-event recruitment (duration matched, N=%d)',sum(all(isfinite(X),2))));
    addThreeLevelStatsV5(ax,100*X,{'Hab','FC','Recall'}); box(ax,'off');
    print(f,fullfile(figDir,'Fig1_v7_REM_Recruitment_AcrossSessions.png'),'-dpng','-r300'); close(f);
end

function makeAllSessionFullStateConcentrationFigureV7(FullState,figDir)
    sessions={'Hab','FC','Recall'}; states={'Wake','NREM','REM'};
    f=figure('Color','w','Position',[80 80 520 1200]);
    for sidx=1:3
        S=FullState(strcmp(FullState.Session,sessions{sidx}),:); if isempty(S),continue;end
        mice=unique(S.Mouse,'stable'); X=nan(numel(mice),3);
        for i=1:numel(mice)
            for j=1:3
                k=strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
                if any(k), X(i,j)=S.FullStateBoutonsFor50pctEvents(find(k,1,'first')); end
            end
        end
        cols=lines(numel(mice)); ax=subplot(3,1,sidx); hold(ax,'on');
        plotPairedBoxV5(ax,100*X,states,mice,cols);
        ylabel(ax,'Boutons accounting for 50% of sustained events (%)');
        title(ax,sprintf('%s: full-state event concentration (N=%d)',sessions{sidx},sum(all(isfinite(X),2))));
        addThreeLevelStatsV5(ax,100*X,states); box(ax,'off');
    end
    print(f,fullfile(figDir,'Fig1_v7_EventConcentration_FULLSTATE_Hab_FC_Recall.png'),'-dpng','-r300'); close(f);
end

function makeAllSessionConcentrationSensitivityFigureV7(T,figDir)
    sessions={'Hab','FC','Recall'}; f=figure('Color','w','Position',[80 80 520 1200]);
    for sidx=1:3
        S=T(strcmp(T.Session,sessions{sidx}),:); if isempty(S),continue;end
        [mice,X]=pivotMouseState(S,'MatchedBoutonsFor50pctEvents'); cols=lines(numel(mice));
        ax=subplot(3,1,sidx); hold(ax,'on');
        plotPairedBoxV5(ax,100*X,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax,'Boutons accounting for 50% of sustained events (%)');
        title(ax,sprintf('%s: duration-matched concentration sensitivity (N=%d)',sessions{sidx},sum(all(isfinite(X),2))));
        addThreeLevelStatsV5(ax,100*X,{'Wake','NREM','REM'}); box(ax,'off');
    end
    print(f,fullfile(figDir,'Fig1_v7_EventConcentration_MATCHED_Sensitivity.png'),'-dpng','-r300'); close(f);
end

function makeAllSessionHighActivityFigureV7(T,figDir)
    sessions={'Hab','FC','Recall'};
    f=figure('Color','w','Position',[80 80 1100 1200]);
    for sidx=1:3
        S=T(strcmp(T.Session,sessions{sidx}),:); if isempty(S),continue;end
        [mice,Xtail]=pivotMouseState(S,'MatchedUpperTailP95DFF');
        [~,Xpeak]=pivotMouseState(S,'MatchedMedianMaxEventPeakDFF');
        cols=lines(numel(mice));

        ax1=subplot(3,2,(sidx-1)*2+1); hold(ax1,'on');
        plotPairedBoxV5(ax1,Xtail,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax1,'Upper-tail bouton activity (\DeltaF/F)');
        title(ax1,sprintf('%s: P90 of bouton P95 activity',sessions{sidx}));
        addThreeLevelStatsV5(ax1,Xtail,{'Wake','NREM','REM'}); box(ax1,'off');

        ax2=subplot(3,2,(sidx-1)*2+2); hold(ax2,'on');
        plotPairedBoxV5(ax2,Xpeak,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax2,'Median max sustained-event peak \DeltaF/F');
        title(ax2,sprintf('%s: absolute sustained-event amplitude',sessions{sidx}));
        addThreeLevelStatsV5(ax2,Xpeak,{'Wake','NREM','REM'}); box(ax2,'off');
    end
    print(f,fullfile(figDir,'Fig1_v7_DirectHighActivity_Hab_FC_Recall.png'),'-dpng','-r300'); close(f);
end

function makeFCBoutonP95RankFigureV7(BoutonMetrics,figDir)
    S=BoutonMetrics(strcmp(BoutonMetrics.Session,'FC'),:); if isempty(S),return;end
    states={'Wake','NREM','REM'}; mice=unique(S.Mouse,'stable');
    f=figure('Color','w','Position',[80 80 1200 720]);
    for i=1:numel(mice)
        ax=subplot(2,ceil(numel(mice)/2),i); hold(ax,'on');
        for j=1:3
            k=strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
            x=S.P95RawDFF(k); x=x(isfinite(x)); x=sort(x,'descend');
            if isempty(x),continue;end
            rankPct=100*((1:numel(x))-1)/max(1,numel(x)-1);
            plot(ax,rankPct,x,'LineWidth',1.5);
        end
        xlabel(ax,'Bouton rank (%)'); ylabel(ax,'Bouton P95 \DeltaF/F'); title(ax,mice{i});
        legend(ax,states,'Location','northeast'); box(ax,'off');
    end
    sgtitle('FC: ranked bouton high-activity distributions');
    print(f,fullfile(figDir,'Fig1_v7_FC_BoutonP95_RankDistributions.png'),'-dpng','-r300'); close(f);
end

function makeAllSessionStateMatchedFigureV5(T,figDir)
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 80 1050 1200]);

    for s = 1:3
        S = T(strcmp(T.Session,sessions{s}),:);
        if isempty(S), continue; end

        [mice,Xg] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        [~,Xe] = pivotMouseState(S,'MatchedFractionEver');
        cols = lines(numel(mice));

        ax1 = subplot(3,2,(s-1)*2+1); hold(ax1,'on');
        plotPairedBoxV5(ax1,Xg,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax1,'Median bouton \DeltaF/F');
        title(ax1,sprintf('%s: duration-matched global activity (N=%d)', ...
            sessions{s},sum(all(isfinite(Xg),2))));
        addThreeLevelStatsV5(ax1,Xg,{'Wake','NREM','REM'});
        box(ax1,'off');

        ax2 = subplot(3,2,(s-1)*2+2); hold(ax2,'on');
        plotPairedBoxV5(ax2,100*Xe,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax2,'Boutons with \geq1 sustained event (%)');
        title(ax2,sprintf('%s: duration-matched sustained-event recruitment',sessions{s}));
        addThreeLevelStatsV5(ax2,100*Xe,{'Wake','NREM','REM'});
        box(ax2,'off');
    end

    print(f,fullfile(figDir,'Fig1_v6_Global_and_Recruitment_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function makeREMSessionMatchedFigureV5(T,figDir)
    if isempty(T), return; end
    [mice,X] = pivotGenericSession(T,'MatchedFractionEver',{'Hab','FC','Recall'});
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 520 450]);
    ax = axes(f); hold(ax,'on');
    plotPairedBoxV5(ax,100*X,{'Hab','FC','Recall'},mice,cols);
    ylabel(ax,'REM boutons with \geq1 sustained event (%)');
    title(ax,sprintf('REM sustained-event recruitment (duration matched, N=%d)', ...
        sum(all(isfinite(X),2))));
    addThreeLevelStatsV5(ax,100*X,{'Hab','FC','Recall'});
    box(ax,'off');

    print(f,fullfile(figDir,'Fig1_v6_REM_Recruitment_AcrossSessions.png'),'-dpng','-r300');
    close(f);
end

function makeAllSessionFullStateConcentrationFigureV5(FullState,figDir)
    sessions = {'Hab','FC','Recall'};
    states = {'Wake','NREM','REM'};
    f = figure('Color','w','Position',[80 80 520 1200]);

    for s = 1:3
        S = FullState(strcmp(FullState.Session,sessions{s}),:);
        if isempty(S), continue; end

        mice = unique(S.Mouse,'stable');
        X = nan(numel(mice),3);

        % Reconstruct the full-state concentration metric from Bouton-level
        % event counts summarized in FullState via the companion full-state
        % concentration table generated below.
        for i = 1:numel(mice)
            for j = 1:3
                k = strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
                if any(k)
                    X(i,j) = S.FullStateBoutonsFor50pctEvents(find(k,1,'first'));
                end
            end
        end

        cols = lines(numel(mice));
        ax = subplot(3,1,s); hold(ax,'on');
        plotPairedBoxV5(ax,100*X,states,mice,cols);
        ylabel(ax,'Boutons accounting for 50% of sustained events (%)');
        title(ax,sprintf('%s: full-state event concentration (N=%d)', ...
            sessions{s},sum(all(isfinite(X),2))));
        addThreeLevelStatsV5(ax,100*X,states);
        box(ax,'off');
    end

    print(f,fullfile(figDir,'Fig1_v6_EventConcentration_FULLSTATE_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function makeAllSessionConcentrationSensitivityFigureV5(T,figDir)
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 80 520 1200]);

    for s = 1:3
        S = T(strcmp(T.Session,sessions{s}),:);
        if isempty(S), continue; end

        [mice,X] = pivotMouseState(S,'MatchedBoutonsFor50pctEvents');
        cols = lines(numel(mice));

        ax = subplot(3,1,s); hold(ax,'on');
        plotPairedBoxV5(ax,100*X,{'Wake','NREM','REM'},mice,cols);
        ylabel(ax,'Boutons accounting for 50% of sustained events (%)');
        title(ax,sprintf('%s: duration-matched concentration sensitivity (N=%d)', ...
            sessions{s},sum(all(isfinite(X),2))));
        addThreeLevelStatsV5(ax,100*X,{'Wake','NREM','REM'});
        box(ax,'off');
    end

    print(f,fullfile(figDir,'Fig1_v6_EventConcentration_MATCHED_Sensitivity.png'),'-dpng','-r300');
    close(f);
end

function plotPairedBoxV5(ax,X,labels,mice,cols)
    ok = all(isfinite(X),2);
    Xp = X(ok,:);
    colsp = cols(ok,:);

    if isempty(Xp), return; end

    axes(ax); %#ok<LAXES>
    boxplot(Xp,'Labels',labels,'Symbol','','Widths',0.42,'Colors',[0.35 0.35 0.35]);
    hold(ax,'on');
    for i = 1:size(Xp,1)
        plot(ax,1:size(Xp,2),Xp(i,:),'-o','Color',colsp(i,:), ...
            'LineWidth',1.35,'MarkerSize',5.5,'MarkerFaceColor','w');
    end
end

function addThreeLevelStatsV5(ax,X,labels)
    ok = all(isfinite(X),2);
    X = X(ok,:);
    if size(X,1)<2, return; end

    [pOmni,omniLabel] = repeatedMeasuresOmnibusV5(X);

    pairs = [1 2;1 3;2 3];
    pRaw = nan(3,1);
    for k = 1:3
        [pRaw(k),~,~] = pairedTtestV7(X(:,pairs(k,1)),X(:,pairs(k,2)));
    end
    pAdj = holmSidakAdjust(pRaw);

    yl = ylim(ax);
    yr = yl(2)-yl(1);
    if ~isfinite(yr) || yr<=0, yr=1; end
    dataMax = max(X(:));
    if ~isfinite(dataMax), dataMax=yl(2); end

    base = dataMax + 0.08*yr;
    step = 0.10*yr;
    lev = 0;

    % Show only Holm-corrected significant pairwise comparisons.
    for k = 1:3
        if isfinite(pAdj(k)) && pAdj(k)<0.05
            lev = lev+1;
            y = base + (lev-1)*step;
            x1 = pairs(k,1); x2 = pairs(k,2);
            plot(ax,[x1 x1 x2 x2],[y y+0.025*yr y+0.025*yr y],'k-','LineWidth',1);
            text(ax,mean([x1 x2]),y+0.035*yr,pTextV5(pAdj(k)), ...
                'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9);
        end
    end

    topNeeded = base + max(1,lev)*step + 0.08*yr;
    ylim(ax,[yl(1) max(yl(2),topNeeded)]);
    text(ax,0.02,0.98,sprintf('%s P=%s',omniLabel,pNumberV5(pOmni)), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'FontSize',8.5);

    % Always display all three Holm-Sidak-adjusted planned pairwise P values.
    pairTxt = sprintf('Holm-Sidak: %s-%s %s; %s-%s %s; %s-%s %s', ...
        labels{1},labels{2},pTextV5(pAdj(1)), ...
        labels{1},labels{3},pTextV5(pAdj(2)), ...
        labels{2},labels{3},pTextV5(pAdj(3)));
    text(ax,0.02,0.925,pairTxt, ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'FontSize',7.3,'Interpreter','none');
end

function [p,label,F,df1GG,df2GG,epsilonGG] = repeatedMeasuresOmnibusV5(X)
    % V7: one-way repeated-measures ANOVA implemented directly in base MATLAB.
    % This removes the fitrm/ranova dependency that caused V6 to fail.
    % Greenhouse-Geisser correction is applied to the degrees of freedom.
    X = X(all(isfinite(X),2),:);
    [n,k] = size(X);
    if n < 2 || k < 2
        p = NaN; label = 'RM-ANOVA (GG)'; F=NaN; df1GG=NaN; df2GG=NaN; epsilonGG=NaN;
        return;
    end

    grand = mean(X(:));
    condMeans = mean(X,1);
    subjMeans = mean(X,2);

    SScond = n * sum((condMeans-grand).^2);
    SSsubj = k * sum((subjMeans-grand).^2);
    SStotal = sum((X(:)-grand).^2);
    SSerr = SStotal - SScond - SSsubj;

    df1 = k-1;
    df2 = (n-1)*(k-1);
    MScond = SScond/df1;
    MSerr = SSerr/df2;
    F = MScond/MSerr;

    % Greenhouse-Geisser epsilon from the within-subject covariance matrix.
    S = cov(X,0);
    C = eye(k) - ones(k)/k;
    CSC = C*S*C;
    den = (k-1)*trace(CSC*CSC);
    if den<=0 || ~isfinite(den)
        epsilonGG = 1;
    else
        epsilonGG = (trace(CSC)^2)/den;
        epsilonGG = min(1,max(1/(k-1),epsilonGG));
    end

    df1GG = epsilonGG*df1;
    df2GG = epsilonGG*df2;
    p = fUpperTailV7(F,df1GG,df2GG);
    label = 'RM-ANOVA (GG)';
end

function [p,tstat,df] = pairedTtestV7(a,b)
    d = b(:)-a(:);
    d = d(isfinite(d));
    n = numel(d);
    df = n-1;
    if n<2
        p=NaN; tstat=NaN; return;
    end
    sd = std(d,0);
    if sd==0
        if mean(d)==0
            tstat=0; p=1;
        else
            tstat=sign(mean(d))*Inf; p=0;
        end
        return;
    end
    tstat = mean(d)/(sd/sqrt(n));
    p = tTwoSidedPV7(tstat,df);
end

function p = fUpperTailV7(F,df1,df2)
    if ~isfinite(F) || F<0 || df1<=0 || df2<=0
        p=NaN; return;
    end
    if isinf(F), p=0; return; end
    z = df2/(df2 + df1*F);
    p = betainc(z,df2/2,df1/2);
end

function p = tTwoSidedPV7(t,df)
    if ~isfinite(t)
        if isinf(t), p=0; else, p=NaN; end
        return;
    end
    if df<=0, p=NaN; return; end
    x = df/(df+t^2);
    p = betainc(x,df/2,0.5);
end

function s = pTextV5(p)
    if p < 0.0001
        s = 'P<0.0001';
    elseif p < 0.001
        s = sprintf('P=%.4f',p);
    else
        s = sprintf('P=%.3f',p);
    end
end

function s = pNumberV5(p)
    if ~isfinite(p)
        s = 'NA';
    elseif p < 0.0001
        s = '<0.0001';
    elseif p < 0.001
        s = sprintf('%.4f',p);
    else
        s = sprintf('%.3f',p);
    end
end

function makeAllSessionStateMatchedFigureV4(T,figDir)
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 80 1050 1200]);

    for s = 1:3
        S = T(strcmp(T.Session,sessions{s}),:);
        if isempty(S), continue; end

        [mice,Xg] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        [~,Xe] = pivotMouseState(S,'MatchedFractionEver');
        cols = lines(numel(mice));

        ax1 = subplot(3,2,(s-1)*2+1); hold(ax1,'on');
        plotPairedBoxV4(ax1,Xg,{'Wake','NREM','REM'},mice,cols,1);
        ylabel(ax1,'Median bouton \DeltaF/F');
        title(ax1,sprintf('%s: duration-matched global activity (N=%d)',sessions{s},sum(all(isfinite(Xg),2))));
        addThreeLevelStatsV4(ax1,Xg,{'Wake','NREM','REM'});
        box(ax1,'off');

        ax2 = subplot(3,2,(s-1)*2+2); hold(ax2,'on');
        plotPairedBoxV4(ax2,100*Xe,{'Wake','NREM','REM'},mice,cols,1);
        ylabel(ax2,'Boutons with \geq1 sustained event (%)');
        title(ax2,sprintf('%s: duration-matched sustained-event recruitment',sessions{s}));
        addThreeLevelStatsV4(ax2,100*Xe,{'Wake','NREM','REM'});
        box(ax2,'off');
    end

    print(f,fullfile(figDir,'Fig1_v4_Global_and_Recruitment_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function makeREMSessionMatchedFigureV4(T,figDir)
    if isempty(T), return; end
    [mice,X] = pivotGenericSession(T,'MatchedFractionEver',{'Hab','FC','Recall'});
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 520 450]);
    ax = axes(f); hold(ax,'on');
    plotPairedBoxV4(ax,100*X,{'Hab','FC','Recall'},mice,cols,1);
    ylabel(ax,'REM boutons with \geq1 sustained event (%)');
    title(ax,sprintf('REM sustained-event recruitment (duration matched, N=%d)',sum(all(isfinite(X),2))));
    addThreeLevelStatsV4(ax,100*X,{'Hab','FC','Recall'});
    box(ax,'off');

    print(f,fullfile(figDir,'Fig1_v4_REM_Recruitment_AcrossSessions.png'),'-dpng','-r300');
    close(f);
end

function makeAllSessionConcentrationFigureV4(T,figDir)
    sessions = {'Hab','FC','Recall'};
    f = figure('Color','w','Position',[80 80 520 1200]);

    for s = 1:3
        S = T(strcmp(T.Session,sessions{s}),:);
        if isempty(S), continue; end
        [mice,X] = pivotMouseState(S,'MatchedBoutonsFor50pctEvents');
        cols = lines(numel(mice));

        ax = subplot(3,1,s); hold(ax,'on');
        plotPairedBoxV4(ax,100*X,{'Wake','NREM','REM'},mice,cols,1);
        ylabel(ax,'Boutons accounting for 50% of sustained events (%)');
        title(ax,sprintf('%s: duration-matched event concentration (N=%d)',sessions{s},sum(all(isfinite(X),2))));
        addThreeLevelStatsV4(ax,100*X,{'Wake','NREM','REM'});
        box(ax,'off');
    end

    print(f,fullfile(figDir,'Fig1_v4_EventConcentration_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function plotPairedBoxV4(ax,X,labels,mice,cols,scaleFactor)
    if nargin<6, scaleFactor=1; end %#ok<NASGU>
    ok = all(isfinite(X),2);
    Xp = X(ok,:);
    micep = mice(ok);
    colsp = cols(ok,:);

    if isempty(Xp), return; end

    axes(ax); %#ok<LAXES>
    boxplot(Xp,'Labels',labels,'Symbol','','Widths',0.42,'Colors',[0.35 0.35 0.35]);
    hold(ax,'on');
    for i = 1:size(Xp,1)
        plot(ax,1:size(Xp,2),Xp(i,:),'-o','Color',colsp(i,:), ...
            'LineWidth',1.35,'MarkerSize',5.5,'MarkerFaceColor','w');
    end
end

function addThreeLevelStatsV4(ax,X,labels)
    ok = all(isfinite(X),2);
    X = X(ok,:);
    if size(X,1)<2, return; end

    [pOmni,omniLabel] = repeatedMeasuresOmnibusV4(X);

    pairs = [1 2;1 3;2 3];
    pRaw = nan(3,1);
    for k = 1:3
        [~,pRaw(k)] = ttest(X(:,pairs(k,1)),X(:,pairs(k,2)));
    end
    pAdj = holmSidakAdjust(pRaw);

    yl = ylim(ax);
    yr = yl(2)-yl(1);
    if ~isfinite(yr) || yr<=0, yr=1; end
    dataMax = max(X(:));
    if ~isfinite(dataMax), dataMax=yl(2); end
    base = dataMax + 0.08*yr;
    step = 0.10*yr;

    % Only annotate Holm-corrected pairwise tests that reach P<0.05.
    lev = 0;
    for k = 1:3
        if isfinite(pAdj(k)) && pAdj(k)<0.05
            lev = lev+1;
            y = base + (lev-1)*step;
            x1 = pairs(k,1); x2 = pairs(k,2);
            plot(ax,[x1 x1 x2 x2],[y y+0.025*yr y+0.025*yr y],'k-','LineWidth',1);
            text(ax,mean([x1 x2]),y+0.035*yr,pTextV4(pAdj(k)), ...
                'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9);
        end
    end

    topNeeded = base + max(1,lev)*step + 0.08*yr;
    ylim(ax,[yl(1) max(yl(2),topNeeded)]);
    text(ax,0.02,0.98,sprintf('%s P=%s',omniLabel,pNumberV4(pOmni)), ...
        'Units','normalized','HorizontalAlignment','left','VerticalAlignment','top', ...
        'FontSize',8.5);
end

function [p,label] = repeatedMeasuresOmnibusV4(X)
    p = NaN;
    label = 'RM-ANOVA';
    if exist('fitrm','file')==2 && exist('ranova','file')==2
        try
            n = size(X,1);
            tbl = array2table(X,'VariableNames',{'L1','L2','L3'});
            tbl.Mouse = categorical((1:n)');
            within = table(categorical((1:3)'),'VariableNames',{'Condition'});
            rm = fitrm(tbl,'L1-L3 ~ 1','WithinDesign',within);
            rt = ranova(rm,'WithinModel','Condition');
            rn = rt.Properties.RowNames;
            ii = find(strcmp(rn,'(Intercept):Condition'),1);
            if isempty(ii)
                ii = find(contains(rn,'Condition') & ~contains(rn,'Error'),1);
            end
            if ~isempty(ii)
                if ismember('pValueGG',rt.Properties.VariableNames) && isfinite(rt.pValueGG(ii))
                    p = rt.pValueGG(ii);
                    label = 'RM-ANOVA(GG)';
                else
                    p = rt.pValue(ii);
                end
                return;
            end
        catch
            % Fall through to Friedman if RM-ANOVA cannot be evaluated.
        end
    end

    if exist('friedman','file')==2
        p = friedman(X,1,'off');
        label = 'Friedman';
    else
        label = 'Omnibus';
    end
end

function s = pTextV4(p)
    if p < 0.0001
        s = 'P<0.0001';
    elseif p < 0.001
        s = sprintf('P=%.4f',p);
    else
        s = sprintf('P=%.3f',p);
    end
end

function s = pNumberV4(p)
    if ~isfinite(p)
        s = 'NA';
    elseif p < 0.0001
        s = '<0.0001';
    elseif p < 0.001
        s = sprintf('%.4f',p);
    else
        s = sprintf('%.3f',p);
    end
end

function writeThreeStateStatsV4(fid,T,session,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    S = T(strcmp(T.Session,session),:);
    [mice,X] = pivotMouseState(S,varName);
    ok = all(isfinite(X),2);
    X = X(ok,:); mice = mice(ok);

    fprintf(fid,'Complete mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Wake=%.8g, NREM=%.8g, REM=%.8g\n',mice{i},X(i,1),X(i,2),X(i,3));
    end

    [pOmni,omniLabel] = repeatedMeasuresOmnibusV4(X);
    fprintf(fid,'%s omnibus P = %.8g\n',omniLabel,pOmni);

    pairs = [1 2;1 3;2 3];
    names = {'Wake vs NREM','Wake vs REM','NREM vs REM'};
    pRaw = nan(3,1);
    for k = 1:3
        a = X(:,pairs(k,1)); b = X(:,pairs(k,2));
        [~,pRaw(k),~,st] = ttest(a,b);
        dz = cohensDzPaired(a,b);
        fprintf(fid,'Paired t-test %s: t(%d)=%.6g, P=%.8g, Cohen dz=%.6g\n', ...
            names{k},st.df,st.tstat,pRaw(k),dz);
    end
    pAdj = holmSidakAdjust(pRaw);
    for k = 1:3
        fprintf(fid,'Holm-adjusted %s: P_adj=%.8g\n',names{k},pAdj(k));
    end
end

function writeThreeSessionMatchedStatsV4(fid,T,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    [mice,X] = pivotGenericSession(T,varName,{'Hab','FC','Recall'});
    ok = all(isfinite(X),2);
    X = X(ok,:); mice = mice(ok);

    fprintf(fid,'Complete-case mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Hab=%.8g, FC=%.8g, Recall=%.8g\n',mice{i},X(i,1),X(i,2),X(i,3));
    end

    [pOmni,omniLabel] = repeatedMeasuresOmnibusV4(X);
    fprintf(fid,'%s omnibus P = %.8g\n',omniLabel,pOmni);

    pairs = [1 2;1 3;2 3];
    names = {'Hab vs FC','Hab vs Recall','FC vs Recall'};
    pRaw = nan(3,1);
    for k = 1:3
        a = X(:,pairs(k,1)); b = X(:,pairs(k,2));
        [~,pRaw(k),~,st] = ttest(a,b);
        dz = cohensDzPaired(a,b);
        fprintf(fid,'Paired t-test %s: t(%d)=%.6g, P=%.8g, Cohen dz=%.6g\n', ...
            names{k},st.df,st.tstat,pRaw(k),dz);
    end
    pAdj = holmSidakAdjust(pRaw);
    for k = 1:3
        fprintf(fid,'Holm-adjusted %s: P_adj=%.8g\n',names{k},pAdj(k));
    end
end

function makeAllSessionStateMatchedFigure(T,figDir)
    sessions = {'Hab','FC','Recall'};

    f = figure('Color','w','Position',[80 80 1000 1200]);

    for s = 1:3
        S = T(strcmp(T.Session,sessions{s}),:);
        if isempty(S), continue; end

        [mice,Xg] = pivotMouseState(S,'MatchedGlobalMedianDFF');
        [~,Xe] = pivotMouseState(S,'MatchedFractionEver');
        cols = lines(numel(mice));

        subplot(3,2,(s-1)*2+1); hold on;
        boxplot(Xg,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.42, ...
            'Colors',[0.35 0.35 0.35]);
        for i = 1:size(Xg,1)
            plot(1:3,Xg(i,:),'-o','Color',cols(i,:), ...
                'LineWidth',1.35,'MarkerSize',5.5,'MarkerFaceColor','w');
        end
        ylabel('Median bouton \DeltaF/F');
        title(sprintf('%s: duration-matched global activity (N=%d)',sessions{s},numel(mice)));
        box off;

        subplot(3,2,(s-1)*2+2); hold on;
        boxplot(100*Xe,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.42, ...
            'Colors',[0.35 0.35 0.35]);
        for i = 1:size(Xe,1)
            plot(1:3,100*Xe(i,:),'-o','Color',cols(i,:), ...
                'LineWidth',1.35,'MarkerSize',5.5,'MarkerFaceColor','w');
        end
        ylabel('Boutons with \geq1 sustained event (%)');
        title(sprintf('%s: duration-matched sustained-event recruitment',sessions{s}));
        box off;
    end

    print(f,fullfile(figDir,'Fig1_Main_StateMatched_Hab_FC_Recall.png'),'-dpng','-r300');
    close(f);
end

function makeREMSessionMatchedFigure(T,figDir)
    if isempty(T), return; end
    [mice,X] = pivotGenericSession(T,'MatchedFractionEver',{'Hab','FC','Recall'});
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 480 420]); hold on;
    boxplot(100*X,'Labels',{'Hab','FC','Recall'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X,1)
        plot(1:3,100*X(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('REM boutons with \geq1 sustained event (%)');
    title(sprintf('REM sustained-event recruitment (duration matched, N=%d)',numel(mice)));
    box off;
    print(f,fullfile(figDir,'Fig1_Main_REM_Recruitment_AcrossSessions.png'),'-dpng','-r300');
    close(f);
end

function makeREMSessionConcentrationFigure(T,figDir)
    if isempty(T), return; end

    [mice,X50] = pivotGenericSession(T,'BoutonsFor50pctEvents',{'Hab','FC','Recall'});
    [~,X2] = pivotGenericSession(T,'FractionTwoPlusEvents',{'Hab','FC','Recall'});
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 920 420]);

    subplot(1,2,1); hold on;
    boxplot(100*X50,'Labels',{'Hab','FC','Recall'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X50,1)
        plot(1:3,100*X50(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('Boutons accounting for 50% of sustained events (%)');
    title(sprintf('REM event concentration (duration matched, N=%d)',numel(mice)));
    box off;

    subplot(1,2,2); hold on;
    boxplot(100*X2,'Labels',{'Hab','FC','Recall'},'Symbol','','Widths',0.45, ...
        'Colors',[0.35 0.35 0.35]);
    for i = 1:size(X2,1)
        plot(1:3,100*X2(i,:),'-o','Color',cols(i,:), ...
            'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
    end
    ylabel('REM boutons with \geq2 sustained events (%)');
    title('REM recurrent sustained-event recruitment');
    box off;

    print(f,fullfile(figDir,'Fig1_Main_REM_Concentration_And_Recurrent.png'),'-dpng','-r300');
    close(f);
end

function makeREMHabFCAllMiceFigure(T,figDir)
    if isempty(T), return; end
    [mice,Xe] = pivotGenericSession(T,'MatchedFractionEver',{'Hab','FC'});
    [~,X50] = pivotGenericSession(T,'BoutonsFor50pctEvents',{'Hab','FC'});
    [~,X2] = pivotGenericSession(T,'FractionTwoPlusEvents',{'Hab','FC'});
    cols = lines(numel(mice));

    f = figure('Color','w','Position',[100 100 1250 390]);

    vals = {Xe,X50,X2};
    ylabs = {'REM boutons with \geq1 sustained event (%)', ...
        'Boutons accounting for 50% of sustained events (%)', ...
        'REM boutons with \geq2 sustained events (%)'};
    titles = {'REM recruitment: Hab vs FC', ...
        'REM event concentration: Hab vs FC', ...
        'REM recurrent events: Hab vs FC'};

    for p = 1:3
        subplot(1,3,p); hold on;
        X = 100*vals{p};
        boxplot(X,'Labels',{'Hab','FC'},'Symbol','','Widths',0.45, ...
            'Colors',[0.35 0.35 0.35]);
        for i = 1:size(X,1)
            plot(1:2,X(i,:),'-o','Color',cols(i,:), ...
                'LineWidth',1.4,'MarkerSize',6,'MarkerFaceColor','w');
        end
        ylabel(ylabs{p});
        title(sprintf('%s (N=%d)',titles{p},numel(mice)));
        box off;
    end

    print(f,fullfile(figDir,'Fig1_QC_REM_HabFC_All6Mice.png'),'-dpng','-r300');
    close(f);
end

function [mice,X] = pivotGenericSession(T,varName,sessions)
    mice = unique(T.Mouse,'stable');
    X = nan(numel(mice),numel(sessions));

    for i = 1:numel(mice)
        for j = 1:numel(sessions)
            k = strcmp(T.Mouse,mice{i}) & strcmp(T.Session,sessions{j});
            if any(k)
                X(i,j) = T.(varName)(find(k,1,'first'));
            end
        end
    end
end

function writeThreeStateStatsV3(fid,T,session,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    S = T(strcmp(T.Session,session),:);
    [mice,X] = pivotMouseState(S,varName);
    ok = all(isfinite(X),2);
    X = X(ok,:); mice = mice(ok);

    fprintf(fid,'Complete mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Wake=%.8g, NREM=%.8g, REM=%.8g\n',mice{i},X(i,1),X(i,2),X(i,3));
    end

    if exist('friedman','file')==2
        p = friedman(X,1,'off');
        fprintf(fid,'Friedman repeated-measures omnibus P = %.8g\n',p);
    end

    pairs = [1 2;1 3;2 3];
    names = {'Wake vs NREM','Wake vs REM','NREM vs REM'};
    pRaw = nan(3,1);

    for k = 1:3
        a = X(:,pairs(k,1)); b = X(:,pairs(k,2));
        if exist('ttest','file')==2
            [~,pRaw(k),~,st] = ttest(a,b);
            dz = cohensDzPaired(a,b);
            fprintf(fid,'Paired t-test %s: t(%d)=%.6g, P=%.8g, Cohen dz=%.6g\n', ...
                names{k},st.df,st.tstat,pRaw(k),dz);
        end
    end

    if all(isfinite(pRaw))
        pAdj = holmSidakAdjust(pRaw);
        for k = 1:3
            fprintf(fid,'Holm-adjusted %s: P_adj=%.8g\n',names{k},pAdj(k));
        end
    end
end

function writeThreeSessionMatchedStats(fid,T,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    [mice,X] = pivotGenericSession(T,varName,{'Hab','FC','Recall'});
    ok = all(isfinite(X),2);
    X = X(ok,:); mice = mice(ok);

    fprintf(fid,'Complete-case mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Hab=%.8g, FC=%.8g, Recall=%.8g\n',mice{i},X(i,1),X(i,2),X(i,3));
    end

    if exist('friedman','file')==2
        p = friedman(X,1,'off');
        fprintf(fid,'Friedman repeated-measures omnibus P = %.8g\n',p);
    end

    pairs = [1 2;1 3;2 3];
    names = {'Hab vs FC','Hab vs Recall','FC vs Recall'};
    pRaw = nan(3,1);
    for k = 1:3
        a = X(:,pairs(k,1)); b = X(:,pairs(k,2));
        if exist('ttest','file')==2
            [~,pRaw(k),~,st] = ttest(a,b);
            dz = cohensDzPaired(a,b);
            fprintf(fid,'Paired t-test %s: t(%d)=%.6g, P=%.8g, Cohen dz=%.6g\n', ...
                names{k},st.df,st.tstat,pRaw(k),dz);
        end
    end
    if all(isfinite(pRaw))
        pAdj = holmSidakAdjust(pRaw);
        for k = 1:3
            fprintf(fid,'Holm-adjusted %s: P_adj=%.8g\n',names{k},pAdj(k));
        end
    end
end

function writeTwoSessionMatchedStats(fid,T,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    [mice,X] = pivotGenericSession(T,varName,{'Hab','FC'});
    ok = all(isfinite(X),2);
    X = X(ok,:); mice = mice(ok);

    fprintf(fid,'Paired mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Hab=%.8g, FC=%.8g, change=%.8g\n', ...
            mice{i},X(i,1),X(i,2),X(i,2)-X(i,1));
    end

    if exist('ttest','file')==2
        [~,p,~,st] = ttest(X(:,1),X(:,2));
        dz = cohensDzPaired(X(:,1),X(:,2));
        fprintf(fid,'Paired two-tailed t-test: t(%d)=%.6g, P=%.8g, Cohen dz=%.6g\n', ...
            st.df,st.tstat,p,dz);
    end
end

function dz = cohensDzPaired(a,b)
    d = b(:)-a(:);
    d = d(isfinite(d));
    if numel(d)<2 || std(d,0)==0
        dz = NaN;
    else
        dz = mean(d)/std(d,0);
    end
end

function [mice,X] = pivotMouseState(S,varName)
    states = {'Wake','NREM','REM'};
    mice = unique(S.Mouse,'stable');
    X = nan(numel(mice),3);

    for i = 1:numel(mice)
        for j = 1:3
            k = strcmp(S.Mouse,mice{i}) & strcmp(S.State,states{j});
            if any(k)
                X(i,j) = S.(varName)(find(k,1,'first'));
            end
        end
    end
end

function [mice,X] = pivotMouseSession(S,varName)
    sess = {'Hab','FC','Recall'};
    mice = unique(S.Mouse,'stable');
    X = nan(numel(mice),3);

    for i = 1:numel(mice)
        for j = 1:3
            k = strcmp(S.Mouse,mice{i}) & strcmp(S.Session,sess{j});
            if any(k)
                X(i,j) = S.(varName)(find(k,1,'first'));
            end
        end
    end
end

function writeThreeStateStats(fid,T,session,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    S = T(strcmp(T.Session,session),:);
    [mice,X] = pivotMouseState(S,varName);
    ok = all(isfinite(X),2);
    X = X(ok,:);
    mice = mice(ok);

    fprintf(fid,'Complete mice N = %d\n',size(X,1));
    if size(X,1)<2
        fprintf(fid,'Insufficient N.\n');
        return;
    end

    for i = 1:numel(mice)
        fprintf(fid,'%s: Wake=%g, NREM=%g, REM=%g\n',mice{i},X(i,1),X(i,2),X(i,3));
    end

    if exist('friedman','file')==2
        p = friedman(X,1,'off');
        fprintf(fid,'Friedman repeated-measures omnibus P = %.8g\n',p);
    else
        fprintf(fid,'Friedman unavailable (Statistics Toolbox not found).\n');
    end

    pairs = [1 2; 1 3; 2 3];
    names = {'Wake vs NREM','Wake vs REM','NREM vs REM'};
    pRaw = nan(3,1);

    for k = 1:3
        a = X(:,pairs(k,1));
        b = X(:,pairs(k,2));
        if exist('ttest','file')==2
            [~,pRaw(k)] = ttest(a,b);
            fprintf(fid,'Paired t-test %s: P = %.8g\n',names{k},pRaw(k));
        end
    end

    if all(isfinite(pRaw))
        pHolm = holmAdjust(pRaw);
        for k = 1:3
            fprintf(fid,'Holm-adjusted paired t-test %s: P_adj = %.8g\n',names{k},pHolm(k));
        end
    end
end

function writePairedSessionStats(fid,T,state,sessA,sessB,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    S = T(strcmp(T.State,state),:);
    mice = unique(S.Mouse,'stable');

    A = nan(numel(mice),1);
    B = nan(numel(mice),1);

    for i = 1:numel(mice)
        kA = strcmp(S.Mouse,mice{i}) & strcmp(S.Session,sessA);
        kB = strcmp(S.Mouse,mice{i}) & strcmp(S.Session,sessB);
        if any(kA), A(i)=S.(varName)(find(kA,1,'first')); end
        if any(kB), B(i)=S.(varName)(find(kB,1,'first')); end
    end

    ok = isfinite(A) & isfinite(B);
    A=A(ok); B=B(ok); mice=mice(ok);

    fprintf(fid,'Paired mice N = %d\n',numel(A));
    for i = 1:numel(A)
        fprintf(fid,'%s: %s=%g, %s=%g, change=%g\n', ...
            mice{i},sessA,A(i),sessB,B(i),B(i)-A(i));
    end

    if numel(A)>=2 && exist('ttest','file')==2
        [~,p] = ttest(A,B);
        fprintf(fid,'Paired two-tailed t-test P = %.8g\n',p);
    end
end

function writeThreeSessionStats(fid,T,state,varName,label)
    fprintf(fid,'\n%s\n',label);
    fprintf(fid,'%s\n',repmat('-',1,numel(label)));

    S = T(strcmp(T.State,state),:);
    [mice,X] = pivotMouseSession(S,varName);
    ok = all(isfinite(X),2);
    X=X(ok,:); mice=mice(ok);

    fprintf(fid,'Complete-case mice N = %d\n',size(X,1));
    for i = 1:size(X,1)
        fprintf(fid,'%s: Hab=%g, FC=%g, Recall=%g\n', ...
            mice{i},X(i,1),X(i,2),X(i,3));
    end

    if size(X,1)>=2 && exist('friedman','file')==2
        p = friedman(X,1,'off');
        fprintf(fid,'Friedman repeated-measures omnibus P = %.8g\n',p);
    end
end

function pAdj = holmAdjust(p)
    p = p(:);
    m = numel(p);
    [ps,idx] = sort(p);
    adjSorted = nan(m,1);

    for i = 1:m
        adjSorted(i) = min(1,(m-i+1)*ps(i));
    end
    % Enforce monotonicity.
    for i = 2:m
        adjSorted(i) = max(adjSorted(i),adjSorted(i-1));
    end

    pAdj = nan(m,1);
    pAdj(idx)=adjSorted;
end

function pAdj = holmSidakAdjust(p)
    % Holm-Sidak step-down family-wise error correction.
    p = p(:);
    m = numel(p);
    [ps,idx] = sort(p);
    adjSorted = nan(m,1);
    for i = 1:m
        adjSorted(i) = 1 - (1-ps(i))^(m-i+1);
    end
    % Step-down adjusted P values must be monotonic.
    for i = 2:m
        adjSorted(i) = max(adjSorted(i),adjSorted(i-1));
    end
    adjSorted = min(1,adjSorted);
    pAdj = nan(m,1);
    pAdj(idx) = adjSorted;
end

function writeParameters(fileName,fps,z,minFrames,nReps,seed,pctl,topFrac)
    fid=fopen(fileName,'w');
    fprintf(fid,'Fig1 main analysis parameters\n');
    fprintf(fid,'=============================\n');
    fprintf(fid,'fps = %g\n',fps);
    fprintf(fid,'state codes: Wake=1, NREM=2, REM=4\n');
    fprintf(fid,'sustained high-activity event threshold z >= %g\n',z);
    fprintf(fid,'sustained high-activity event minimum consecutive frames = %d\n',minFrames);
    fprintf(fid,'minimum event duration = %.3f s\n',minFrames/fps);
    fprintf(fid,'duration-matching repetitions = %d\n',nReps);
    fprintf(fid,'RNG seed = %d\n',seed);
    fprintf(fid,'event-rate upper-tail percentile = %g\n',pctl);
    fprintf(fid,'event concentration top fraction = %.3f\n',topFrac);
    fprintf(fid,'\nGlobal activity metric:\n');
    fprintf(fid,'  mean raw DeltaF/F per bouton within state, then median across boutons.\n');
    fprintf(fid,'\nSustained-event z-scoring:\n');
    fprintf(fid,'  each bouton is z-scored within each state separately using all frames\n');
    fprintf(fid,'  from that state; event detection respects original state-bout boundaries.\n');
    fprintf(fid,'\nDuration matching:\n');
    fprintf(fid,'  each state is matched to the shortest state in that mouse/session;\n');
    fprintf(fid,'  sampling uses whole bouts and/or contiguous partial segments and never\n');
    fprintf(fid,'  creates events across segment or bout boundaries.\n');
    fprintf(fid,'\nInference:\n');
    fprintf(fid,'  mouse is the biological replicate; bouton-level outputs are descriptive.\n');
    fprintf(fid,'  V6 primary 3-level tests: repeated-measures ANOVA with Greenhouse-Geisser correction; no Friedman fallback.\n');
    fprintf(fid,'  Pairwise tests: paired two-tailed t-tests with Holm-Sidak correction across the 3 comparisons.\n');
    fprintf(fid,'  Event concentration primary analysis uses full available state epochs; duration-matched concentration is sensitivity only.\n');
    fprintf(fid,'\nV8 direct REM escape analysis:\n');
    fprintf(fid,'  unified threshold = max(bouton Wake P95, bouton NREM P95) from duration-matched samples.\n');
    fprintf(fid,'  sustained escape = REM raw DFF >= max(Wake P95,NREM P95) for >= %d consecutive frames.\n',minFrames);
    fprintf(fid,'  sensitivity = REM P95 >= max(Wake P95,NREM P95) in matched samples.\n');
    fprintf(fid,'  V9 FC bouton ECDF = median escape index per bouton across matching repetitions.\n');
    fprintf(fid,'  bouton-level ECDF is descriptive only; mouse is the inferential n.\n');


    fclose(fid);
end
