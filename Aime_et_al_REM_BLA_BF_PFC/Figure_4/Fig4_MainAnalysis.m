%% Fig4_MainAnalysis.m
% Aime et al. | Acetylcholine bidirectionally tunes emotion-encoding
% synapses during REM sleep
% Sleep, Memory & Emotions Lab, University of Bern, Switzerland
% Contact: mattia.aime@unibe.ch
%
% Figure 4: PRE/POST bouton activity after cholinergic inhibition.
% Includes representative scatter plots, mixed-effects model, mouse-level
% slopes and Spearman correlations, and PRE-ranked quintile analyses.
% Additional exploratory analyses are retained for transparency.
% See README.md for input structure and cohort verification.
% Composite plot lettering follows the original analysis layout, not the
% final manuscript panel order.

clear; close all; clc;

%% ---------------- USER SETTINGS ----------------
nQ = 5;
optoIDs = {'ChAT1','ChAT6','ChAT8','ChAT9','ChAT10'};
noIDs   = {'MA010','MA012','MA013','MA014','MA091'};

% Set '' for automatic representative mouse = OPTO rho closest to group median.
% Or set e.g. 'ChAT6' if you want to keep ChAT6 explicitly.
representativeMouse = 'ChAT6';
representativeNoOptoMouse = 'MA012';   % main Fig. 4D control example

% Figure appearance
cOpto = [0.00 0.45 0.74];
cNo   = [0.30 0.30 0.30];
cMean = [0.00 0.68 0.88];
qcols = [0.20 0.55 0.85;
         0.90 0.35 0.12;
         0.93 0.66 0.10;
         0.55 0.18 0.80;
         0.20 0.65 0.25];

%% ---------------- LOCATE DATA ROOT ----------------
scriptDir = fileparts(mfilename('fullpath'));
rootDir = uigetdir(scriptDir,'Select data folder containing OPTO and NO OPTO');
if isequal(rootDir,0), return; end
assert(isfolder(fullfile(rootDir,'OPTO')) && isfolder(fullfile(rootDir,'NO OPTO')), ...
    'Selected folder must contain OPTO and NO OPTO subfolders.');
outDir = fullfile(rootDir,'Fig4_Output');
if ~isfolder(outDir), mkdir(outDir); end

fprintf('\n=== FIGURE 4 ANALYSIS ===\n');
fprintf('Script:    %s\n',scriptDir);
fprintf('Data root: %s\n\n',rootDir);

%% ---------------- LOAD OPTO ----------------
OPTO = [];
for m = 1:numel(optoIDs)
    id = optoIDs{m};
    fPre  = fullfile(rootDir,'OPTO',id,'Pre','normalized_DFF.mat');
    fPost = fullfile(rootDir,'OPTO',id,'Post','normalized_DFF.mat');
    assert(isfile(fPre),'Missing: %s',fPre);
    assert(isfile(fPost),'Missing: %s',fPost);

    preTrace  = loadDFFmatrix(fPre);
    postTrace = loadDFFmatrix(fPost);

    % Orient as frames x boutons using PRE/POST compatibility.
    [preTrace,postTrace] = orientPair(preTrace,postTrace,id);

    R = analyzeMouse(id,'OPTO',preTrace,postTrace,nQ);
    if isempty(OPTO), OPTO = R; else, OPTO(end+1) = R; end %#ok<SAGROW>
end

%% ---------------- LOAD NO-OPTO ----------------
NO = [];
for m = 1:numel(noIDs)
    id = noIDs{m};
    fDFF = fullfile(rootDir,'NO OPTO',id,'DFF.mat');
    fHyp = fullfile(rootDir,'NO OPTO',id,'Hypnogram.mat');

    % Require every animal in the final manuscript cohort.
    assert(isfile(fDFF),'Missing: %s',fDFF);
    assert(isfile(fHyp),'Missing: %s',fHyp);

    dff = loadDFFmatrix(fDFF);
    hyp = loadHypnogram(fHyp);

    % Orient DFF so first dimension matches time/hypnogram.
    if size(dff,1) ~= numel(hyp) && size(dff,2) == numel(hyp)
        dff = dff';
    end
    n = min(size(dff,1),numel(hyp));
    dff = dff(1:n,:);
    hyp = hyp(1:n);

    [s,e] = longestStateBout(hyp,4);
    remTrace = dff(s:e,:);

    % Equal-duration first/second halves. If odd, discard center frame.
    half = floor(size(remTrace,1)/2);
    if half < 3, error('%s: longest REM bout too short.',id); end
    preTrace  = remTrace(1:half,:);
    postTrace = remTrace(end-half+1:end,:);

    R = analyzeMouse(id,'NO_OPTO',preTrace,postTrace,nQ);
    R.remStart = s; R.remEnd = e;
    if isempty(NO), NO = R; else, NO(end+1) = R; end %#ok<SAGROW>
end

fprintf('NO-OPTO mice included in this run: %d\n',numel(NO));

%% ---------------- TABLE + PRIMARY CONTINUOUS MODEL ----------------
boutonT = makeBoutonTable(OPTO,NO);

% Primary model retained from prior analysis for exact continuity.
lme = fitlme(boutonT,'POST ~ PRE_z*Group + (1|Mouse)','FitMethod','REML');
C = lme.Coefficients;

names = string(C.Name);
ixInt = find(contains(names,'Group_OPTO') & contains(names,'PRE_z'),1);
if isempty(ixInt), error('Could not identify PRE_z x Group interaction.'); end
betaInt = C.Estimate(ixInt);
loInt   = C.Lower(ixInt);
hiInt   = C.Upper(ixInt);
pInt    = C.pValue(ixInt);

% Extract reference and OPTO fixed-effect relationships.
ix0   = strcmp(names,'(Intercept)');
ixPre = strcmp(names,'PRE_z');
ixGrp = strcmp(names,'Group_OPTO');
b0    = C.Estimate(ix0);
bPre  = C.Estimate(ixPre);
bGrp  = C.Estimate(ixGrp);

%% ---------------- MOUSE-LEVEL METRICS ----------------
sO = nan(numel(OPTO),1); iO = sO;
sN = nan(numel(NO),1);   iN = sN;

for i=1:numel(OPTO)
    z = zscoreLocal(OPTO(i).preMean);
    pp = polyfit(z,OPTO(i).postMean,1);
    sO(i)=pp(1); iO(i)=pp(2);
end
for i=1:numel(NO)
    z = zscoreLocal(NO(i).preMean);
    pp = polyfit(z,NO(i).postMean,1);
    sN(i)=pp(1); iN(i)=pp(2);
end

rhoO = [OPTO.rho]';
rhoN = [NO.rho]';

[tSlope,dfSlope,pSlope] = welchLocal(sO,sN);
[tRho,dfRho,pRho]       = welchLocal(rhoO,rhoN);

%% ---------------- REPRESENTATIVE MOUSE ----------------
if isempty(representativeMouse)
    [~,exIdx] = min(abs(rhoO-median(rhoO)));
else
    exIdx = find(strcmp({OPTO.id},representativeMouse),1);
    if isempty(exIdx)
        error('Representative mouse "%s" not found.',representativeMouse);
    end
end
EX = OPTO(exIdx);

%% ---------------- PRINT RESULTS ----------------
fprintf('PRIMARY MIXED MODEL: POST ~ PRE_z * Group + (1|Mouse)\n');
disp(lme);
fprintf('\nInteraction PRE_z x Group: beta = %.5f, 95%% CI [%.5f, %.5f], P = %.6g\n', ...
    betaInt,loInt,hiInt,pInt);

fprintf('\nMOUSE-LEVEL PRE->POST SLOPE\n');
fprintf('eOPN3:   mean %.4f, individual:',mean(sO));
fprintf(' %.4f',sO); fprintf('\n');
fprintf('NO OPTO: mean %.4f, individual:',mean(sN));
fprintf(' %.4f',sN); fprintf('\n');
fprintf('Welch t(%.2f) = %.3f, P = %.6g\n',dfSlope,tSlope,pSlope);

fprintf('\nMOUSE-LEVEL RANK PRESERVATION\n');
fprintf('eOPN3:   mean rho %.4f\n',mean(rhoO));
fprintf('NO OPTO: mean rho %.4f\n',mean(rhoN));
fprintf('Welch t(%.2f) = %.3f, P = %.6g\n',dfRho,tRho,pRho);

QO = vertcat(OPTO.qChange);
QN = vertcat(NO.qChange);
fprintf('\nQuintile mean POST-PRE by group:\n');
fprintf('OPTO:    '); fprintf('%+.4f  ',mean(QO,1)); fprintf('\n');
fprintf('NO OPTO: '); fprintf('%+.4f  ',mean(QN,1)); fprintf('\n');

%% ---------------- CONTROL-DERIVED RESPONSE CLASSES ----------------
% Supplementary/descriptive analysis only.
% No arbitrary +/-0.2 threshold is used.
% Bouton change is normalized within mouse:
%       delta_z = (POST - PRE) / SD(PRE)
% Stability limits are derived exclusively from unperturbed REM:
% median of mouse-specific P10 and P90 values. Thus every control mouse
% contributes equally and the stability band may be asymmetric.

noP10 = nan(numel(NO),1);
noP90 = nan(numel(NO),1);

for i=1:numel(NO)
    sdpre = std(NO(i).preMean,0,'omitnan');
    NO(i).delta_z = (NO(i).postMean - NO(i).preMean) ./ sdpre;
    noP10(i) = prctile(NO(i).delta_z,10);
    noP90(i) = prctile(NO(i).delta_z,90);
end

thrDown = median(noP10,'omitnan');
thrUp   = median(noP90,'omitnan');

for i=1:numel(OPTO)
    sdpre = std(OPTO(i).preMean,0,'omitnan');
    OPTO(i).delta_z = (OPTO(i).postMean - OPTO(i).preMean) ./ sdpre;
end

fracO = nan(numel(OPTO),3); % Down Stable Up
fracN = nan(numel(NO),3);

for i=1:numel(OPTO)
    d=OPTO(i).delta_z;
    fracO(i,:) = 100.*[mean(d<thrDown,'omitnan'), ...
                       mean(d>=thrDown & d<=thrUp,'omitnan'), ...
                       mean(d>thrUp,'omitnan')];
end
for i=1:numel(NO)
    d=NO(i).delta_z;
    fracN(i,:) = 100.*[mean(d<thrDown,'omitnan'), ...
                       mean(d>=thrDown & d<=thrUp,'omitnan'), ...
                       mean(d>thrUp,'omitnan')];
end

pClassRaw = nan(1,3);
tClass = nan(1,3);
dfClass = nan(1,3);
for k=1:3
    [tClass(k),dfClass(k),pClassRaw(k)] = welchLocal(fracO(:,k),fracN(:,k));
end
pClassHolm = holmAdjustLocal(pClassRaw);

fprintf('\nCONTROL-DERIVED RESPONSE CLASSES (supplementary/descriptive)\n');
fprintf('delta_z = (POST-PRE)/SD(PRE)\n');
fprintf('NO-OPTO-derived stability band: %.4f to %.4f\n',thrDown,thrUp);
fprintf('Mean fractions [Down Stable Up] %%:\n');
fprintf('eOPN3:   %.2f  %.2f  %.2f\n',mean(fracO,1));
fprintf('NO OPTO: %.2f  %.2f  %.2f\n',mean(fracN,1));
fprintf('Welch raw P:   %.5g  %.5g  %.5g\n',pClassRaw);
fprintf('Holm adj. P:   %.5g  %.5g  %.5g\n',pClassHolm);

ResponseClassStats = table(["Down";"Stable";"Up"], ...
    pClassRaw(:),pClassHolm(:),tClass(:),dfClass(:), ...
    'VariableNames',{'Class','P_raw','P_Holm','Welch_t','Welch_df'});
writetable(ResponseClassStats,fullfile(outDir,'ControlDerived_ResponseClass_stats.csv'));

MouseClass = [string({OPTO.id})'; string({NO.id})'];
GroupClass = [repmat("OPTO",numel(OPTO),1); repmat("NO_OPTO",numel(NO),1)];
allFrac = [fracO;fracN];
ResponseFractions = table(MouseClass,GroupClass,allFrac(:,1),allFrac(:,2),allFrac(:,3), ...
    'VariableNames',{'Mouse','Group','Down_pct','Stable_pct','Up_pct'});
writetable(ResponseFractions,fullfile(outDir,'ControlDerived_ResponseFractions.csv'));

%% ================================================================
% FINAL MAIN QUANTITATIVE FIGURE v7
%
% Narrative:
% D  Representative eOPN3 PRE/POST redistribution
% E  Full-spectrum quintiles: eOPN3 vs unperturbed REM side-by-side
% F  Mouse-level rank preservation (Spearman rho)
% G  Continuous PRE x Group interaction + mouse-level PRE->POST slopes
%
% Important:
% - Quintiles use the entire PRE activity spectrum (20% bins), not only
%   top/bottom 10%.
% - NO-OPTO is shown as an empirical unperturbed-REM comparator.
% - Mouse-level statistics expose biological N.
% - The mixed model is the formal continuous bouton-level analysis.
% ================================================================

f = figure('Color','w','Position',[25 35 1700 1000], ...
    'Name','Fig4 quantitative panels v9');

% V9 uses explicit normalized positions instead of mixing tiledlayout with
% manually created axes. This prevents panel overlap during display/export.
% Layout: D top-left, E top-right, F bottom-left, G bottom-right.

% ---------------- D: representative PRE vs POST -----------------------
iChAT6 = find(strcmp({OPTO.id},'ChAT6'),1);
iMA012 = find(strcmp({NO.id},'MA012'),1);
if isempty(iChAT6), error('ChAT6 is required for final Fig. 4D but was not found.'); end
if isempty(iMA012), error('MA012 is required for final Fig. 4D but was not found.'); end
XD1 = OPTO(iChAT6); XD2 = NO(iMA012);

axD1=axes(f,'Position',[0.055 0.585 0.175 0.31]); hold(axD1,'on');
for q=1:nQ
    idq=XD1.quintile==q;
    scatter(axD1,XD1.preMean(idq),XD1.postMean(idq),13,qcols(q,:), ...
        'filled','MarkerFaceAlpha',0.30,'MarkerEdgeAlpha',0.06);
end
lm=squareLims(XD1.preMean,XD1.postMean); plot(axD1,lm,lm,'--','Color',[.45 .45 .45]);
for q=1:nQ
    idq=XD1.quintile==q;
    scatter(axD1,mean(XD1.preMean(idq),'omitnan'),mean(XD1.postMean(idq),'omitnan'), ...
        65,qcols(q,:),'filled','MarkerEdgeColor','k','LineWidth',0.7);
end
xlim(axD1,lm); ylim(axD1,lm); axis(axD1,'square');
xlabel(axD1,'PRE \DeltaF/F'); ylabel(axD1,'POST \DeltaF/F');
title(axD1,'eOPN3 (ChAT6)','FontWeight','bold'); box(axD1,'off'); setPubAxes(axD1);

axD2=axes(f,'Position',[0.265 0.585 0.175 0.31]); hold(axD2,'on');
for q=1:nQ
    idq=XD2.quintile==q;
    scatter(axD2,XD2.preMean(idq),XD2.postMean(idq),13,qcols(q,:), ...
        'filled','MarkerFaceAlpha',0.30,'MarkerEdgeAlpha',0.06);
end
lm=squareLims(XD2.preMean,XD2.postMean); plot(axD2,lm,lm,'--','Color',[.45 .45 .45]);
for q=1:nQ
    idq=XD2.quintile==q;
    scatter(axD2,mean(XD2.preMean(idq),'omitnan'),mean(XD2.postMean(idq),'omitnan'), ...
        65,qcols(q,:),'filled','MarkerEdgeColor','k','LineWidth',0.7);
end
xlim(axD2,lm); ylim(axD2,lm); axis(axD2,'square');
xlabel(axD2,'Pseudo-PRE \DeltaF/F'); ylabel(axD2,'Pseudo-POST \DeltaF/F');
title(axD2,'No-opto REM (MA012)','FontWeight','bold'); box(axD2,'off'); setPubAxes(axD2);
annotation(f,'textbox',[0.055 0.915 0.385 0.035],'String','D   Representative bouton activity', ...
    'EdgeColor','none','HorizontalAlignment','center','FontName','Arial','FontSize',12,'FontWeight','bold');

% ---------------- E: full-spectrum redistribution --------------------
axE1=axes(f,'Position',[0.555 0.585 0.175 0.31]); hold(axE1,'on');
mouseCols = lines(max(numel(OPTO),5));
for i=1:numel(OPTO)
    plot(axE1,1:nQ,OPTO(i).qChange,'-o','LineWidth',1.0,'MarkerSize',3.5,'Color',mouseCols(i,:));
end
plot(axE1,1:nQ,mean(QO,1),'-o','Color',cOpto,'LineWidth',3,'MarkerSize',6,'MarkerFaceColor','w');
yline(axE1,0,'--','Color',[.6 .6 .6]); xlim(axE1,[.8 5.2]); xticks(axE1,1:5); ylim(axE1,[-1.1 1]);
xlabel(axE1,'PRE quintile'); ylabel(axE1,'POST - PRE \DeltaF/F'); title(axE1,'eOPN3','FontWeight','bold');
box(axE1,'off'); setPubAxes(axE1);

axE2=axes(f,'Position',[0.765 0.585 0.175 0.31]); hold(axE2,'on');
for i=1:numel(NO)
    plot(axE2,1:nQ,NO(i).qChange,'-o','LineWidth',1.0,'MarkerSize',3.5,'Color',[.72 .72 .72]);
end
plot(axE2,1:nQ,mean(QN,1),'-o','Color',cNo,'LineWidth',3,'MarkerSize',6,'MarkerFaceColor','w');
yline(axE2,0,'--','Color',[.6 .6 .6]); xlim(axE2,[.8 5.2]); xticks(axE2,1:5); ylim(axE2,[-1.1 1]);
xlabel(axE2,'PRE quintile'); title(axE2,'No-opto REM','FontWeight','bold');
box(axE2,'off'); setPubAxes(axE2);
annotation(f,'textbox',[0.555 0.915 0.385 0.035],'String','E   Full-spectrum redistribution', ...
    'EdgeColor','none','HorizontalAlignment','center','FontName','Arial','FontSize',12,'FontWeight','bold');

% ---------------- F: mouse-level rank preservation ------------------
axF=axes(f,'Position',[0.085 0.105 0.32 0.34]); hold(axF,'on');
boxchart(axF,ones(numel(rhoO),1),rhoO,'BoxFaceColor',cOpto,'MarkerStyle','none');
boxchart(axF,2*ones(numel(rhoN),1),rhoN,'BoxFaceColor',[.82 .82 .82],'MarkerStyle','none');
scatter(axF,1+centeredJitter(numel(rhoO),0.055),rhoO,42,cOpto,'filled','MarkerEdgeColor','k','LineWidth',0.5);
scatter(axF,2+centeredJitter(numel(rhoN),0.055),rhoN,42,'w','filled','MarkerEdgeColor',cNo,'LineWidth',1.2);
xticks(axF,[1 2]); xticklabels(axF,{'eOPN3','No opto'}); xlim(axF,[.55 2.45]); ylim(axF,[0 1]);
ylabel(axF,'PRE-POST Spearman \rho'); title(axF,'F   Bouton rank preservation','FontWeight','bold');
text(axF,1.5,.94,sprintf('P = %s',formatP(pRho)),'HorizontalAlignment','center','VerticalAlignment','top','FontSize',10.5);
box(axF,'off'); setPubAxes(axF);

% ---------------- G: continuous PRE x Group relationship ------------
axG=axes(f,'Position',[0.555 0.105 0.385 0.34]); hold(axG,'on');
xgrid=linspace(-2.5,2.5,150)'; yNO=b0+bPre*xgrid; yOP=(b0+bGrp)+(bPre+betaInt)*xgrid;
for i=1:numel(NO), plot(axG,xgrid,iN(i)+sN(i)*xgrid,'-','Color',[.80 .80 .80],'LineWidth',1); end
for i=1:numel(OPTO), plot(axG,xgrid,iO(i)+sO(i)*xgrid,'-','Color',[.72 .84 .94],'LineWidth',1); end
hN=plot(axG,xgrid,yNO,'-','Color',cNo,'LineWidth',3.2); hO=plot(axG,xgrid,yOP,'-','Color',cOpto,'LineWidth',3.2);
xlabel(axG,'PRE activity (within-mouse z-score)'); ylabel(axG,'Predicted POST \DeltaF/F');
title(axG,'G   PRE-to-POST activity relationship','FontWeight','bold'); box(axG,'off'); setPubAxes(axG);
legend(axG,[hO hN],{'eOPN3','No opto'},'Location','southeast','Box','off');
text(axG,.035,.965,sprintf(['PRE \times group: \beta = %.3f\n95%% CI [%.3f, %.3f], P %s'], ...
    betaInt,loInt,hiInt,pLess(pInt)),'Units','normalized','VerticalAlignment','top','FontSize',10);

% inset kept fully inside G
pG=axG.Position;
inset=axes(f,'Position',[pG(1)+.60*pG(3),pG(2)+.53*pG(4),.34*pG(3),.36*pG(4)]); hold(inset,'on');
boxchart(inset,ones(numel(sO),1),sO,'BoxFaceColor',cOpto,'MarkerStyle','none');
boxchart(inset,2*ones(numel(sN),1),sN,'BoxFaceColor',[.82 .82 .82],'MarkerStyle','none');
scatter(inset,1+centeredJitter(numel(sO),0.045),sO,22,cOpto,'filled','MarkerEdgeColor','k','LineWidth',0.4);
scatter(inset,2+centeredJitter(numel(sN),0.045),sN,22,'w','filled','MarkerEdgeColor',cNo,'LineWidth',0.9);
xticks(inset,[1 2]); xticklabels(inset,{'eOPN3','No opto'}); xlim(inset,[.55 2.45]); ylabel(inset,'Slope','FontSize',8);
title(inset,sprintf('Mouse slopes, P = %s',formatP(pSlope)),'FontSize',8,'FontWeight','normal');
set(inset,'FontName','Arial','FontSize',7.5,'LineWidth',.8,'TickDir','out'); box(inset,'off');

cleanExport(f,outDir,'Fig4_DEFG_FINAL_v9');

%% ================================================================
% ALTERNATIVE E ONLY: larger side-by-side quintile comparison
% Useful if the final Nature layout gives this analysis a full-width panel.
% ================================================================
fQ = figure('Color','w','Position',[100 100 1150 480], ...
    'Name','Full-spectrum eOPN3 vs No-opto');
tq=tiledlayout(fQ,1,2,'TileSpacing','compact','Padding','compact');

a=nexttile(tq); hold(a,'on');
for i=1:numel(OPTO)
    plot(1:nQ,OPTO(i).qChange,'-o','LineWidth',1.15,'MarkerSize',4, ...
        'Color',mouseCols(i,:));
end
plot(1:nQ,mean(QO,1),'-o','Color',cOpto,'LineWidth',3, ...
    'MarkerSize',7,'MarkerFaceColor','w');
yline(0,'--','Color',[.55 .55 .55]);
xlim([.8 5.2]); xticks(1:5); ylim([-1.1 1.0]);
xlabel('PRE quintile'); ylabel('POST - PRE \DeltaF/F');
title('eOPN3'); box off; setPubAxes(a);

a=nexttile(tq); hold(a,'on');
for i=1:numel(NO)
    plot(1:nQ,NO(i).qChange,'-o','LineWidth',1,'MarkerSize',4, ...
        'Color',[.72 .72 .72]);
end
plot(1:nQ,mean(QN,1),'-o','Color',cNo,'LineWidth',3, ...
    'MarkerSize',7,'MarkerFaceColor','w');
yline(0,'--','Color',[.55 .55 .55]);
xlim([.8 5.2]); xticks(1:5); ylim([-1.1 1.0]);
xlabel('PRE quintile'); title('No-opto REM');
box off; setPubAxes(a);

cleanExport(fQ,outDir,'Quintiles_OPTO_vs_NOOPTO_FINAL_v8');



%% ================================================================
% SUPPLEMENTARY: PRE-vs-POST SCATTERS FOR ALL MICE
% ================================================================
% Transparency figure corresponding to representative panel D.
% Row 1 = all eOPN3 mice; Row 2 = all available NO-OPTO mice.
% Same quintile colors, centroid markers, and identity line in every panel.
% Spearman rho is displayed descriptively in each title.
%
% The control cohort is fixed to the five animals used in the manuscript.

nColSupp=max(numel(OPTO),numel(NO));
fAll=figure('Color','w','Position',[40 40 max(1500,250*nColSupp) 650], ...
    'Name','Supplementary all-mouse PRE vs POST');
tAll=tiledlayout(fAll,2,nColSupp,'TileSpacing','compact','Padding','compact');

% Row 1: eOPN3
for i=1:nColSupp
    a=nexttile(tAll,i); hold(a,'on');
    if i<=numel(OPTO)
        X=OPTO(i);
        for q=1:nQ
            idq=X.quintile==q;
            scatter(a,X.preMean(idq),X.postMean(idq),11,qcols(q,:), ...
                'filled','MarkerFaceAlpha',0.28,'MarkerEdgeAlpha',0.05);
        end
        lm=squareLims(X.preMean,X.postMean);
        plot(a,lm,lm,'--','Color',[.45 .45 .45],'LineWidth',0.9);
        for q=1:nQ
            idq=X.quintile==q;
            scatter(a,mean(X.preMean(idq),'omitnan'),mean(X.postMean(idq),'omitnan'), ...
                55,qcols(q,:),'filled','MarkerEdgeColor','k','LineWidth',0.65);
        end
        xlim(a,lm); ylim(a,lm); axis(a,'square');
        xlabel(a,'PRE \DeltaF/F'); ylabel(a,'POST \DeltaF/F');
        title(a,sprintf('%s   \\rho=%.2f',X.id,X.rho),'FontWeight','bold');
        box(a,'off'); setPubAxes(a);
    else
        axis(a,'off');
    end
end

% Row 2: NO-OPTO
for i=1:nColSupp
    a=nexttile(tAll,nColSupp+i); hold(a,'on');
    if i<=numel(NO)
        X=NO(i);
        for q=1:nQ
            idq=X.quintile==q;
            scatter(a,X.preMean(idq),X.postMean(idq),11,qcols(q,:), ...
                'filled','MarkerFaceAlpha',0.28,'MarkerEdgeAlpha',0.05);
        end
        lm=squareLims(X.preMean,X.postMean);
        plot(a,lm,lm,'--','Color',[.45 .45 .45],'LineWidth',0.9);
        for q=1:nQ
            idq=X.quintile==q;
            scatter(a,mean(X.preMean(idq),'omitnan'),mean(X.postMean(idq),'omitnan'), ...
                55,qcols(q,:),'filled','MarkerEdgeColor','k','LineWidth',0.65);
        end
        xlim(a,lm); ylim(a,lm); axis(a,'square');
        xlabel(a,'Pseudo-PRE \DeltaF/F'); ylabel(a,'Pseudo-POST \DeltaF/F');
        title(a,sprintf('%s   \\rho=%.2f',X.id,X.rho),'FontWeight','bold');
        box(a,'off'); setPubAxes(a);
    else
        axis(a,'off');
    end
end

annotation(fAll,'textbox',[0.005 0.925 0.08 0.04],'String','eOPN3', ...
    'EdgeColor','none','FontName','Arial','FontWeight','bold','FontSize',12);
annotation(fAll,'textbox',[0.005 0.455 0.08 0.04],'String','No-opto REM', ...
    'EdgeColor','none','FontName','Arial','FontWeight','bold','FontSize',12);
title(tAll,'Supplementary: PRE-to-POST bouton organization across individual mice', ...
    'FontWeight','bold');
cleanExport(fAll,outDir,'FigS_PRE_POST_ALL_MICE_v7');


%% ================================================================
% V8: DIRECT QUANTIFICATION OF LOW-UP / HIGH-DOWN REDISTRIBUTION
% ================================================================
% Goal: quantify the visually intuitive statement that initially low-PRE
% boutons tend to increase whereas initially high-PRE boutons tend to decrease.
%
% IMPORTANT:
% 1) The response threshold is NOT chosen from eOPN3.
% 2) It is estimated empirically from NO-OPTO pseudo-PRE/POST fluctuations.
% 3) The threshold is symmetric around zero and based on the central 90% of
%    absolute NO-OPTO changes pooled across available control boutons:
%       thr = 90th percentile(abs(pseudoPOST-pseudoPRE))
%    Thus |Delta| <= thr = "within spontaneous control fluctuation";
%    Delta > thr = Increased; Delta < -thr = Decreased.
% 4) This is a descriptive/directional analysis. The continuous mixed model,
%    rank preservation, and mouse-level PRE->POST slopes remain the primary
%    inferential analyses.
%
% Because a pooled control threshold can depend on between-mouse scale, V8 also
% exports the threshold value explicitly for reporting/QC.

allNoDelta = [];
for i=1:numel(NO)
    d = NO(i).postMean - NO(i).preMean;
    allNoDelta = [allNoDelta; d(:)]; %#ok<AGROW>
end
allNoDelta = allNoDelta(isfinite(allNoDelta));
responseThr = prctile(abs(allNoDelta),90);

fprintf('\nV8 control-derived response threshold:\n');
fprintf('  90th percentile |pseudo-POST - pseudo-PRE| = %.6f DFF\n',responseThr);

% Mouse-level Q1/Q5 directional fractions and medians
lowUp_OPTO   = nan(numel(OPTO),1);
highDn_OPTO  = nan(numel(OPTO),1);
lowMed_OPTO  = nan(numel(OPTO),1);
highMed_OPTO = nan(numel(OPTO),1);

lowUp_NO   = nan(numel(NO),1);
highDn_NO  = nan(numel(NO),1);
lowMed_NO  = nan(numel(NO),1);
highMed_NO = nan(numel(NO),1);

for i=1:numel(OPTO)
    d = OPTO(i).postMean - OPTO(i).preMean;
    q = OPTO(i).quintile;
    q1 = d(q==1 & isfinite(d));
    q5 = d(q==5 & isfinite(d));
    lowUp_OPTO(i)   = 100*mean(q1 >  responseThr);
    highDn_OPTO(i)  = 100*mean(q5 < -responseThr);
    lowMed_OPTO(i)  = median(q1,'omitnan');
    highMed_OPTO(i) = median(q5,'omitnan');
end

for i=1:numel(NO)
    d = NO(i).postMean - NO(i).preMean;
    q = NO(i).quintile;
    q1 = d(q==1 & isfinite(d));
    q5 = d(q==5 & isfinite(d));
    lowUp_NO(i)   = 100*mean(q1 >  responseThr);
    highDn_NO(i)  = 100*mean(q5 < -responseThr);
    lowMed_NO(i)  = median(q1,'omitnan');
    highMed_NO(i) = median(q5,'omitnan');
end

fprintf('\nMouse-level directional fractions (control-derived threshold):\n');
for i=1:numel(OPTO)
    fprintf('  %-8s  Q1 increased = %6.2f%%   Q5 decreased = %6.2f%%\n', ...
        OPTO(i).id,lowUp_OPTO(i),highDn_OPTO(i));
end
for i=1:numel(NO)
    fprintf('  %-8s  Q1 increased = %6.2f%%   Q5 decreased = %6.2f%%\n', ...
        NO(i).id,lowUp_NO(i),highDn_NO(i));
end

% Between-group mouse-level Welch tests for the directional fractions.
[~,pLowUp,~,stLowUp] = ttest2(lowUp_OPTO,lowUp_NO,'Vartype','unequal');
[~,pHighDn,~,stHighDn] = ttest2(highDn_OPTO,highDn_NO,'Vartype','unequal');

fprintf('\nV8 directional mouse-level comparisons:\n');
fprintf('  Q1 %% Increased: eOPN3 %.2f%% vs No-opto %.2f%%; Welch t=%.3f, df=%.2f, P=%.6g\n', ...
    mean(lowUp_OPTO,'omitnan'),mean(lowUp_NO,'omitnan'), ...
    stLowUp.tstat,stLowUp.df,pLowUp);
fprintf('  Q5 %% Decreased: eOPN3 %.2f%% vs No-opto %.2f%%; Welch t=%.3f, df=%.2f, P=%.6g\n', ...
    mean(highDn_OPTO,'omitnan'),mean(highDn_NO,'omitnan'), ...
    stHighDn.tstat,stHighDn.df,pHighDn);

% Figure: direct directional quantification. Each dot = one mouse.
fDir=figure('Color','w','Position',[120 120 1100 470], ...
    'Name','V8 low-UP high-DOWN directional quantification');
tDir=tiledlayout(fDir,1,2,'TileSpacing','compact','Padding','compact');

% Q1 increased
a=nexttile(tDir); hold(a,'on');
boxchart(a,ones(size(lowUp_OPTO)),lowUp_OPTO,'BoxFaceColor',[.72 .86 .96], ...
    'MarkerStyle','none');
boxchart(a,2*ones(size(lowUp_NO)),lowUp_NO,'BoxFaceColor',[.90 .90 .90], ...
    'MarkerStyle','none');
scatter(a,ones(size(lowUp_OPTO)),lowUp_OPTO,38,[0 .45 .75],'filled', ...
    'MarkerEdgeColor',[.15 .15 .15]);
scatter(a,2*ones(size(lowUp_NO)),lowUp_NO,38,'w','filled', ...
    'MarkerEdgeColor',[.3 .3 .3],'LineWidth',1);
xlim(a,[.5 2.5]); ylim(a,[0 100]);
set(a,'XTick',[1 2],'XTickLabel',{'eOPN3','No-opto'});
ylabel(a,'Q1 boutons increased (%)');
title(a,sprintf('Low-PRE boutons: P = %.3g',pLowUp),'FontWeight','bold');
box(a,'off'); setPubAxes(a);

% Q5 decreased
a=nexttile(tDir); hold(a,'on');
boxchart(a,ones(size(highDn_OPTO)),highDn_OPTO,'BoxFaceColor',[.72 .86 .96], ...
    'MarkerStyle','none');
boxchart(a,2*ones(size(highDn_NO)),highDn_NO,'BoxFaceColor',[.90 .90 .90], ...
    'MarkerStyle','none');
scatter(a,ones(size(highDn_OPTO)),highDn_OPTO,38,[0 .45 .75],'filled', ...
    'MarkerEdgeColor',[.15 .15 .15]);
scatter(a,2*ones(size(highDn_NO)),highDn_NO,38,'w','filled', ...
    'MarkerEdgeColor',[.3 .3 .3],'LineWidth',1);
xlim(a,[.5 2.5]); ylim(a,[0 100]);
set(a,'XTick',[1 2],'XTickLabel',{'eOPN3','No-opto'});
ylabel(a,'Q5 boutons decreased (%)');
title(a,sprintf('High-PRE boutons: P = %.3g',pHighDn),'FontWeight','bold');
box(a,'off'); setPubAxes(a);

title(tDir,'Activity-direction selectivity (control-derived threshold)', ...
    'FontWeight','bold');
cleanExport(fDir,outDir,'Fig4_Directional_Q1up_Q5down_v8_FINAL');

% Direct eOPN3 PRE-vs-POST tests for the two extreme quintiles.
% These panels show the biological statement directly:
% Q1 (low PRE) increases after BF silencing; Q5 (high PRE) decreases.
q1Pre = nan(numel(OPTO),1); q1Post = nan(numel(OPTO),1);
q5Pre = nan(numel(OPTO),1); q5Post = nan(numel(OPTO),1);
for i=1:numel(OPTO)
    q=OPTO(i).quintile;
    q1Pre(i)=median(OPTO(i).preMean(q==1),'omitnan');
    q1Post(i)=median(OPTO(i).postMean(q==1),'omitnan');
    q5Pre(i)=median(OPTO(i).preMean(q==5),'omitnan');
    q5Post(i)=median(OPTO(i).postMean(q==5),'omitnan');
end
[~,pQ1,~,stQ1]=ttest(q1Pre,q1Post);
[~,pQ5,~,stQ5]=ttest(q5Pre,q5Post);

% Keep the original change-vs-change comparison as a secondary statistic.
[~,pPair,~,stPair]=ttest(lowMed_OPTO,highMed_OPTO);
fprintf('\nDirect eOPN3 quintile PRE-vs-POST tests:\n');
fprintf('  Q1 PRE vs POST: t(%d)=%.3f, P=%.6g\n',stQ1.df,stQ1.tstat,pQ1);
fprintf('  Q5 PRE vs POST: t(%d)=%.3f, P=%.6g\n',stQ5.df,stQ5.tstat,pQ5);
fprintf('  Secondary delta Q1 vs delta Q5: t(%d)=%.3f, P=%.6g\n',stPair.df,stPair.tstat,pPair);

fPair=figure('Color','w','Position',[140 140 1040 470], ...
    'Name','V9 direct Q1 and Q5 PRE vs POST');
tPair=tiledlayout(fPair,1,2,'TileSpacing','loose','Padding','compact');

% Q1 low-PRE: PRE -> POST
ax=nexttile(tPair); hold(ax,'on');
boxchart(ax,ones(size(q1Pre)),q1Pre,'BoxFaceColor',[.86 .92 .97],'MarkerStyle','none');
boxchart(ax,2*ones(size(q1Post)),q1Post,'BoxFaceColor',[.66 .83 .95],'MarkerStyle','none');
for i=1:numel(OPTO)
    plot(ax,[1 2],[q1Pre(i) q1Post(i)],'-o','Color',mouseCols(i,:), ...
        'LineWidth',1.5,'MarkerSize',6,'MarkerFaceColor','w');
end
xlim(ax,[.6 2.4]); set(ax,'XTick',[1 2],'XTickLabel',{'PRE','POST'});
ylabel(ax,'Median \DeltaF/F per mouse');
title(ax,sprintf('Low-PRE boutons (Q1)\npaired t(%d)=%.2f, P=%s', ...
    stQ1.df,stQ1.tstat,formatP(pQ1)),'FontWeight','bold');
box(ax,'off'); setPubAxes(ax);

% Q5 high-PRE: PRE -> POST
ax=nexttile(tPair); hold(ax,'on');
boxchart(ax,ones(size(q5Pre)),q5Pre,'BoxFaceColor',[.86 .92 .97],'MarkerStyle','none');
boxchart(ax,2*ones(size(q5Post)),q5Post,'BoxFaceColor',[.66 .83 .95],'MarkerStyle','none');
for i=1:numel(OPTO)
    plot(ax,[1 2],[q5Pre(i) q5Post(i)],'-o','Color',mouseCols(i,:), ...
        'LineWidth',1.5,'MarkerSize',6,'MarkerFaceColor','w');
end
xlim(ax,[.6 2.4]); set(ax,'XTick',[1 2],'XTickLabel',{'PRE','POST'});
ylabel(ax,'Median \DeltaF/F per mouse');
title(ax,sprintf('High-PRE boutons (Q5)\npaired t(%d)=%.2f, P=%s', ...
    stQ5.df,stQ5.tstat,formatP(pQ5)),'FontWeight','bold');
box(ax,'off'); setPubAxes(ax);

title(tPair,'eOPN3: direct activity changes in low- and high-PRE boutons', ...
    'FontWeight','bold');
cleanExport(fPair,outDir,'Fig4_eOPN3_Q1_Q5_PRE_POST_v9_FINAL');

% Save direct test values for reporting.
Q1Q5_PREPOST = table(string({OPTO.id})',q1Pre,q1Post,q5Pre,q5Post, ...
    'VariableNames',{'Mouse','Q1_PRE','Q1_POST','Q5_PRE','Q5_POST'});
writetable(Q1Q5_PREPOST,fullfile(outDir,'Q1_Q5_PRE_POST_mouse_values_v9.csv'));

%% ================================================================
% SUPPLEMENTARY: CONTROL-DERIVED DOWN / STABLE / UP
% ================================================================
fClass=figure('Color','w','Position',[100 100 1120 470], ...
    'Name','Control-derived response classes');
tc=tiledlayout(fClass,1,2,'TileSpacing','compact','Padding','compact');

a=nexttile(tc); hold(a,'on');
barData=[mean(fracO,1); mean(fracN,1)];
b=bar(a,barData,'stacked','BarWidth',0.58);
b(1).FaceColor=[0.36 0.55 0.82];
b(2).FaceColor=[0.74 0.74 0.74];
b(3).FaceColor=[0.88 0.40 0.25];
xticks(a,[1 2]); xticklabels(a,{'eOPN3','No opto'});
ylim(a,[0 100]); ylabel(a,'Boutons (%)');
title(a,'Control-derived response composition','FontWeight','bold');
legend(a,{'Down','Stable','Up'},'Location','southoutside', ...
    'Orientation','horizontal','Box','off');
box(a,'off'); setPubAxes(a);

a=nexttile(tc); hold(a,'on');
xBase=[1 2 3];
for k=1:3
    boxchart(a,(xBase(k)-0.14)*ones(numel(OPTO),1),fracO(:,k), ...
        'BoxFaceColor',cOpto,'MarkerStyle','none','BoxWidth',0.20);
    scatter(a,(xBase(k)-0.14)+centeredJitter(numel(OPTO),0.025),fracO(:,k), ...
        28,cOpto,'filled','MarkerEdgeColor','k','LineWidth',0.35);

    boxchart(a,(xBase(k)+0.14)*ones(numel(NO),1),fracN(:,k), ...
        'BoxFaceColor',[.82 .82 .82],'MarkerStyle','none','BoxWidth',0.20);
    scatter(a,(xBase(k)+0.14)+centeredJitter(numel(NO),0.025),fracN(:,k), ...
        28,'w','filled','MarkerEdgeColor',cNo,'LineWidth',0.9);

    text(a,xBase(k),96,sprintf('P_{Holm} = %s',formatP(pClassHolm(k))), ...
        'HorizontalAlignment','center','VerticalAlignment','top','FontSize',8.5);
end
xticks(a,1:3); xticklabels(a,{'Down','Stable','Up'});
xlim(a,[.55 3.45]); ylim(a,[0 100]);
ylabel(a,'Boutons per mouse (%)');
title(a,'Mouse-level response fractions','FontWeight','bold');
box(a,'off'); setPubAxes(a);

cleanExport(fClass,outDir,'Supp_ControlDerived_ResponseClasses_v7');

%% ================================================================
% ADDITIONAL MODEL VISUALIZATION
% Additional standalone visualization of the continuous model.
% ================================================================
xgrid=linspace(-2.5,2.5,150)';
yNO=b0+bPre*xgrid;
yOP=(b0+bGrp)+(bPre+betaInt)*xgrid;

f3=figure('Color','w','Position',[100 100 800 650], ...
    'Name','Continuous PRE x Group model');
ax=axes(f3); hold(ax,'on');

% Mouse lines
for i=1:numel(NO)
    plot(xgrid,iN(i)+sN(i)*xgrid,'-','Color',[.78 .78 .78],'LineWidth',1);
end
for i=1:numel(OPTO)
    plot(xgrid,iO(i)+sO(i)*xgrid,'-','Color',[.72 .84 .94],'LineWidth',1);
end

hN=plot(xgrid,yNO,'-','Color',cNo,'LineWidth',3.2);
hO=plot(xgrid,yOP,'-','Color',cOpto,'LineWidth',3.2);

xlabel('PRE activity (within-mouse z-score)');
ylabel('Predicted POST \DeltaF/F');
title('Continuous PRE \times group interaction');
legend([hO hN],{'eOPN3','No opto'},'Location','best','Box','off');
box off; setPubAxes(ax);

text(.04,.96,sprintf(['PRE \\times group: \\beta = %.3f\n' ...
    '95%% CI [%.3f, %.3f]\nP = %s'], ...
    betaInt,loInt,hiInt,formatP(pInt)), ...
    'Units','normalized','VerticalAlignment','top','FontSize',11);

cleanExport(f3,outDir,'Continuous_PRE_by_Group_model');

%% ================================================================
% SAVE NUMERICAL SUMMARY
% ================================================================
Mouse = string([{OPTO.id} {NO.id}])';
Group = [repmat("OPTO",numel(OPTO),1); repmat("NO_OPTO",numel(NO),1)];
NBoutons = [arrayfun(@(x)numel(x.preMean),OPTO)'; ...
            arrayfun(@(x)numel(x.preMean),NO)'];
Slope = [sO;sN];
SpearmanRho = [rhoO;rhoN];

Summary = table(Mouse,Group,NBoutons,Slope,SpearmanRho);
writetable(Summary,fullfile(outDir,'Mouse_level_summary.csv'));

save(fullfile(outDir,'Fig4_FINAL_v8_workspace.mat'), ...
    'OPTO','NO','boutonT','lme','Summary','QO','QN', ...
    'sO','sN','rhoO','rhoN','betaInt','loInt','hiInt','pInt', ...
    'pSlope','pRho','thrDown','thrUp','fracO','fracN', ...
    'pClassRaw','pClassHolm','ResponseClassStats','ResponseFractions');

fprintf('\nDone. Outputs saved to:\n%s\n',outDir);
fprintf('\nFINAL STORY v8:\n');
fprintf('D: representative PRE/POST redistribution.\n');
fprintf('E: full-spectrum quintiles, eOPN3 vs unperturbed REM side-by-side.\n');
fprintf('F: mouse-level loss of bouton rank preservation.\n');
fprintf('G: continuous PRE x Group interaction plus mouse-level PRE->POST slopes.\n');

%% ======================== FUNCTIONS ===============================

function M=loadDFFmatrix(file)
S=load(file);
preferred={'dataArrayEnv','normalized_DFF','DFF','dff'};
M=[];
for k=1:numel(preferred)
    if isfield(S,preferred{k}) && isnumeric(S.(preferred{k})) && ismatrix(S.(preferred{k}))
        M=double(S.(preferred{k})); break;
    end
end
if isempty(M)
    fn=fieldnames(S); bestN=0;
    for k=1:numel(fn)
        x=S.(fn{k});
        if isnumeric(x) && ismatrix(x) && min(size(x))>1 && numel(x)>bestN
            M=double(x); bestN=numel(x);
        end
    end
end
if isempty(M), error('No numeric DFF matrix found in %s',file); end
end

function h=loadHypnogram(file)
S=load(file);
if isfield(S,'Hypnogram')
    h=double(S.Hypnogram(:)); return;
end
fn=fieldnames(S); h=[];
for k=1:numel(fn)
    x=S.(fn{k});
    if isnumeric(x) && isvector(x)
        vals=unique(x(~isnan(x)));
        if all(ismember(vals,[1 2 4]))
            h=double(x(:)); break;
        end
    end
end
if isempty(h), error('No Hypnogram-like vector found in %s',file); end
end

function [A,B]=orientPair(A,B,id)
% Find orientation that gives the same bouton dimension in PRE and POST.
if size(A,2)==size(B,2)
    return
elseif size(A,1)==size(B,1)
    A=A'; B=B';
elseif size(A,2)==size(B,1)
    B=B';
elseif size(A,1)==size(B,2)
    A=A';
else
    error('%s: cannot reconcile PRE/POST dimensions.',id);
end
if size(A,2)~=size(B,2)
    error('%s: PRE/POST bouton counts still differ after orientation.',id);
end
end

function [s,e]=longestStateBout(h,stateCode)
mask=h==stateCode;
d=diff([false;mask;false]);
ss=find(d==1); ee=find(d==-1)-1;
if isempty(ss), error('No state code %d found.',stateCode); end
[~,ix]=max(ee-ss+1); s=ss(ix); e=ee(ix);
end

function r=analyzeMouse(id,group,preTrace,postTrace,nQ)
preMean=mean(preTrace,1,'omitnan')';
postMean=mean(postTrace,1,'omitnan')';

valid=isfinite(preMean)&isfinite(postMean);
preMean=preMean(valid);
postMean=postMean(valid);

[~,ord]=sort(preMean,'ascend');
q=zeros(size(preMean));
edges=round(linspace(0,numel(preMean),nQ+1));

for k=1:nQ
    ii=ord(edges(k)+1:edges(k+1));
    q(ii)=k;
end

qPre=nan(1,nQ);
qPost=nan(1,nQ);
for k=1:nQ
    qPre(k)=mean(preMean(q==k),'omitnan');
    qPost(k)=mean(postMean(q==k),'omitnan');
end

qChange=qPost-qPre;
rho=corr(preMean,postMean,'Type','Spearman','Rows','complete');

r=struct('id',id,'group',group, ...
    'preMean',preMean,'postMean',postMean, ...
    'quintile',q,'qPre',qPre,'qPost',qPost, ...
    'qChange',qChange,'rho',rho);
end

function T=makeBoutonTable(OPTO,NO)
Mouse={}; Group={}; PRE=[]; POST=[]; PRE_z=[];
groups={OPTO,NO};

for g=1:numel(groups)
    A=groups{g};
    for i=1:numel(A)
        x=A(i).preMean;
        y=A(i).postMean;
        z=zscoreLocal(x);
        n=numel(x);

        Mouse=[Mouse;repmat({A(i).id},n,1)]; %#ok<AGROW>
        Group=[Group;repmat({A(i).group},n,1)]; %#ok<AGROW>
        PRE=[PRE;x]; %#ok<AGROW>
        POST=[POST;y]; %#ok<AGROW>
        PRE_z=[PRE_z;z]; %#ok<AGROW>
    end
end

T=table(categorical(Mouse), ...
    categorical(Group,{'NO_OPTO','OPTO'}), ...
    PRE,POST,PRE_z, ...
    'VariableNames',{'Mouse','Group','PRE','POST','PRE_z'});
end

function z=zscoreLocal(x)
x=x(:);
s=std(x,0,'omitnan');
if s==0 || ~isfinite(s)
    z=zeros(size(x));
else
    z=(x-mean(x,'omitnan'))./s;
end
end

function L=squareLims(x,y)
v=[x(:);y(:)];
v=v(isfinite(v));
lo=min(v); hi=max(v);
p=.05*(hi-lo);
if p==0,p=.1;end
L=[lo-p hi+p];
end

function j=centeredJitter(n,width)
if n==1
    j=0;
else
    j=linspace(-width,width,n)';
end
end

function [t,df,p]=welchLocal(a,b)
a=a(isfinite(a)); b=b(isfinite(b));
na=numel(a); nb=numel(b);
va=var(a); vb=var(b);
t=(mean(a)-mean(b))/sqrt(va/na+vb/nb);
df=(va/na+vb/nb)^2 / ((va/na)^2/(na-1)+(vb/nb)^2/(nb-1));
p=2*tcdf(-abs(t),df);
end

function s=formatP(p)
if p<1e-4
    s='< 0.0001';
elseif p<0.001
    s=sprintf('%.4f',p);
else
    s=sprintf('%.3f',p);
end
end

function c=qMouseColor(i,n)
% Distinct MATLAB-default-like hues for individual OPTO mice.
cm=lines(max(n,5));
c=cm(i,:);
end

function setPubAxes(ax)
set(ax,'FontName','Arial','FontSize',11,'LineWidth',1, ...
    'TickDir','out','Layer','top');
end



function pAdj=holmAdjustLocal(p)
% Holm step-down adjustment, returned in original order.
p=p(:);
m=numel(p);
[pSort,ord]=sort(p);
adjSort=zeros(m,1);
for ii=1:m
    adjSort(ii)=(m-ii+1)*pSort(ii);
end
for ii=2:m
    adjSort(ii)=max(adjSort(ii),adjSort(ii-1));
end
adjSort=min(adjSort,1);
pAdj=zeros(m,1);
pAdj(ord)=adjSort;
pAdj=transpose(pAdj);
end

function s=pLess(p)
if p<1e-4
    s='< 0.0001';
else
    s=['= ' formatP(p)];
end
end

function cleanExport(fig,outDir,name)
axs=findall(fig,'Type','axes');
for k=1:numel(axs)
    try, axs(k).Toolbar.Visible='off'; catch, end
end
drawnow;
exportgraphics(fig,fullfile(outDir,[name '.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(outDir,[name '.png']),'Resolution',600);
end
