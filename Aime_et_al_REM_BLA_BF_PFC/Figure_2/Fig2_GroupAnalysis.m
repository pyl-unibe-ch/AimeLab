%% Figure 2: group analysis and adjusted logistic mixed-effects model
% Acetylcholine bidirectionally tunes emotion-encoding synapses during REM sleep
% Aime et al. | Sleep, Memory & Emotions Lab, University of Bern
% Contact: mattia.aime@unibe.ch
% Original analysis preserved; see README.md for input and output details.
% Run after Fig2_SingleAnimal.m for all animals.
% Main analysis uses Definition C and a within-animal 60th percentile
% inclusion threshold, not a definition of biological inactivity.
% Legacy output filenames are retained for compatibility.

clear; clc; close all;
rng(18,'twister');

%% PARAMETERS
mainActivityPercentile = 60;
sensitivityPercentiles = [30 40 50 60 70 80];
SI_threshold = 0.10;

%% SELECT V16 FILES
fileList = {};
pathList = {};
fprintf('\nSelect V16 MAT files one by one. Press Cancel when finished.\n');
while true
    [f,pth] = uigetfile('Bouton_V16_REM_Reactivation.mat', ...
        'Select V16 MAT file (Cancel when finished)');
    if isequal(f,0), break; end
    fileList{end+1,1}=f; %#ok<SAGROW>
    pathList{end+1,1}=pth; %#ok<SAGROW>
end
nMice = numel(fileList);
if nMice<2, error('Select at least 2 V16 files.'); end

%% MOUSE IDs
defaultNames=cell(nMice,1);
for m=1:nMice
    [~,nm]=fileparts(fileparts(fullfile(pathList{m},fileList{m})));
    if isempty(nm), nm=sprintf('Mouse%d',m); end
    defaultNames{m}=nm;
end
prompt=arrayfun(@(x)sprintf('Mouse %d name:',x),1:nMice,'UniformOutput',false)';
answ=inputdlg(prompt,'Mouse IDs',[1 50],defaultNames);
if isempty(answ), answ=defaultNames; end
MouseID=string(answ);

%% STORAGE
N_Total=zeros(nMice,1);
N_Excluded=zeros(nMice,1);
N_NonSpecific=zeros(nMice,1);
N_CSminus=zeros(nMice,1);
N_CSplus=zeros(nMice,1);

N_REM_NonSpecific=zeros(nMice,1);
N_REM_CSminus=zeros(nMice,1);
N_REM_CSplus=zeros(nMice,1);

P_REM_NonSpecific=nan(nMice,1);
P_REM_CSminus=nan(nMice,1);
P_REM_CSplus=nan(nMice,1);

Wake_CSplusFraction=nan(nMice,1);
REM_CSplusFraction=nan(nMice,1);

AllBoutons=table;
AllClassCounts=table;

nCuts=numel(sensitivityPercentiles);
Sens_Pminus=nan(nMice,nCuts);
Sens_Pplus=nan(nMice,nCuts);
Sens_Delta=nan(nMice,nCuts);
Sens_Nminus=zeros(nMice,nCuts);
Sens_Nplus=zeros(nMice,nCuts);

%% LOAD / MAIN CLASSIFICATION
for m=1:nMice
    S=load(fullfile(pathList{m},fileList{m}));
    req={'CSplus_resp','CSminus_resp','SI_fc','EverActiveByDef','defs'};
    for k=1:numel(req)
        if ~isfield(S,req{k})
            error('Missing "%s" in %s.',req{k},fileList{m});
        end
    end

    CSplus_resp=double(S.CSplus_resp(:));
    CSminus_resp=double(S.CSminus_resp(:));
    SI_fc=double(S.SI_fc(:));
    nROI=numel(SI_fc);
    N_Total(m)=nROI;

    % Definition C
    defNames=string({S.defs.name});
    idxC=find(defNames=="C_z2p5_1s",1);
    if isempty(idxC)
        z=[S.defs.zThr]; mf=[S.defs.minFrames];
        idxC=find(abs(z-2.5)<1e-9 & mf==3,1);
    end
    if isempty(idxC), error('Definition C not found in %s.',fileList{m}); end
    REM=logical(S.EverActiveByDef(:,idxC));
    REM=REM(:);

    % MAIN 60th percentile = inclusion filter, NOT biological inactivity
    maxResp=max(CSplus_resp,CSminus_resp);
    thr=prctile(maxResp,mainActivityPercentile);
    included=maxResp>thr;

    isPlus=included & SI_fc>SI_threshold;
    isMinus=included & SI_fc<-SI_threshold;
    isNS=included & ~isPlus & ~isMinus;
    excluded=~included;

    N_Excluded(m)=sum(excluded);
    N_NonSpecific(m)=sum(isNS);
    N_CSminus(m)=sum(isMinus);
    N_CSplus(m)=sum(isPlus);

    N_REM_NonSpecific(m)=sum(isNS & REM);
    N_REM_CSminus(m)=sum(isMinus & REM);
    N_REM_CSplus(m)=sum(isPlus & REM);

    P_REM_NonSpecific(m)=safediv(N_REM_NonSpecific(m),N_NonSpecific(m));
    P_REM_CSminus(m)=safediv(N_REM_CSminus(m),N_CSminus(m));
    P_REM_CSplus(m)=safediv(N_REM_CSplus(m),N_CSplus(m));

    nSel=N_CSminus(m)+N_CSplus(m);
    nRemSel=N_REM_CSminus(m)+N_REM_CSplus(m);
    Wake_CSplusFraction(m)=safediv(N_CSplus(m),nSel);
    REM_CSplusFraction(m)=safediv(N_REM_CSplus(m),nRemSel);

    ROI=(1:nROI)';
    FC_Class=strings(nROI,1);
    FC_Class(:)="Excluded";
    FC_Class(isNS)="NonSpecific";
    FC_Class(isMinus)="CSminus";
    FC_Class(isPlus)="CSplus";

    T=table(repmat(MouseID(m),nROI,1),ROI,FC_Class,included, ...
        CSplus_resp,CSminus_resp,SI_fc,REM, ...
        'VariableNames',{'MouseID','ROI','FC_Class','Included_Main60', ...
        'CSplus_Response','CSminus_Response','SI','REM_Recruited_C'});
    AllBoutons=[AllBoutons;T]; %#ok<AGROW>

    classes=["Excluded";"NonSpecific";"CSminus";"CSplus"];
    nw=[N_Excluded(m);N_NonSpecific(m);N_CSminus(m);N_CSplus(m)];
    nr=[sum(excluded & REM);N_REM_NonSpecific(m);N_REM_CSminus(m);N_REM_CSplus(m)];
    pr=nr./nw;
    Tc=table(repmat(MouseID(m),4,1),classes,nw,nr,pr, ...
        'VariableNames',{'MouseID','FC_Class','N_Wake','N_REM_Recruited','P_REM'});
    AllClassCounts=[AllClassCounts;Tc]; %#ok<AGROW>

    % FIXED sensitivity analysis
    for c=1:nCuts
        pct=sensitivityPercentiles(c);
        t=prctile(maxResp,pct);
        inc=maxResp>t;
        ip=inc & SI_fc>SI_threshold;
        im=inc & SI_fc<-SI_threshold;

        Sens_Nplus(m,c)=sum(ip);
        Sens_Nminus(m,c)=sum(im);
        Sens_Pplus(m,c)=safediv(sum(ip & REM),sum(ip));
        Sens_Pminus(m,c)=safediv(sum(im & REM),sum(im));
        Sens_Delta(m,c)=Sens_Pplus(m,c)-Sens_Pminus(m,c);
    end
end

%% INCLUDED FRACTION SUMMARY
N_Included = N_NonSpecific + N_CSminus + N_CSplus;
P_Included = N_Included ./ N_Total;
totalRecorded = sum(N_Total);
totalIncluded = sum(N_Included);
pctIncluded = 100*totalIncluded/totalRecorded;

%% MOUSE-LEVEL STATS
valid=isfinite(P_REM_CSminus)&isfinite(P_REM_CSplus);
delta=P_REM_CSplus(valid)-P_REM_CSminus(valid);
pSignFlip=exact_signflip(delta);
pSignedRank=NaN;
if sum(valid)>=2, pSignedRank=signrank(P_REM_CSplus(valid),P_REM_CSminus(valid)); end
nPositive=sum(delta>0);

validE=isfinite(Wake_CSplusFraction)&isfinite(REM_CSplusFraction);
enrich=REM_CSplusFraction(validE)-Wake_CSplusFraction(validE);
pEnrich=exact_signflip(enrich);

%% GLMM FIGURE 2
T3=AllBoutons(AllBoutons.FC_Class~="Excluded",:);
T3.MouseID=categorical(T3.MouseID);
T3.FC_Class=categorical(T3.FC_Class,["NonSpecific","CSminus","CSplus"]);
T3.REM_Recruited_C=double(T3.REM_Recruited_C);

pGlobal=NaN; pRaw=[NaN NaN NaN]; pHolm=[NaN NaN NaN]; glme3=[];
try
    glme3=fitglme(T3,'REM_Recruited_C ~ FC_Class + (1|MouseID)', ...
        'Distribution','Binomial','Link','logit','FitMethod','Laplace');
    nm=string(glme3.CoefficientNames);
    iM=find(contains(nm,"CSminus"),1);
    iP=find(contains(nm,"CSplus"),1);
    H=zeros(2,numel(nm)); H(1,iM)=1; H(2,iP)=1;
    pGlobal=coefTest(glme3,H);
    ct=glme3.Coefficients;
    pRaw(1)=ct.pValue(iM);                 % NS vs CS-
    pRaw(2)=ct.pValue(iP);                 % NS vs CS+
    L=zeros(1,numel(nm)); L(iP)=1; L(iM)=-1;
    pRaw(3)=coefTest(glme3,L);             % CS- vs CS+
    pHolm=holm_adjust(pRaw);
catch ME
    warning('V18c:GLMM3ClassFailed','3-class GLMM failed: %s',ME.message);
end

%% CENTRAL GLMM FIGURE 3
Ts=AllBoutons(AllBoutons.FC_Class=="CSminus"|AllBoutons.FC_Class=="CSplus",:);
Ts.MouseID=categorical(Ts.MouseID);
Ts.Valence=categorical(Ts.FC_Class,["CSminus","CSplus"]);
Ts.REM_Recruited_C=double(Ts.REM_Recruited_C);

OR=NaN; lo=NaN; hi=NaN; pGLMM=NaN; glmeSel=[];
try
    glmeSel=fitglme(Ts,'REM_Recruited_C ~ Valence + (1|MouseID)', ...
        'Distribution','Binomial','Link','logit','FitMethod','Laplace');
    nm=string(glmeSel.CoefficientNames);
    iv=find(contains(nm,"CSplus"),1);
    ct=glmeSel.Coefficients;
    CI=coefCI(glmeSel);
    OR=exp(ct.Estimate(iv));
    lo=exp(CI(iv,1)); hi=exp(CI(iv,2));
    pGLMM=ct.pValue(iv);
catch ME
    warning('V18c:GLMMCSFailed','CS-/CS+ GLMM failed: %s',ME.message);
end

%% OUTPUT FOLDER
outDir=uigetdir(pathList{1},'Choose folder to save V18c outputs');
if isequal(outDir,0), outDir=pathList{1}; end

%% FIGURE 1 - POOLED INCLUDED COMPOSITION
% NOTE: excluded boutons deliberately not shown as "inactive".
f1=figure('Color','w','Position',[100 100 900 720]);
counts=[sum(N_NonSpecific) sum(N_CSminus) sum(N_CSplus)];
nIncluded=sum(counts);
pct=100*counts/nIncluded;
labs={sprintf('Non-specific\n%d (%.1f%%)',counts(1),pct(1)), ...
      sprintf('CS-\n%d (%.1f%%)',counts(2),pct(2)), ...
      sprintf('CS+\n%d (%.1f%%)',counts(3),pct(3))};
h=pie(counts,labs);
cols=[.62 .62 .62;.38 .55 .70;.78 .38 .38];
ph=h(1:2:end);
for k=1:numel(ph), ph(k).FaceColor=cols(k,:); ph(k).EdgeColor='w'; end
title(sprintf(['FC composition among included boutons | N = %d mice | ' ...
    'n = %d/%d boutons included (%.1f%%%%)'], ...
    nMice,totalIncluded,totalRecorded,pctIncluded),'FontWeight','normal');
exportgraphics(f1,fullfile(outDir,'01_V18c_Wake_composition_included.jpg'),'Resolution',300);

%% FIGURE 2 - 3 CLASSES
f2=figure('Color','w','Position',[100 100 850 700]); hold on;
Y=[P_REM_NonSpecific P_REM_CSminus P_REM_CSplus];
boxplot(Y,'Labels',{'Non-specific','CS-','CS+'},'Widths',.45,'Symbol','');
for m=1:nMice
    plot(1:3,Y(m,:),'-','Color',[.75 .75 .75],'LineWidth',.8);
    scatter(1:3,Y(m,:),45,'k','filled');
end
ylabel('P(robust REM recruitment | FC class)');
ylim([0 min(1,max(.55,max(Y(:),[],'omitnan')+.18))]);
box off; set(gca,'FontSize',12,'LineWidth',1);
title(sprintf('REM recruitment by FC class | GLMM global p = %s',fmtp(pGlobal)), ...
    'FontWeight','normal');
yl=ylim;
text(3.28,yl(2)*.97,sprintf(['Holm p\nNS vs CS-: %s\nNS vs CS+: %s\nCS- vs CS+: %s'], ...
    fmtp(pHolm(1)),fmtp(pHolm(2)),fmtp(pHolm(3))), ...
    'HorizontalAlignment','right','VerticalAlignment','top','FontSize',9);
exportgraphics(f2,fullfile(outDir,'02_V18c_REM_recruitment_3classes.jpg'),'Resolution',300);

%% FIGURE 3 - CENTRAL
f3=figure('Color','w','Position',[100 100 740 700]); hold on;
Yc=[P_REM_CSminus P_REM_CSplus];
boxplot(Yc,'Labels',{'CS-','CS+'},'Widths',.5,'Symbol','');
for m=1:nMice
    if all(isfinite(Yc(m,:)))
        plot([1 2],Yc(m,:),'-','Color',[.65 .65 .65],'LineWidth',1.2);
        scatter([1 2],Yc(m,:),55,'k','filled');
    end
end
ylabel('P(robust REM recruitment)');
ylim([0 min(1,max(.50,max(Yc(:),[],'omitnan')+.18))]);
box off; set(gca,'FontSize',13,'LineWidth',1);
title({sprintf('CS+ vs CS- REM recruitment | OR = %.2f [%.2f-%.2f], GLMM p = %s', ...
    OR,lo,hi,fmtp(pGLMM)), ...
    sprintf('%d/%d mice CS+ > CS- | exact sign-flip p = %s', ...
    nPositive,sum(valid),fmtp(pSignFlip))},'FontWeight','normal');
exportgraphics(f3,fullfile(outDir,'03_V18c_CENTRAL_CSminus_vs_CSplus.jpg'),'Resolution',300);

%% FIGURE 4 - MEAN FATE
f4=figure('Color','w','Position',[100 100 760 650]);
mp=mean(P_REM_CSplus,'omitnan'); mm=mean(P_REM_CSminus,'omitnan');
F=[1-mm mm;1-mp mp];
b=bar(F,'stacked','BarWidth',.62);
b(1).FaceColor=[.82 .82 .82]; b(2).FaceColor=[.30 .30 .30];
set(gca,'XTick',1:2,'XTickLabel',{'CS-','CS+'});
ylabel('Mean fraction of boutons'); ylim([0 1]); box off;
legend({'Not recruited','Recruited in REM'},'Location','eastoutside');
title(sprintf('Mean fate across N = %d mice',nMice),'FontWeight','normal');
text(1,1-mm/2,sprintf('%.1f%%',100*mm),'HorizontalAlignment','center','Color','w','FontWeight','bold');
text(2,1-mp/2,sprintf('%.1f%%',100*mp),'HorizontalAlignment','center','Color','w','FontWeight','bold');
exportgraphics(f4,fullfile(outDir,'04_V18c_mean_fate.jpg'),'Resolution',300);

%% FIGURE 5 - CS+ ENRICHMENT
f5=figure('Color','w','Position',[100 100 760 700]); hold on;
Ye=[Wake_CSplusFraction REM_CSplusFraction];
boxplot(Ye,'Labels',{'Wake selective','REM-recruited selective'},'Widths',.5,'Symbol','');
for m=1:nMice
    if all(isfinite(Ye(m,:)))
        plot([1 2],Ye(m,:),'-','Color',[.65 .65 .65],'LineWidth',1.2);
        scatter([1 2],Ye(m,:),55,'k','filled');
    end
end
ylabel('Fraction CS+ among selective boutons'); ylim([0 1]); box off;
set(gca,'FontSize',13,'LineWidth',1);
title(sprintf('CS+ enrichment | %d/%d mice increase | exact sign-flip p = %s', ...
    sum(enrich>0),numel(enrich),fmtp(pEnrich)),'FontWeight','normal');
exportgraphics(f5,fullfile(outDir,'05_V18c_CSplus_enrichment.jpg'),'Resolution',300);


%% =========================================================
% NEW ANALYSIS - DOES CS+ IDENTITY PREDICT REM RECRUITMENT
% INDEPENDENTLY OF FC RESPONSE MAGNITUDE?
%% =========================================================
% Preferred-cue response magnitude:
%   CS+ boutons -> CSplus_Response
%   CS- boutons -> CSminus_Response
%
% To account for between-mouse scaling differences, preferred response
% magnitude is z-scored WITHIN MOUSE among selective boutons.
%
% Primary adjusted model:
%   REM_Recruited_C ~ Valence + PreferredResponse_z + (1|MouseID)
%
% This asks whether CS+ identity predicts robust REM recruitment after
% controlling for how strongly the bouton responded during FC.

Tadj = AllBoutons(AllBoutons.FC_Class=="CSminus" | AllBoutons.FC_Class=="CSplus",:);
Tadj.PreferredResponse = nan(height(Tadj),1);

isM = Tadj.FC_Class=="CSminus";
isP = Tadj.FC_Class=="CSplus";
Tadj.PreferredResponse(isM) = Tadj.CSminus_Response(isM);
Tadj.PreferredResponse(isP) = Tadj.CSplus_Response(isP);

% within-mouse z-score
Tadj.PreferredResponse_z = nan(height(Tadj),1);
uMouse = unique(Tadj.MouseID);
for uu = 1:numel(uMouse)
    id = Tadj.MouseID==uMouse(uu);
    x = Tadj.PreferredResponse(id);
    mu = mean(x,'omitnan');
    sd = std(x,[],'omitnan');
    if sd>0 && isfinite(sd)
        Tadj.PreferredResponse_z(id) = (x-mu)./sd;
    else
        Tadj.PreferredResponse_z(id) = 0;
    end
end

Tadj.MouseID = categorical(Tadj.MouseID);
Tadj.Valence = categorical(Tadj.FC_Class,["CSminus","CSplus"]);
Tadj.REM_Recruited_C = double(Tadj.REM_Recruited_C);

glmeAdjusted = [];
Adj_OR_CSplus_vs_CSminus = NaN;
Adj_OR_CI95_Low = NaN;
Adj_OR_CI95_High = NaN;
Adj_P_CSplus_vs_CSminus = NaN;
Adj_OR_ResponsePerSD = NaN;
Adj_Response_CI95_Low = NaN;
Adj_Response_CI95_High = NaN;
Adj_P_Response = NaN;

try
    glmeAdjusted = fitglme(Tadj, ...
        'REM_Recruited_C ~ Valence + PreferredResponse_z + (1|MouseID)', ...
        'Distribution','Binomial','Link','logit','FitMethod','Laplace');

    nmA = string(glmeAdjusted.CoefficientNames);
    iValA = find(contains(nmA,"CSplus"),1);
    iRespA = find(nmA=="PreferredResponse_z",1);

    ctA = glmeAdjusted.Coefficients;
    CIA = coefCI(glmeAdjusted);

    if ~isempty(iValA)
        Adj_OR_CSplus_vs_CSminus = exp(ctA.Estimate(iValA));
        Adj_OR_CI95_Low = exp(CIA(iValA,1));
        Adj_OR_CI95_High = exp(CIA(iValA,2));
        Adj_P_CSplus_vs_CSminus = ctA.pValue(iValA);
    end

    if ~isempty(iRespA)
        Adj_OR_ResponsePerSD = exp(ctA.Estimate(iRespA));
        Adj_Response_CI95_Low = exp(CIA(iRespA,1));
        Adj_Response_CI95_High = exp(CIA(iRespA,2));
        Adj_P_Response = ctA.pValue(iRespA);
    end
catch ME
    warning('V19:AdjustedGLMMFailed','Adjusted GLMM failed: %s',ME.message);
end

% Descriptive visualization using fixed tertiles of FC preferred response
% pooled after within-mouse z-scoring. This is visualization only;
% inference remains the continuous GLMM above.
qEdges = quantile(Tadj.PreferredResponse_z,[0 1/3 2/3 1]);
% protect against duplicate edges
qEdges(1) = -Inf;
qEdges(end) = Inf;

RespBin = discretize(Tadj.PreferredResponse_z,qEdges, ...
    'categorical',{'Low','Medium','High'});

binNames = ["Low","Medium","High"];
PbinMinus = nan(3,1);
PbinPlus = nan(3,1);
NbinMinus = zeros(3,1);
NbinPlus = zeros(3,1);

for bb = 1:3
    im = (Tadj.FC_Class=="CSminus") & string(RespBin)==binNames(bb);
    ip = (Tadj.FC_Class=="CSplus") & string(RespBin)==binNames(bb);

    NbinMinus(bb)=sum(im);
    NbinPlus(bb)=sum(ip);

    if NbinMinus(bb)>0
        PbinMinus(bb)=mean(Tadj.REM_Recruited_C(im));
    end
    if NbinPlus(bb)>0
        PbinPlus(bb)=mean(Tadj.REM_Recruited_C(ip));
    end
end

% ---------------------------------------------------------
% Nature-style visualization of the ADJUSTED GLMM:
% model-predicted REM recruitment probability across continuous
% within-mouse standardized FC response strength.
% The inferential model is unchanged.
% ---------------------------------------------------------
xGrid = linspace(-2,2,161)';

% Use a reference mouse only to construct the prediction table, but obtain
% population-level fixed-effect predictions by setting Conditional=false.
refMouse = Tadj.MouseID(1);

PredMinus = table( ...
    repmat(refMouse,numel(xGrid),1), ...
    categorical(repmat("CSminus",numel(xGrid),1),["CSminus","CSplus"]), ...
    xGrid, ...
    'VariableNames',{'MouseID','Valence','PreferredResponse_z'});

PredPlus = table( ...
    repmat(refMouse,numel(xGrid),1), ...
    categorical(repmat("CSplus",numel(xGrid),1),["CSminus","CSplus"]), ...
    xGrid, ...
    'VariableNames',{'MouseID','Valence','PreferredResponse_z'});

% Population-level predictions from the fixed effects
yMinus = predict(glmeAdjusted,PredMinus,'Conditional',false);
yPlus  = predict(glmeAdjusted,PredPlus, 'Conditional',false);

f7 = figure('Color','w','Position',[100 100 820 700]);
hold on;

% Model-predicted curves only (no confidence bands in the main figure)
hM = plot(xGrid,yMinus,'LineWidth',2.8,'Color',[0.38 0.55 0.70]);
hP = plot(xGrid,yPlus,'LineWidth',2.8,'Color',[0.78 0.38 0.38]);

xlabel('Preferred FC response strength (within-mouse z-score)');
ylabel('Predicted probability of robust REM recruitment');

xlim([-2 2]);
yMax = max([yMinus;yPlus],[],'omitnan');
ylim([0 min(1,max(0.35,yMax+0.05))]);

box off;
set(gca,'FontSize',13,'LineWidth',1,'TickDir','out');

legend([hM hP],{'CS-','CS+'},'Location','northwest','Box','off');

% Keep statistics compact and separate from the title
title('REM recruitment depends on FC response strength and CS identity', ...
    'FontWeight','normal');

statTxt = sprintf([ ...
    'CS+ vs CS-: adjusted OR %.2f [95%% CI %.2f-%.2f], p = %s\n' ...
    'FC response strength: OR %.2f per SD [%.2f-%.2f], p = %s'], ...
    Adj_OR_CSplus_vs_CSminus,Adj_OR_CI95_Low,Adj_OR_CI95_High,fmtp(Adj_P_CSplus_vs_CSminus), ...
    Adj_OR_ResponsePerSD,Adj_Response_CI95_Low,Adj_Response_CI95_High,fmtp(Adj_P_Response));

yl = ylim;
text(-1.92,yl(2)*0.97,statTxt, ...
    'HorizontalAlignment','left','VerticalAlignment','top','FontSize',10);

exportgraphics(f7,fullfile(outDir,'07_V19c_adjusted_for_FC_response_strength_NO_BANDS.jpg'),'Resolution',300);

AdjustedGLMM = table( ...
    Adj_OR_CSplus_vs_CSminus,Adj_OR_CI95_Low,Adj_OR_CI95_High,Adj_P_CSplus_vs_CSminus, ...
    Adj_OR_ResponsePerSD,Adj_Response_CI95_Low,Adj_Response_CI95_High,Adj_P_Response, ...
    'VariableNames',{ ...
    'Adjusted_OR_CSplus_vs_CSminus','Adjusted_OR_CI95_Low','Adjusted_OR_CI95_High','Adjusted_P_CSplus_vs_CSminus', ...
    'OR_PreferredResponse_perSD','Response_OR_CI95_Low','Response_OR_CI95_High','P_PreferredResponse'});

writetable(AdjustedGLMM,fullfile(outDir,'V19_AdjustedGLMM.csv'));

RespBinSummary = table(binNames',NbinMinus,NbinPlus,PbinMinus,PbinPlus, ...
    'VariableNames',{'ResponseBin','N_CSminus','N_CSplus','P_REM_CSminus','P_REM_CSplus'});
writetable(RespBinSummary,fullfile(outDir,'V19_ResponseBinSummary.csv'));

fprintf('\nADJUSTED FOR FC RESPONSE MAGNITUDE:\n');
fprintf('  CS+ vs CS- adjusted OR = %.3f [%.3f-%.3f], p=%s\n', ...
    Adj_OR_CSplus_vs_CSminus,Adj_OR_CI95_Low,Adj_OR_CI95_High,fmtp(Adj_P_CSplus_vs_CSminus));
fprintf('  Preferred FC response OR per SD = %.3f [%.3f-%.3f], p=%s\n', ...
    Adj_OR_ResponsePerSD,Adj_Response_CI95_Low,Adj_Response_CI95_High,fmtp(Adj_P_Response));


%% FIGURE 6 - SENSITIVITY TO INCLUSION CUTOFF
% This is a robustness analysis, not a cutoff-selection figure.
f6=figure('Color','w','Position',[100 100 950 700]); hold on;
for m=1:nMice
    plot(sensitivityPercentiles,Sens_Delta(m,:),'-o','Color',[.70 .70 .70], ...
        'MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',1);
end
plot(sensitivityPercentiles,mean(Sens_Delta,1,'omitnan'),'-o', ...
    'Color','k','MarkerFaceColor','k','LineWidth',2.5,'MarkerSize',7);
yline(0,'k--','LineWidth',1);
xline(mainActivityPercentile,':','Main 60%','LabelVerticalAlignment','bottom');
xlabel('Activity inclusion percentile');
ylabel('\DeltaP = P(REM | CS+) - P(REM | CS-)');
box off; set(gca,'FontSize',12,'LineWidth',1);
title('Sensitivity of the CS+ vs CS- effect to the FC inclusion threshold', ...
    'FontWeight','normal');
exportgraphics(f6,fullfile(outDir,'06_V18c_threshold_sensitivity.jpg'),'Resolution',300);

%% TABLES
MouseSummary=table(MouseID,N_Total,N_Included,P_Included,N_Excluded,N_NonSpecific,N_CSminus,N_CSplus, ...
    N_REM_NonSpecific,N_REM_CSminus,N_REM_CSplus, ...
    P_REM_NonSpecific,P_REM_CSminus,P_REM_CSplus, ...
    Wake_CSplusFraction,REM_CSplusFraction);

Pairwise=table(["NonSpecific_vs_CSminus";"NonSpecific_vs_CSplus";"CSminus_vs_CSplus"], ...
    pRaw(:),pHolm(:),'VariableNames',{'Comparison','P_GLMM_raw','P_Holm'});

SensRows=table;
for m=1:nMice
    tmp=table(repmat(MouseID(m),nCuts,1),sensitivityPercentiles(:), ...
        Sens_Nminus(m,:)',Sens_Nplus(m,:)',Sens_Pminus(m,:)',Sens_Pplus(m,:)',Sens_Delta(m,:)', ...
        'VariableNames',{'MouseID','ActivityPercentile','N_CSminus','N_CSplus', ...
        'P_REM_CSminus','P_REM_CSplus','DeltaP'});
    SensRows=[SensRows;tmp]; %#ok<AGROW>
end

Stats=table(pGlobal,OR,lo,hi,pGLMM,pSignedRank,pSignFlip,nPositive,sum(valid),pEnrich, ...
    'VariableNames',{'P_GLMM_3Class_Global','OR_CSplus_vs_CSminus','OR_CI95_Low', ...
    'OR_CI95_High','P_GLMM_CSplus_vs_CSminus','P_SignedRank_Mouse', ...
    'P_ExactSignFlip_Mouse','N_Mice_CSplusGreater','N_MiceValid','P_Enrichment_SignFlip'});

writetable(MouseSummary,fullfile(outDir,'V18c_MouseSummary.csv'));
writetable(AllClassCounts,fullfile(outDir,'V18c_ClassCounts.csv'));
writetable(AllBoutons,fullfile(outDir,'V18c_BoutonLevel.csv'));
writetable(Pairwise,fullfile(outDir,'V18c_GLMM_Pairwise.csv'));
writetable(SensRows,fullfile(outDir,'V18c_ThresholdSensitivity.csv'));
writetable(Stats,fullfile(outDir,'V18c_GroupStats.csv'));

save(fullfile(outDir,'V18c_GroupWorkspace.mat'));

%% PRINT
fprintf('\n============================================================\n');
fprintf('V18c MAIN ANALYSIS\n');
fprintf('Main FC inclusion filter: > %dth percentile within mouse\n',mainActivityPercentile);
fprintf('IMPORTANT: excluded boutons are NOT called biologically inactive.\n');
fprintf('REM Definition C: z>=2.5 for >=3 consecutive frames (~1 s)\n');
fprintf('\nTotal recorded: N=%d mice, n=%d boutons\n',nMice,sum(N_Total));
fprintf('Main included: n=%d/%d boutons (%.1f%%%%)\n',totalIncluded,totalRecorded,pctIncluded);
fprintf('  Non-specific: %d\n',sum(N_NonSpecific));
fprintf('  CS-: %d\n',sum(N_CSminus));
fprintf('  CS+: %d\n',sum(N_CSplus));
fprintf('\nCENTRAL: OR=%.3f [%.3f-%.3f], GLMM p=%s\n',OR,lo,hi,fmtp(pGLMM));
fprintf('%d/%d mice CS+>CS-, exact sign-flip p=%s\n',nPositive,sum(valid),fmtp(pSignFlip));
fprintf('\nSensitivity DeltaP rows saved in V18c_ThresholdSensitivity.csv\n');
fprintf('============================================================\n');

%% LOCAL FUNCTIONS
function y=safediv(a,b)
if b==0, y=NaN; else, y=a/b; end
end

function p=exact_signflip(d)
d=d(isfinite(d)); d=d(d~=0);
if isempty(d), p=NaN; return; end
n=numel(d); obs=mean(d);
sg=dec2bin(0:(2^n-1))-'0'; sg(sg==0)=-1;
pm=mean(sg.*d(:)',2);
p=mean(abs(pm)>=abs(obs)-1e-12);
end

function out=holm_adjust(p)
p=p(:)'; out=nan(size(p)); ok=isfinite(p); pv=p(ok);
if isempty(pv), return; end
[ps,ord]=sort(pv); m=numel(ps); a=zeros(1,m);
for i=1:m, a(i)=min(1,(m-i+1)*ps(i)); end
for i=2:m, a(i)=max(a(i),a(i-1)); end
tmp=nan(1,m); tmp(ord)=a; out(ok)=tmp;
end

function s=fmtp(p)
if ~isfinite(p), s='NA';
elseif p<.001, s=sprintf('%.2g',p);
else, s=sprintf('%.3f',p);
end
end
