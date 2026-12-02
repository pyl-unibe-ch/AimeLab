%% Fig1G_REM_Active_vs_Suppressed.m
% Standalone companion analysis for Fig. 1 (FC/post-learning session only).
%
% PURPOSE
%   Split BLA->PFC boutons into the SAME two classes used by Fig1_MainAnalysis_v13:
%     1) Sustained REM-escape boutons
%     2) REM-suppressed boutons (complement)
%   Then quantify, for each class, median bouton raw DeltaF/F in Wake/NREM/REM.
%
% IMPORTANT
%   Classification and activity measurement are performed INSIDE each
%   duration-matched resampling replicate. Final biological N = mouse.
%   Mouse-level values = median across 500 matched replicates.
%
% Sustained REM escape definition (identical to v13):
%   REM raw DFF >= max(Wake P95, NREM P95) for >=3 consecutive frames,
%   respecting REM-bout boundaries.
%
% Outputs: two manuscript-style panels, CSVs, and mouse-level statistics.

clear; clc; close all;

%% PARAMETERS
rootDir = uigetdir(fileparts(mfilename('fullpath')), 'Select Figure 1 data folder (containing MA* folders)');
if isequal(rootDir,0), error('No data folder selected.'); end
outDir = fullfile(rootDir,'Fig1_REM_Sustained_vs_Suppressed_v1');
if ~exist(outDir,'dir'), mkdir(outDir); end

session = 'FC';
fps = 3;
nMatchReps = 500;
rngSeed = 18;
minFrames = 3;
stateCodes = [1 2 4];
stateNames = {'Wake','NREM','REM'};
rng(rngSeed,'twister');

%% DISCOVER MICE
D = dir(fullfile(rootDir,'MA*')); D = D([D.isdir]);
mouseNames = sort({D.name});
if isempty(mouseNames), error('No MA* mouse folders found under %s',rootDir); end

Summary = table();
Replicates = table();

fprintf('\n=== Sustained REM-escape vs REM-suppressed: %s ===\n',session);

for im = 1:numel(mouseNames)
    mouse = mouseNames{im};
    dffFile = fullfile(rootDir,mouse,session,'DFF.mat');
    hypFile = fullfile(rootDir,mouse,session,'Hypnogram.mat');
    if ~exist(dffFile,'file') || ~exist(hypFile,'file')
        fprintf('SKIP %s: FC DFF/Hypnogram missing.\n',mouse); continue;
    end

    [DFF,hyp] = loadSessionDataLocal(dffFile,hypFile);
    counts = arrayfun(@(c)sum(hyp==c),stateCodes);
    if any(counts<=0), fprintf('SKIP %s: at least one state absent.\n',mouse); continue; end
    targetFrames = min(counts);
    nBoutons = size(DFF,2);

    % rows=reps, cols=Wake/NREM/REM
    sustainedVals = nan(nMatchReps,3);
    suppressedVals = nan(nMatchReps,3);
    fracSustained = nan(nMatchReps,1);
    nSustained = nan(nMatchReps,1);

    for r = 1:nMatchReps
        segW = sampleStateSegmentsLocal(hyp,1,targetFrames);
        segN = sampleStateSegmentsLocal(hyp,2,targetFrames);
        segR = sampleStateSegmentsLocal(hyp,4,targetFrames);
        idxW = segmentsToIndicesLocal(segW);
        idxN = segmentsToIndicesLocal(segN);
        idxR = segmentsToIndicesLocal(segR);
        idx = {idxW,idxN,idxR};

        % SAME v13 threshold/classification.
        p95W = percentileColumnsLocal(DFF(idxW,:),95);
        p95N = percentileColumnsLocal(DFF(idxN,:),95);
        nonREM_P95max = max([p95W; p95N],[],1);
        sustained = sustainedAboveThresholdLocal(DFF,segR,nonREM_P95max,minFrames);
        suppressed = ~sustained;

        fracSustained(r) = mean(sustained);
        nSustained(r) = sum(sustained);

        % Per-bouton state activity in the SAME matched frames, then median
        % across boutons belonging to that replicate-specific class.
        for s = 1:3
            boutonMean = mean(DFF(idx{s},:),1,'omitnan');
            if any(sustained)
                sustainedVals(r,s) = median(boutonMean(sustained),'omitnan');
            end
            if any(suppressed)
                suppressedVals(r,s) = median(boutonMean(suppressed),'omitnan');
            end
        end

        % Optional replicate table for QC/transparency.
        rr = table({mouse},r,targetFrames,fracSustained(r),nSustained(r),nBoutons, ...
            sustainedVals(r,1),sustainedVals(r,2),sustainedVals(r,3), ...
            suppressedVals(r,1),suppressedVals(r,2),suppressedVals(r,3), ...
            'VariableNames',{'Mouse','Replicate','MatchedFrames','FractionSustained', ...
            'NSustained','NBoutons','Sustained_Wake','Sustained_NREM','Sustained_REM', ...
            'Suppressed_Wake','Suppressed_NREM','Suppressed_REM'});
        Replicates = [Replicates; rr]; %#ok<AGROW>
    end

    % Final mouse-level summaries = median across matched replicates.
    row = table({mouse},nBoutons,targetFrames,targetFrames/fps, ...
        median(fracSustained,'omitnan'),median(nSustained,'omitnan'), ...
        median(sustainedVals(:,1),'omitnan'),median(sustainedVals(:,2),'omitnan'),median(sustainedVals(:,3),'omitnan'), ...
        median(suppressedVals(:,1),'omitnan'),median(suppressedVals(:,2),'omitnan'),median(suppressedVals(:,3),'omitnan'), ...
        'VariableNames',{'Mouse','NBoutons','MatchedFrames','MatchedDurationSec', ...
        'FractionSustained','MedianNSustained','Sustained_Wake','Sustained_NREM','Sustained_REM', ...
        'Suppressed_Wake','Suppressed_NREM','Suppressed_REM'});
    Summary = [Summary; row]; %#ok<AGROW>

    fprintf('%s: sustained median %.1f%% | W/N/R sustained = %.3f %.3f %.3f | suppressed = %.3f %.3f %.3f\n', ...
        mouse,100*row.FractionSustained,row.Sustained_Wake,row.Sustained_NREM,row.Sustained_REM, ...
        row.Suppressed_Wake,row.Suppressed_NREM,row.Suppressed_REM);
end

if isempty(Summary), error('No valid mice analyzed.'); end

%% MATRICES + MOUSE-LEVEL STATS
XS = [Summary.Sustained_Wake Summary.Sustained_NREM Summary.Sustained_REM];
XP = [Summary.Suppressed_Wake Summary.Suppressed_NREM Summary.Suppressed_REM];

statsS = computeStats(XS);
statsP = computeStats(XP);

%% EXPORT CSV
writetable(Summary,fullfile(outDir,'MouseLevel_REM_Sustained_vs_Suppressed.csv'));
writetable(Replicates,fullfile(outDir,'MatchedReplicates_QC.csv'));

GraphPadS = table(Summary.Mouse,XS(:,1),XS(:,2),XS(:,3),'VariableNames',{'Mouse','Wake','NREM','REM'});
GraphPadP = table(Summary.Mouse,XP(:,1),XP(:,2),XP(:,3),'VariableNames',{'Mouse','Wake','NREM','REM'});
writetable(GraphPadS,fullfile(outDir,'GraphPad_Sustained_REM_escape.csv'));
writetable(GraphPadP,fullfile(outDir,'GraphPad_REM_suppressed.csv'));

%% STATS TXT
fid = fopen(fullfile(outDir,'MouseLevel_Stats.txt'),'w');
fprintf(fid,'Fig1 REM sustained vs suppressed - FC/post-learning\n');
fprintf(fid,'Biological N = %d mice\n',height(Summary));
fprintf(fid,'500 duration-matched resampling iterations, seed 18.\n');
fprintf(fid,'Classification: REM DFF >= max(Wake P95,NREM P95) for >=3 consecutive REM frames.\n');
fprintf(fid,'Classification and activity quantification performed within each matched replicate; final mouse value = median across replicates.\n\n');
writeStats(fid,'SUSTAINED REM-ESCAPE',statsS);
writeStats(fid,'REM-SUPPRESSED',statsP);
fclose(fid);

%% FIGURE: TWO PANELS
f = figure('Color','w','Position',[100 100 850 390]);
ax1 = subplot(1,2,1); plotPanel(ax1,XS,'Sustained REM-escape',statsS);
ax2 = subplot(1,2,2); plotPanel(ax2,XP,'REM-suppressed',statsP);
sgtitle(sprintf('Post-learning BLA->PFC bouton activity (N=%d mice)',height(Summary)),'FontWeight','bold');
print(f,fullfile(outDir,'Fig1_Sustained_vs_Suppressed.png'),'-dpng','-r600');
savefig(f,fullfile(outDir,'Fig1_Sustained_vs_Suppressed.fig'));

% Also export panels separately for Illustrator.
f1=figure('Color','w','Position',[100 100 400 390]); plotPanel(gca,XS,'Sustained REM-escape',statsS);
print(f1,fullfile(outDir,'Panel_Sustained_REM_escape.png'),'-dpng','-r1200'); savefig(f1,fullfile(outDir,'Panel_Sustained_REM_escape.fig')); close(f1);
f2=figure('Color','w','Position',[100 100 400 390]); plotPanel(gca,XP,'REM-suppressed',statsP);
print(f2,fullfile(outDir,'Panel_REM_suppressed.png'),'-dpng','-r1200'); savefig(f2,fullfile(outDir,'Panel_REM_suppressed.fig')); close(f2);

fprintf('\nDone. Outputs: %s\n',outDir);
fprintf('\n============================================================\n');
fprintf('FULL MOUSE-LEVEL STATISTICS\n');
fprintf('============================================================\n');
printStatsCommandWindow('SUSTAINED REM-ESCAPE',statsS);
printStatsCommandWindow('REM-SUPPRESSED',statsP);


%% =========================== LOCAL FUNCTIONS ===========================
function [DFF,hyp] = loadSessionDataLocal(dffFile,hypFile)
A=load(dffFile); B=load(hypFile);
if isfield(A,'dataArrayEnv'), DFF=double(A.dataArrayEnv);
elseif isfield(A,'DFF'), DFF=double(A.DFF);
else
    fn=fieldnames(A); DFF=[];
    for i=1:numel(fn), x=A.(fn{i}); if isnumeric(x)&&ismatrix(x)&&min(size(x))>1, DFF=double(x); break; end, end
end
if isfield(B,'Hypnogram'), hyp=double(B.Hypnogram(:));
elseif isfield(B,'hypnogram'), hyp=double(B.hypnogram(:));
else
    fn=fieldnames(B); hyp=[];
    for i=1:numel(fn), x=B.(fn{i}); if isnumeric(x)&&isvector(x)&&all(ismember(unique(x(~isnan(x))),[1 2 4])), hyp=double(x(:)); break; end, end
end
if isempty(DFF)||isempty(hyp), error('Could not identify DFF/Hypnogram.'); end
if size(DFF,1)==numel(hyp), elseif size(DFF,2)==numel(hyp), DFF=DFF'; else, error('DFF dimensions do not match hypnogram.'); end
end

function [st,en]=findBoutsLocal(mask)
mask=logical(mask(:)); d=diff([false;mask;false]); st=find(d==1); en=find(d==-1)-1;
end

function segs=sampleStateSegmentsLocal(hyp,code,targetFrames)
[st,en]=findBoutsLocal(hyp==code); lens=en-st+1; order=randperm(numel(st)); remaining=targetFrames; segs=zeros(0,2);
for kk=1:numel(order)
    j=order(kk); L=lens(j); if remaining<=0, break; end
    if L<=remaining, segs(end+1,:)=[st(j) en(j)]; remaining=remaining-L; %#ok<AGROW>
    else, off=randi(L-remaining+1)-1; ss=st(j)+off; segs(end+1,:)=[ss ss+remaining-1]; remaining=0; %#ok<AGROW>
    end
end
if remaining~=0, error('Could not construct matched sample.'); end
segs=sortrows(segs,1);
end

function idx=segmentsToIndicesLocal(segs)
n=sum(segs(:,2)-segs(:,1)+1); idx=zeros(n,1); p=1;
for i=1:size(segs,1), q=segs(i,2)-segs(i,1)+1; idx(p:p+q-1)=(segs(i,1):segs(i,2))'; p=p+q; end
end

function escaped=sustainedAboveThresholdLocal(DFF,segs,threshold,minFrames)
nB=size(DFF,2); escaped=false(1,nB); threshold=threshold(:)';
for i=1:size(segs,1)
    X=DFF(segs(i,1):segs(i,2),:);
    for b=1:nB
        if escaped(b)||~isfinite(threshold(b)), continue; end
        mask=isfinite(X(:,b)) & X(:,b)>=threshold(b); [st,en]=findBoutsLocal(mask);
        if ~isempty(st)&&any((en-st+1)>=minFrames), escaped(b)=true; end
    end
end
end

function q=percentileColumnsLocal(X,pct)
q=nan(1,size(X,2)); for c=1:size(X,2), q(c)=percentileVectorLocal(X(:,c),pct); end
end
function q=percentileVectorLocal(x,pct)
x=x(isfinite(x)); if isempty(x), q=NaN; return; end; x=sort(x); if numel(x)==1, q=x; return; end
pos=1+(pct/100)*(numel(x)-1); lo=floor(pos); hi=ceil(pos); if lo==hi, q=x(lo); else, q=x(lo)+(pos-lo)*(x(hi)-x(lo)); end
end

function S=computeStats(X)
[pOmni,F,df1,df2,epsGG]=rmAnovaGG(X); pairs=[1 2;1 3;2 3]; pRaw=nan(3,1); t=nan(3,1); df=nan(3,1);
for k=1:3, [pRaw(k),t(k),df(k)]=pairedT(X(:,pairs(k,1)),X(:,pairs(k,2))); end
pAdj=holmSidak(pRaw); S=struct('pOmni',pOmni,'F',F,'df1',df1,'df2',df2,'epsilon',epsGG,'pRaw',pRaw,'pAdj',pAdj,'t',t,'df',df);
end

function [p,F,df1GG,df2GG,epsilon]=rmAnovaGG(X)
X=X(all(isfinite(X),2),:); [n,k]=size(X); grand=mean(X(:)); cm=mean(X,1); sm=mean(X,2);
SScond=n*sum((cm-grand).^2); SSsubj=k*sum((sm-grand).^2); SStotal=sum((X(:)-grand).^2); SSerr=SStotal-SScond-SSsubj;
df1=k-1; df2=(n-1)*(k-1); F=(SScond/df1)/(SSerr/df2);
C=eye(k)-ones(k)/k; V=cov(X,0); CSC=C*V*C; den=(k-1)*trace(CSC*CSC);
if den<=0||~isfinite(den), epsilon=1; else, epsilon=(trace(CSC)^2)/den; epsilon=min(1,max(1/(k-1),epsilon)); end
df1GG=epsilon*df1; df2GG=epsilon*df2; z=df2GG/(df2GG+df1GG*F); p=betainc(z,df2GG/2,df1GG/2);
end

function [p,t,df]=pairedT(a,b)
d=b(:)-a(:); d=d(isfinite(d)); n=numel(d); df=n-1; sd=std(d,0); t=mean(d)/(sd/sqrt(n)); x=df/(df+t^2); p=betainc(x,df/2,.5);
end
function pAdj=holmSidak(p)
p=p(:); m=numel(p); [ps,idx]=sort(p); a=nan(m,1); for i=1:m, a(i)=1-(1-ps(i))^(m-i+1); end; for i=2:m, a(i)=max(a(i),a(i-1)); end; a=min(1,a); pAdj=nan(m,1); pAdj(idx)=a;
end

function plotPanel(ax,X,ttl,S)
hold(ax,'on');
% neutral boxplots; mouse pairing in light gray
boxplot(ax,X,'Labels',{'Wake','NREM','REM'},'Symbol','','Widths',0.48,'Colors',[.35 .35 .35]);
for i=1:size(X,1), plot(ax,1:3,X(i,:),'-o','Color',[.68 .68 .68],'LineWidth',1.15,'MarkerSize',5.5,'MarkerFaceColor','w','MarkerEdgeColor',[.25 .25 .25]); end
% state-colored median markers
cols=[.65 .82 .72; .58 .74 .86; .72 .55 .74];
for s=1:3, plot(ax,s,median(X(:,s),'omitnan'),'s','MarkerSize',9,'MarkerFaceColor',cols(s,:),'MarkerEdgeColor',cols(s,:)); end
ylabel(ax,'Median bouton \DeltaF/F'); title(ax,ttl,'FontWeight','bold'); box(ax,'off'); set(ax,'FontSize',10,'LineWidth',1);
% significant Holm-Sidak brackets only
pairs=[1 2;1 3;2 3]; yl=ylim(ax); yr=diff(yl); base=yl(2)+.04*yr; lev=0;
for k=1:3
    if S.pAdj(k)<.05
        lev=lev+1; y=base+(lev-1)*.12*yr; x1=pairs(k,1); x2=pairs(k,2);
        plot(ax,[x1 x1 x2 x2],[y y+.025*yr y+.025*yr y],'k-','LineWidth',1);
        text(ax,mean([x1 x2]),y+.035*yr,starText(S.pAdj(k)),'HorizontalAlignment','center','FontSize',12,'FontWeight','bold');
    end
end
if lev>0, ylim(ax,[yl(1) base+lev*.12*yr+.1*yr]); end
end

function s=starText(p)
if p<.0001, s='****'; elseif p<.001, s='***'; elseif p<.01, s='**'; elseif p<.05, s='*'; else, s='ns'; end
end
function printStatsCommandWindow(name,S)
fprintf('\n%s\n',name);
fprintf('RM-ANOVA (Greenhouse-Geisser): F(%.3f, %.3f)=%.4f, epsilon=%.4f, P=%.8g\n', ...
    S.df1,S.df2,S.F,S.epsilon,S.pOmni);
names={'Wake vs NREM','Wake vs REM','NREM vs REM'};
for k=1:3
    fprintf('%s: paired t(%d)=%.4f | raw P=%.8g | Holm-Sidak adjusted P=%.8g | %s\n', ...
        names{k},S.df(k),S.t(k),S.pRaw(k),S.pAdj(k),starText(S.pAdj(k)));
end
end

function writeStats(fid,name,S)
fprintf(fid,'%s\n',name); fprintf(fid,'RM-ANOVA GG: F(%.3f, %.3f)=%.4f, epsilon=%.4f, P=%.8g\n',S.df1,S.df2,S.F,S.epsilon,S.pOmni);
names={'Wake vs NREM','Wake vs REM','NREM vs REM'};
for k=1:3, fprintf(fid,'%s: paired t(%d)=%.4f, raw P=%.8g, Holm-Sidak P=%.8g\n',names{k},S.df(k),S.t(k),S.pRaw(k),S.pAdj(k)); end
fprintf(fid,'\n');
end
