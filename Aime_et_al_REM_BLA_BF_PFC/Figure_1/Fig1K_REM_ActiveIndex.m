%% Fig1K_REM_ActiveIndex.m
% Reproduces Fig1_MainAnalysis_v13 FC mouse-level Median/P90 REM index.
% Uses raw FC DFF.mat + Hypnogram.mat, not manually entered values.
clear; clc;
rootDir = uigetdir(fileparts(mfilename('fullpath')), 'Select Figure 1 data folder (containing MA* folders)');
if isequal(rootDir,0), error('No data folder selected.'); end
outDir = fullfile(rootDir,'Fig1_PanelK_vsZero');
if ~exist(outDir,'dir'), mkdir(outDir); end
nMatchReps = 500; rngSeed = 18;
rng(rngSeed,'twister');
D = dir(fullfile(rootDir,'MA*')); D = D([D.isdir]);
mouseNames = sort({D.name});
T = table();
for im=1:numel(mouseNames)
    mouse=mouseNames{im};
    dffFile=fullfile(rootDir,mouse,'FC','DFF.mat');
    hypFile=fullfile(rootDir,mouse,'FC','Hypnogram.mat');
    if ~exist(dffFile,'file') || ~exist(hypFile,'file'), continue; end
    [DFF,hyp]=loadDataLocal(dffFile,hypFile);
    counts=[sum(hyp==1),sum(hyp==2),sum(hyp==4)];
    if any(counts==0), continue; end
    target=min(counts);
    medRep=nan(nMatchReps,1); p90Rep=nan(nMatchReps,1);
    for r=1:nMatchReps
        idxW=segmentsToIndicesLocal(sampleSegmentsLocal(hyp,1,target));
        idxN=segmentsToIndicesLocal(sampleSegmentsLocal(hyp,2,target));
        idxR=segmentsToIndicesLocal(sampleSegmentsLocal(hyp,4,target));
        pW=percentileColumnsLocal(DFF(idxW,:),95);
        pN=percentileColumnsLocal(DFF(idxN,:),95);
        pR=percentileColumnsLocal(DFF(idxR,:),95);
        index=pR-max([pW;pN],[],1);
        medRep(r)=median(index,'omitnan');
        p90Rep(r)=percentileVectorLocal(index,90);
    end
    row=table({mouse},size(DFF,2),target,median(medRep,'omitnan'), ...
        median(p90Rep,'omitnan'), 'VariableNames', ...
        {'Mouse','NBoutons','MatchedFrames','MedianIndex','P90Index'});
    T=[T;row]; %#ok<AGROW>
end
if height(T)<3, error('Too few valid FC mice: %d',height(T)); end
writetable(T,fullfile(outDir,'PanelK_MouseLevel.csv'));

% Two-sided tests are default; directional P values are also reported.
[tm,dfm,pm2,pml,pmg]=oneSampleZeroLocal(T.MedianIndex);
[tp,dfp,pp2,ppl,ppg]=oneSampleZeroLocal(T.P90Index);
% Holm-Sidak adjusts the two directional tests as one family.
pAdj=holmSidakLocal([pml;ppg]);

fprintf('\n===== PANEL K: MOUSE-LEVEL VALUES (FC) =====\n');
disp(T);
fprintf('Median vs zero: t(%d)=%.5f | two-sided P=%.9g | one-sided (less than zero) P=%.9g | Holm-Sidak directional P=%.9g\n',dfm,tm,pm2,pml,pAdj(1));
fprintf('P90 vs zero:    t(%d)=%.5f | two-sided P=%.9g | one-sided (greater than zero) P=%.9g | Holm-Sidak directional P=%.9g\n',dfp,tp,pp2,ppg,pAdj(2));

fid=fopen(fullfile(outDir,'PanelK_Statistics.txt'),'w');
fprintf(fid,'FC; biological N=%d mice; 500 matched repetitions; seed=18\n',height(T));
fprintf(fid,'Index per bouton = P95_REM - max(P95_Wake,P95_NREM)\n');
fprintf(fid,'Per replicate median/P90 across boutons; mouse-level median across replicates.\n\n');
fprintf(fid,'Median vs 0: t(%d)=%.8f; two-sided P=%.10g; directional (<0) P=%.10g; Holm-Sidak directional P=%.10g\n',dfm,tm,pm2,pml,pAdj(1));
fprintf(fid,'P90 vs 0: t(%d)=%.8f; two-sided P=%.10g; directional (>0) P=%.10g; Holm-Sidak directional P=%.10g\n',dfp,tp,pp2,ppg,pAdj(2));
fclose(fid);

figure('Color','w','Position',[100 100 420 390]); hold on;
for i=1:height(T)
    plot([1 2],[T.MedianIndex(i) T.P90Index(i)],'-o', ...
        'Color',[.7 .7 .7],'MarkerFaceColor','w','MarkerEdgeColor',[.3 .3 .3]);
end
plot([.7 2.3],[0 0],'k--','LineWidth',1);
plot(1,median(T.MedianIndex),'ks','MarkerFaceColor',[.4 .4 .4],'MarkerSize',9);
plot(2,median(T.P90Index),'ks','MarkerFaceColor',[.4 .4 .4],'MarkerSize',9);
xlim([.65 2.35]); set(gca,'XTick',[1 2],'XTickLabel',{'Median','P90'});
ylabel('REM-active index (\DeltaF/F)'); box off;
print(gcf,fullfile(outDir,'PanelK_vsZero.png'),'-dpng','-r600');
savefig(gcf,fullfile(outDir,'PanelK_vsZero.fig'));
fprintf('\nOutputs saved to: %s\n',outDir);

%% Local functions
function [DFF,hyp]=loadDataLocal(dffFile,hypFile)
A=load(dffFile); B=load(hypFile);
if isfield(A,'dataArrayEnv'), DFF=double(A.dataArrayEnv);
elseif isfield(A,'DFF'), DFF=double(A.DFF);
else, error('DFF variable not found in %s',dffFile); end
if isfield(B,'Hypnogram'), hyp=double(B.Hypnogram(:));
elseif isfield(B,'hypnogram'), hyp=double(B.hypnogram(:));
else, error('Hypnogram variable not found in %s',hypFile); end
if size(DFF,1)==numel(hyp)
elseif size(DFF,2)==numel(hyp), DFF=DFF';
else, error('DFF/hypnogram dimensions mismatch'); end
end
function [st,en]=findBoutsLocal(mask)
d=diff([false;logical(mask(:));false]); st=find(d==1); en=find(d==-1)-1;
end
function segs=sampleSegmentsLocal(hyp,code,target)
[st,en]=findBoutsLocal(hyp==code); lens=en-st+1;
order=randperm(numel(st)); remaining=target; segs=zeros(0,2);
for k=1:numel(order)
 j=order(k); L=lens(j);
 if remaining<=0, break; end
 if L<=remaining
  segs(end+1,:)=[st(j) en(j)]; remaining=remaining-L; %#ok<AGROW>
 else
  offset=randi(L-remaining+1)-1; ss=st(j)+offset;
  segs(end+1,:)=[ss ss+remaining-1]; remaining=0; %#ok<AGROW>
 end
end
if remaining~=0, error('Matching failed'); end
segs=sortrows(segs,1);
end
function idx=segmentsToIndicesLocal(segs)
n=sum(segs(:,2)-segs(:,1)+1); idx=zeros(n,1); p=1;
for k=1:size(segs,1)
 q=segs(k,2)-segs(k,1)+1;
 idx(p:p+q-1)=(segs(k,1):segs(k,2))'; p=p+q;
end
end
function q=percentileColumnsLocal(X,pct)
q=nan(1,size(X,2));
for j=1:size(X,2), q(j)=percentileVectorLocal(X(:,j),pct); end
end
function q=percentileVectorLocal(x,pct)
x=sort(x(isfinite(x))); n=numel(x);
if n==0, q=NaN; return; end
if n==1, q=x; return; end
pos=1+(pct/100)*(n-1); lo=floor(pos); hi=ceil(pos);
if lo==hi, q=x(lo); else, q=x(lo)+(pos-lo)*(x(hi)-x(lo)); end
end
function [t,df,pTwo,pLess,pGreater]=oneSampleZeroLocal(x)
x=x(isfinite(x)); n=numel(x); df=n-1;
t=mean(x)/(std(x,0)/sqrt(n));
z=df/(df+t^2); ib=betainc(z,df/2,.5);
if t>=0, pLess=1-ib/2; else, pLess=ib/2; end
pGreater=1-pLess; pTwo=min(1,2*min(pLess,pGreater));
end
function adj=holmSidakLocal(p)
[ps,idx]=sort(p(:)); m=numel(ps); vals=zeros(m,1);
for k=1:m, vals(k)=1-(1-ps(k))^(m-k+1); end
for k=2:m, vals(k)=max(vals(k),vals(k-1)); end
adj=zeros(m,1); adj(idx)=min(1,vals);
end
