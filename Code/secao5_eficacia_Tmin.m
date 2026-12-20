function secao5_eficacia_Tmin
% SECAO5_EFICACIA_TMIN
% Section 5, quantitative figure (weak tissue response, c = 0.8 c_th,
% b = 1.63e-7, baseline evasion E2). Two questions about therapy success:
%   (a) how strongly must the therapy act on nu and/or rho?
%       -> minimal efficacy eps_crit against the baseline killing rate beta;
%   (b) for how long must it be applied?
%       -> minimal duration T_min against eps, at fixed beta.
% The strong response (c = 1.5 c_th) is not plotted; its values for the text
% are printed in the Command Window.
%
% Strategies (efficacy eps in [0,1], applied on [0,T], then baseline):
%   'nu'   : nu  -> (1-eps) nu
%   'rho'  : rho -> (1-eps) rho
%   'both' : nu, rho -> (1-eps) nu, (1-eps) rho
%
% Panel (a), no time integration. During therapy the escape state exists
% iff beta < beta_F(eps) (upper fold; beta_* for strong response). By
% Corollary 5, beta_F decreases monotonically with eps, so eps_crit(beta)
% is the graph of beta_F(eps) with the axes exchanged. Floor = beta_F(1):
% below it, no efficacy of that strategy removes the escape state.
%
% Panel (b), time integration. Start at the baseline escape equilibrium,
% apply the therapy on [0,T], then integrate Tpost days with baseline
% parameters; success if A(T+Tpost) < A^- (unstable equilibrium of the
% baseline). T_min by bisection in T (tolerance 0.5 day); T_min = Inf if
% the therapy fails at T = Tmax. Vertical dotted lines mark eps_crit read
% from panel (a): T_min should diverge there (consistency check).
%
% Numerics: log(A) integration, ode15s, RelTol 1e-9; convergence check as
% in the other Section 4--5 scripts.
% Run from MATLAB with:  secao5_eficacia_Tmin
% Results are saved in ../Resultados_Secao5_Eficacia_Tmin/.

%% Parameters (Table 2, evasion E2)
par0 = baseline_parameters();
RA = par0.ra-par0.mua;
c_th = par0.mun*RA/par0.rn;
b = 1.63e-7;
cW = 0.8*c_th;  cS = 1.5*c_th;

strategies = {'nu','rho','both'};
stratLabels = {'\nu blockade','\rho blockade','\nu + \rho blockade'};
stratColours = [0.00 0.45 0.70; 0.80 0.10 0.12; 0.00 0.00 0.00];

epsGrid = unique([linspace(0,0.99,300), 1-logspace(-2,-6,80), 1]);
betaLim = [2e-4, 3e-2];

betaP = [1e-3, 5e-4, 3e-4]; labelsP = {'P_1','P_2','P_3'}; epsP = 0.9;
betaB = 5e-3;                 % panel (b), all three strategies
betaP1 = betaP(1);            % panel (b), combined therapy only (dashed)

num.RelTol = 1e-9; num.Tpost = 3000; num.Tmax = 2000; num.Ttol = 0.5;
num.convTol = 0.01; num.Atiny = 1e-6;

outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Secao5_Eficacia_Tmin');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Panel (a) data: beta_F(eps), weak and strong
[betaFW,betaF0W,betaL0W] = fold_curves(b,cW,par0,RA,strategies,epsGrid);
[betaFS,betaF0S] = fold_curves(b,cS,par0,RA,strategies,epsGrid);
floorW = betaFW(end,:); floorS = betaFS(end,:);

%% Panel (b) data: T_min(eps), weak
epsCritB = eps_crit_at(betaB,epsGrid,betaFW,betaF0W);     % 1x3
epsCritP1 = eps_crit_at(betaP1,epsGrid,betaFW,betaF0W);   % 1x3
TminRows = zeros(0,6);   % beta, strategy, eps, Tmin, minA, converged
curves = struct('beta',{betaB,betaB,betaB,betaP1}, ...
                'k',{1,2,3,3},'ec',{epsCritB(1),epsCritB(2),epsCritB(3),epsCritP1(3)});
xEscB = escape_state(b,cW,betaB,par0,RA);   AuB = unstable_burden(b,cW,betaB,par0,RA);
xEscP = escape_state(b,cW,betaP1,par0,RA);  AuP = unstable_burden(b,cW,betaP1,par0,RA);
for q = 1:numel(curves)
    ec = curves(q).ec;
    if isnan(ec), continue, end
    % eps grid: coarse above eps_crit, refined right next to it
    eg = unique([ec+[0.002 0.005 0.01 0.02 0.04], ...
                 linspace(ec+0.06,0.99,12), 0.995]);
    eg = eg(eg > ec & eg < 1);
    if curves(q).beta == betaB, x0 = xEscB; Au = AuB; else, x0 = xEscP; Au = AuP; end
    for ie = 1:numel(eg)
        parT = apply_therapy(par0,strategies{curves(q).k},eg(ie));
        [Tm,mA,cv] = minimal_duration(x0,b,cW,curves(q).beta,par0,parT,Au,num);
        TminRows(end+1,:) = [curves(q).beta,curves(q).k,eg(ie),Tm,mA,cv]; %#ok<AGROW>
        fprintf('beta=%.0e %-4s eps=%.3f  T_min=%.1f d\n',curves(q).beta, ...
            strategies{curves(q).k},eg(ie),Tm);
    end
end
if any(TminRows(:,6) == 0)
    warning('Some post-therapy runs did not converge by Tpost = %g days.',num.Tpost);
end

%% Figure
fig = figure('Color','w','Position',[100 100 1350 580]);

% (a) eps_crit against beta
axA = subplot(1,2,1); hold(axA,'on');
patch(axA,[betaF0W betaLim(2) betaLim(2) betaF0W],[0 0 1.05 1.05], ...
    [0.90 0.90 0.90],'EdgeColor','none','HandleVisibility','off');
text(axA,sqrt(betaF0W*betaLim(2)),0.5,{'no escape','state'}, ...
    'HorizontalAlignment','center','FontSize',10,'Color',[0.35 0.35 0.35]);
hS = gobjects(3,1);
for k = 1:3
    hS(k) = plot(axA,betaFW(:,k),epsGrid,'-','Color',stratColours(k,:),'LineWidth',2);
    plot(axA,[floorW(k) floorW(k)],[0 1.05],':','Color',stratColours(k,:), ...
        'LineWidth',1.2,'HandleVisibility','off');
end
plot(axA,betaLim,[epsP epsP],'--','Color',[0.5 0.5 0.5],'LineWidth',1, ...
    'HandleVisibility','off');
offs = [1.12 1 1];   % shift the P1 label away from the nu floor
for ip = 1:numel(betaP)
    plot(axA,betaP(ip),epsP,'p','MarkerSize',12,'MarkerEdgeColor','k', ...
        'MarkerFaceColor',[1.00 0.85 0.20],'HandleVisibility','off');
    text(axA,betaP(ip)*offs(ip),epsP+0.045,labelsP{ip}, ...
        'HorizontalAlignment','center','FontSize',12,'FontWeight','bold');
end
plot(axA,[betaB betaB],[0 1.05],'-','Color',[0.45 0.45 0.45],'LineWidth',1, ...
    'HandleVisibility','off');
text(axA,betaB*1.08,0.04,'(b)','FontSize',11,'Color',[0.35 0.35 0.35]);
set(axA,'XScale','log','Layer','top');
xlim(axA,betaLim); ylim(axA,[0 1.05]);
grid(axA,'on'); box(axA,'on'); set(axA,'XMinorGrid','off','YMinorGrid','off');
xlabel(axA,'Baseline killing rate \beta');
ylabel(axA,'Minimal efficacy \epsilon_{crit}');
title(axA,'(a) Minimal efficacy');
legend(axA,hS,stratLabels,'Location','southwest','FontSize',10);
hold(axA,'off');

% (b) T_min against eps
axB = subplot(1,2,2); hold(axB,'on');
hB = gobjects(numel(curves),1); labB = cell(numel(curves),1);
for q = 1:numel(curves)
    if isnan(curves(q).ec), continue, end
    sel = TminRows(:,1) == curves(q).beta & TminRows(:,2) == curves(q).k;
    e = TminRows(sel,3); Tm = TminRows(sel,4); Tm(~isfinite(Tm)) = NaN;
    if q < 4, ls = '-'; else, ls = '--'; end
    hB(q) = plot(axB,e,Tm,ls,'Color',stratColours(curves(q).k,:),'LineWidth',2, ...
        'Marker','o','MarkerSize',3,'MarkerFaceColor',stratColours(curves(q).k,:));
    if ~isnan(curves(q).ec)
        plot(axB,[curves(q).ec curves(q).ec],[1 1e4],':', ...
            'Color',stratColours(curves(q).k,:),'LineWidth',1.1,'HandleVisibility','off');
    end
    if q < 4
        labB{q} = sprintf('%s, \\beta = %s',stratLabels{curves(q).k},pow10(betaB));
    else
        labB{q} = sprintf('%s, \\beta = %s (P_1)',stratLabels{3},pow10(betaP1));
    end
end
set(axB,'YScale','log','Layer','top');
xlim(axB,[0.5 1]); ylim(axB,[1 2e3]);
grid(axB,'on'); box(axB,'on'); set(axB,'XMinorGrid','off','YMinorGrid','off');
xlabel(axB,'Efficacy \epsilon');
ylabel(axB,'Minimal duration T_{min} (days)');
title(axB,'(b) Minimal duration');
valid = isgraphics(hB);
legend(axB,hB(valid),labB(valid),'Location','northeast','FontSize',9);
hold(axB,'off');

set(axA,'Position',[0.07 0.12 0.40 0.78]);
set(axB,'Position',[0.56 0.12 0.40 0.78]);
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(outdir,'secao5_eficacia_Tmin.png'),'-dpng','-r220');

%% Values for the text (weak and strong)
fprintf('\n=== Values for the text ===\n');
fprintf('Weak:   beta_F(E2) = %.3g, beta_L(E2) = %.3g\n',betaF0W,betaL0W);
fprintf('        floors: nu %.3g | rho %.3g | both %.3g\n',floorW);
for bv = [betaP, betaB]
    e = eps_crit_at(bv,epsGrid,betaFW,betaF0W);
    fprintf('        eps_crit at beta = %.0e: nu %s | rho %s | both %s\n', ...
        bv,fmt_eps(e(1)),fmt_eps(e(2)),fmt_eps(e(3)));
end
fprintf('Strong: beta_*(E2) = %.3g\n',betaF0S);
fprintf('        floors: nu %.3g | rho %.3g | both %.3g\n',floorS);
for bv = [1e-3, betaB]
    e = eps_crit_at(bv,epsGrid,betaFS,betaF0S);
    fprintf('        eps_crit at beta = %.0e: nu %s | rho %s | both %s\n', ...
        bv,fmt_eps(e(1)),fmt_eps(e(2)),fmt_eps(e(3)));
end
% Strong response: a few T_min values at beta = betaB
xEscS = escape_state(b,cS,betaB,par0,RA); AuS = unstable_burden(b,cS,betaB,par0,RA);
strongRows = zeros(0,4);
for k = 1:3
    for e = [0.8 0.9 0.95 0.99]
        parT = apply_therapy(par0,strategies{k},e);
        Tm = minimal_duration(xEscS,b,cS,betaB,par0,parT,AuS,num);
        strongRows(end+1,:) = [k,e,Tm,betaB]; %#ok<AGROW>
        fprintf('        strong, beta = %.0e, %-4s eps = %.2f: T_min = %.1f d\n', ...
            betaB,strategies{k},e,Tm);
    end
end

%% Save
T = array2table(TminRows,'VariableNames', ...
    {'beta','strategy','eps','Tmin','minA','converged'});
writetable(T,fullfile(outdir,'secao5_Tmin_fraco.csv'));
TS = array2table(strongRows,'VariableNames',{'strategy','eps','Tmin','beta'});
writetable(TS,fullfile(outdir,'secao5_Tmin_forte.csv'));
save(fullfile(outdir,'secao5_eficacia_Tmin.mat'),'epsGrid','betaFW','betaFS', ...
    'betaF0W','betaF0S','betaL0W','floorW','floorS','TminRows','strongRows', ...
    'epsCritB','epsCritP1','par0','b','c_th','num','betaB','betaP');
fprintf('\nSaved to: %s\n',outdir);
end

%% ======================================================================
function par = baseline_parameters()
par.rn = 6.6e6;  par.rd = 5.0e2;  par.rh = 1.0e3;  par.rc = 1.0e3;
par.ra = 0.431;  par.mua = 0.143; par.mun = 0.143; par.mud = 0.01;
par.muda = 0.2;  par.mudal = 0.2; par.muhv = 0.1;  par.muh = 0.3;
par.mucv = 0.1;  par.muc = 0.3;   par.mucl = 0.3;  par.K = 4.6e7;
par.gamma = 9.7e-8; par.phid = 0.9; par.phic = 0.9;
par.p = 0.5; par.q = 0.5; par.sigmah = 1.0e-5; par.sigmac = 3.0e-4;
par.nu = 2.6e-6; par.rho = 5.9e-8;   % E2 (Table 2)
end

function p = apply_therapy(par,strategy,e)
p = par;
switch strategy
    case 'nu',   p.nu = (1-e)*par.nu;
    case 'rho',  p.rho = (1-e)*par.rho;
    case 'both', p.nu = (1-e)*par.nu; p.rho = (1-e)*par.rho;
end
end

function [betaF,betaF0,betaL0] = fold_curves(b,c,par0,RA,strategies,epsGrid)
f0 = all_folds(b,c,par0,RA);
betaF0 = max(f0);
if numel(f0) >= 2, betaL0 = min(f0); else, betaL0 = NaN; end
betaF = nan(numel(epsGrid),numel(strategies));
for k = 1:numel(strategies)
    for ie = 1:numel(epsGrid)
        f = all_folds(b,c,apply_therapy(par0,strategies{k},epsGrid(ie)),RA);
        if ~isempty(f), betaF(ie,k) = max(f); end
    end
    bk = betaF(:,k); bk = bk(isfinite(bk));
    if any(diff(bk) > 1e-12*max(bk))
        warning('beta_F not monotone in eps (%s, c = %.3g).',strategies{k},c);
    end
end
end

function e = eps_crit_at(beta,epsGrid,betaFc,betaF0)
% eps_crit per strategy at a given beta: NaN below the floor, 0 if
% beta >= beta_F without therapy; log-linear interpolation otherwise.
e = nan(1,size(betaFc,2));
for k = 1:size(betaFc,2)
    x = betaFc(:,k);
    if beta >= betaF0, e(k) = 0;
    elseif beta < x(end), e(k) = NaN;
    else
        i = find(x <= beta,1,'first');
        t = (log(beta)-log(x(i-1)))/(log(x(i))-log(x(i-1)));
        e(k) = epsGrid(i-1)+t*(epsGrid(i)-epsGrid(i-1));
    end
end
end

function s = fmt_eps(e)
if isnan(e), s = 'none (below floor)'; else, s = sprintf('%.3f',e); end
end

function s = pow10(v)
ex = floor(log10(v)); m = v/10^ex;
if abs(m-1) < 1e-10, s = sprintf('10^{%d}',ex); else, s = sprintf('%g\\times10^{%d}',m,ex); end
end

function [Tm,minA,conv] = minimal_duration(x0,b,c,beta,par,parT,Au,num)
[ok,minA,conv] = therapy_outcome(x0,b,c,beta,par,parT,num.Tmax,Au,num);
if ~ok, Tm = Inf; minA = NaN; return, end
lo = 0; hi = num.Tmax;
while hi-lo > num.Ttol
    mid = 0.5*(lo+hi);
    [okm,mAm,cvm] = therapy_outcome(x0,b,c,beta,par,parT,mid,Au,num);
    conv = conv && cvm;
    if okm, hi = mid; minA = mAm; else, lo = mid; end
end
Tm = hi;
end

function [ok,minA,conv] = therapy_outcome(x0,b,c,beta,par,parT,T,Au,num)
[~,~,x1,m1] = integrate_log(x0,b,c,beta,parT,T,num.RelTol);
[t2,X2,x2,m2] = integrate_log(x1,b,c,beta,par,num.Tpost,num.RelTol);
ok = x2(1) < Au;
minA = min(m1,m2);
conv = has_converged(t2,X2(1,:),num);
end

function conv = has_converged(t,A,num)
logA = log(max(A,realmin));
tLate = t >= t(1)+0.95*(t(end)-t(1));
logLate = logA(tLate);
settled = all(abs(logLate-logA(end)) < num.convTol);
extinct = A(end) < num.Atiny && logA(end) < logLate(1);
conv = settled || extinct;
end

function [t,X,xEnd,minA] = integrate_log(x0,b,c,beta,par,T,RelTol)
if T <= 0, t = 0; X = x0(:); xEnd = x0(:); minA = x0(1); return, end
y0 = x0(:); y0(1) = log(max(x0(1),realmin));
scale = max(abs(equilibrium_state(1e6,b,par)),1); scale(1) = 1;
opts = odeset('RelTol',RelTol,'AbsTol',RelTol*scale,'NonNegative',2:10);
sol = ode15s(@(tt,y) rhs_log(tt,y,b,c,beta,par),[0 T],y0,opts);
t = sol.x; X = sol.y; X(1,:) = exp(X(1,:)); xEnd = X(:,end); minA = min(X(1,:));
end

function dy = rhs_log(~,y,b,c,beta,par)
A = exp(y(1)); N=y(2); D=y(3); Da=y(4); Dal=y(5);
Hv=y(6); Hl=y(7); Cv=y(8); Cl=y(9); C=y(10);
dy = zeros(10,1);
dy(1) = par.ra*(1-A/par.K)-c*N-beta*C-par.mua;          % d(log A)/dt
dy(2) = par.rn-b*N*A-par.mun*N;
dy(3) = par.rd-par.gamma*A*D-par.mud*D;
dy(4) = par.gamma*A*D-par.nu*A*Da-(par.phid+par.muda)*Da;
dy(5) = par.p*par.phid*Da-par.mudal*Dal;
dy(6) = par.rh-par.sigmah*Hv*Dal-par.muhv*Hv;
dy(7) = par.sigmah*Hv*Dal-par.muh*Hl;
dy(8) = par.rc-par.sigmac*Cv*Hl-par.mucv*Cv;
dy(9) = par.sigmac*Cv*Hl-(par.phic+par.mucl)*Cl;
dy(10) = par.q*par.phic*Cl-par.rho*A*C-par.muc*C;
end

function x = escape_state(b,c,beta,par,RA)
x = equilibrium_state(max(tumour_equilibria(b,c,beta,par,RA)),b,par);
end

function Au = unstable_burden(b,c,beta,par,RA)
% Weak response: middle of three equilibria; strong: lower of two.
eqA = sort(tumour_equilibria(b,c,beta,par,RA));
if numel(eqA) == 3, Au = eqA(2);
elseif numel(eqA) == 2, Au = eqA(1);
else, error('No bistability at beta = %.3g.',beta);
end
end

function eqA = tumour_equilibria(b,c,beta,par,RA)
Amax = RA*par.K/par.ra;
Ag = logspace(-6,log10(Amax*(1-1e-12)),6000);
g = tumour_beta(Ag,b,c,RA,par)-beta;
idx = find(isfinite(g(1:end-1)) & isfinite(g(2:end)) & g(1:end-1).*g(2:end) < 0);
eqA = zeros(1,numel(idx));
for j = 1:numel(idx)
    i = idx(j);
    eqA(j) = fzero(@(A) tumour_beta(A,b,c,RA,par)-beta,[Ag(i),Ag(i+1)]);
end
end

function f = all_folds(b,c,par,RA)
Amax = RA*par.K/par.ra;
Ag = logspace(-4,log10(Amax*(1-1e-12)),6000);
g = fold_condition(Ag,b,c,RA,par);
idx = find(isfinite(g(1:end-1)) & isfinite(g(2:end)) & g(1:end-1).*g(2:end) < 0);
f = zeros(1,numel(idx));
for j = 1:numel(idx)
    i = idx(j);
    Af = fzero(@(A) fold_condition(A,b,c,RA,par),[Ag(i),Ag(i+1)]);
    f(j) = tumour_beta(Af,b,c,RA,par);
end
f = sort(f(isfinite(f) & f > 0));
end

function g = fold_condition(A,b,c,RA,par)
[C,dlogC] = tumour_ctl(A,par);
N = par.rn./(par.mun+b.*A);
H = RA-par.ra.*A./par.K-c.*N;
dH = -par.ra/par.K+c*par.rn*b./(par.mun+b.*A).^2;
g = dH-H.*dlogC;
g(~isfinite(C) | C <= 0) = NaN;
end

function beta = tumour_beta(A,b,c,RA,par)
C = tumour_ctl(A,par);
N = par.rn./(par.mun+b.*A);
H = RA-par.ra.*A./par.K-c.*N;
beta = H./C;
end

function [C,dlogC] = tumour_ctl(A,par)
D = par.rd./(par.mud+par.gamma.*A);
Da = par.gamma.*A.*D./(par.phid+par.muda+par.nu.*A);
Dal = par.p*par.phid.*Da./par.mudal;
Hv = par.rh./(par.muhv+par.sigmah.*Dal);
Hl = par.sigmah.*Hv.*Dal./par.muh;
Cv = par.rc./(par.mucv+par.sigmac.*Hl);
Cl = par.sigmac.*Cv.*Hl./(par.phic+par.mucl);
C = par.q*par.phic.*Cl./(par.muc+par.rho.*A);
dlogDa = 1./A-par.gamma./(par.mud+par.gamma.*A) ...
    -par.nu./(par.phid+par.muda+par.nu.*A);
dlogDal = dlogDa;
dlogHv = -par.sigmah.*Dal./(par.muhv+par.sigmah.*Dal).*dlogDal;
dlogHl = dlogHv+dlogDal;
dlogCv = -par.sigmac.*Hl./(par.mucv+par.sigmac.*Hl).*dlogHl;
dlogCl = dlogCv+dlogHl;
dlogC = dlogCl-par.rho./(par.muc+par.rho.*A);
end

function x = equilibrium_state(A,b,par)
N = par.rn/(par.mun+b*A);
D = par.rd/(par.mud+par.gamma*A);
Da = par.gamma*A*D/(par.phid+par.muda+par.nu*A);
Dal = par.p*par.phid*Da/par.mudal;
Hv = par.rh/(par.muhv+par.sigmah*Dal);
Hl = par.sigmah*Hv*Dal/par.muh;
Cv = par.rc/(par.mucv+par.sigmac*Hl);
Cl = par.sigmac*Cv*Hl/(par.phic+par.mucl);
C = par.q*par.phic*Cl/(par.muc+par.rho*A);
x = [A;N;D;Da;Dal;Hv;Hl;Cv;Cl;C];
end