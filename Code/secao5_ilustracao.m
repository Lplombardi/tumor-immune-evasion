function secao5_ilustracao
% SECAO5_ILUSTRACAO
% Illustrative figure for Section 5 (weak tissue response, c = 0.8 c_th,
% b = 1.63e-7, evasion level E2).
%
% Panel (a): equilibrium diagrams A* against beta for
%   - baseline E2 (no therapy);
%   - during combined therapy with efficacy eps = 0.9: nu, rho -> 0.1 nu, 0.1 rho;
%   - during combined therapy with eps = 1 (evasion fully blocked; coincides
%     with the E0 diagram): the leftmost position any nu/rho therapy can
%     give to the upper fold.
%   Three patients, all on the baseline escape branch:
%     P1 (beta = 1e-3):  right of the eps = 0.9 upper fold -> responds;
%     P2 (beta = 5e-4):  between the eps = 1 and eps = 0.9 upper folds ->
%                        no response at eps = 0.9, response at larger eps;
%     P3 (beta = 3e-4):  left of the eps = 1 upper fold -> no response for
%                        any efficacy of a nu/rho therapy (below the floor).
%   Stability from the full Jacobian (solid: stable; dashed: unstable).
%
% Panel (b): tumour burden A(t) from the escape state, combined therapy
%   with eps = 0.9 applied on [0, T], then baseline parameters:
%     P1 with T = 1.5 T_min  (durable response);
%     P1 with T = 0.5 T_min  (transient response, relapse);
%     P2 with T = 1.5 T_min(P1) (no response).
%   T_min(P1) is computed by bisection (success: A(T + Tpost) < A^-).
%
% Numerics: log(A) integration, ode15s, RelTol 1e-9 (as in secao5_terapia).
% Run from MATLAB with:  secao5_ilustracao
% Results are saved in ../Resultados_Secao5_Ilustracao/.

%% Parameters (Table 2, evasion E2)
par0 = baseline_parameters();
RA = par0.ra-par0.mua;
c_th = par0.mun*RA/par0.rn;
c = 0.8*c_th;
b = 1.63e-7;
epsT = 0.9;                          % efficacy of the illustrated therapy
parT = par0; parT.nu = (1-epsT)*par0.nu; parT.rho = (1-epsT)*par0.rho;
parF = par0; parF.nu = 0; parF.rho = 0;      % eps = 1 (= E0)

betaP = [1e-3, 5e-4, 3e-4];          % P1, P2, P3
labelsP = {'P_1','P_2','P_3'};

num.RelTol = 1e-9; num.Tpost = 3000; num.Tmax = 1000; num.Ttol = 0.5;
num.Tplot = 600;                     % length of the time courses in panel (b)

outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Secao5_Ilustracao');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Folds and consistency checks
foldsBase = all_folds(b,c,par0,RA);   % [beta_L, beta_F] at E2
foldsT = all_folds(b,c,parT,RA);
foldsF = all_folds(b,c,parF,RA);
fprintf('Upper fold: baseline E2 %.3g | eps=%.2f %.3g | eps=1 (E0) %.3g\n', ...
    max(foldsBase),epsT,max(foldsT),max(foldsF));
fprintf('Lower fold of the baseline (E2): %.3g\n',min(foldsBase));
assert(all(betaP > min(foldsBase) & betaP < max(foldsBase)), ...
    'All patients must lie in the baseline bistable window.');
assert(betaP(1) > max(foldsT), 'P1 must lie right of the therapy fold.');
assert(betaP(2) < max(foldsT) && betaP(2) > max(foldsF), ...
    'P2 must lie between the eps=1 and eps=epsT folds.');
assert(betaP(3) < max(foldsF), 'P3 must lie left of the eps=1 fold.');

% Efficacy that P2 would need (combined therapy)
epsP2 = fzero(@(e) max(all_folds(b,c,apply_both(par0,e),RA))-betaP(2),[epsT,1]);
fprintf('P2 would respond to the combined therapy for eps > %.3f\n',epsP2);

%% Panel (a): equilibrium branches
Amax = RA*par0.K/par0.ra;
% Grid in A refined next to the endpoint A_+ of the domain D (Prop. 3),
% where B(A) -> 0, so that every escape branch reaches the left edge.
Aplus = domain_upper_endpoint(b,c,par0,RA,c_th);
Agrid = unique([logspace(-2,log10(0.9*Aplus),4000), ...
                Aplus*(1-logspace(-1,-12,800))]);
sets = {par0, parT, parF};
setColours = [0 0 0; 0.84 0.37 0.00; 0.62 0.62 0.62];
setLabels = {'Baseline (E_2, no therapy)', ...
             sprintf('Combined therapy, \\epsilon = %.1f',epsT), ...
             'Combined therapy, \epsilon = 1 (= E_0)'};
betaLim = [1e-4, 5e-2];

fig = figure('Color','w','Position',[100 100 1350 580]);
axA = subplot(1,2,1); hold(axA,'on');
hSet = gobjects(3,1);
for k = 1:3
    p = sets{k};
    beta = arrayfun(@(A) tumour_beta(A,b,c,RA,p),Agrid);
    keep = isfinite(beta) & beta >= betaLim(1) & beta <= betaLim(2);
    A = Agrid(keep); be = beta(keep);
    stable = false(size(A));
    for i = 1:numel(A)
        J = full_jacobian(equilibrium_state(A(i),b,p),b,be(i),c,p);
        stable(i) = max(real(eig(J))) < -1e-8;
    end
    draw_branch(axA,be,A,stable,setColours(k,:));
    % fold markers
    [fk,fA] = all_folds(b,c,p,RA);
    for j = 1:numel(fk)
        if fk(j) >= betaLim(1) && fk(j) <= betaLim(2)
            plot(axA,fk(j),fA(j),'o','Color',setColours(k,:), ...
                'MarkerFaceColor','w','MarkerSize',6,'HandleVisibility','off');
        end
    end
    hSet(k) = plot(axA,nan,nan,'-','Color',setColours(k,:),'LineWidth',1.8);
end

% Patients on the baseline escape branch; arrow for P1 during therapy
for ip = 1:3
    eqA = tumour_equilibria(b,c,betaP(ip),par0,RA);
    Aesc = max(eqA);
    plot(axA,betaP(ip),Aesc,'p','MarkerSize',13,'MarkerEdgeColor','k', ...
        'MarkerFaceColor',[1.00 0.85 0.20],'HandleVisibility','off');
    text(axA,betaP(ip),Aesc*1.9,labelsP{ip},'HorizontalAlignment','center', ...
        'FontSize',13,'FontWeight','bold');
    plot(axA,[betaP(ip) betaP(ip)],[1e-1 Aesc],':','Color',[0.5 0.5 0.5], ...
        'HandleVisibility','off');
end
% P1: during therapy the escape state no longer exists -> descends to the
% control branch of the therapy diagram
eqT = tumour_equilibria(b,c,betaP(1),parT,RA);
Actrl = min(eqT);
Aesc1 = max(tumour_equilibria(b,c,betaP(1),par0,RA));
plot(axA,[betaP(1) betaP(1)],[0.8*Aesc1 1.25*Actrl],'-', ...
    'Color',setColours(2,:),'LineWidth',2,'HandleVisibility','off');
plot(axA,betaP(1),1.25*Actrl,'v','MarkerSize',8, ...
    'MarkerFaceColor',setColours(2,:),'MarkerEdgeColor',setColours(2,:), ...
    'HandleVisibility','off');

set(axA,'XScale','log','YScale','log','Layer','top');
xlim(axA,betaLim); ylim(axA,[1e1 3e8]);
grid(axA,'on'); box(axA,'on'); set(axA,'XMinorGrid','off','YMinorGrid','off');
xlabel(axA,'\beta'); ylabel(axA,'Tumour burden A^*');
title(axA,'(a) Equilibria without and during therapy');
hStab = plot(axA,nan,nan,'k-','LineWidth',1.8);
hUnst = plot(axA,nan,nan,'k--','LineWidth',1.8);
legend(axA,[hSet;hStab;hUnst],[setLabels';{'Stable';'Unstable'}], ...
    'Location','southwest','FontSize',9);
hold(axA,'off');

%% Panel (b): time courses
xEsc1 = equilibrium_state(Aesc1,b,par0);
Au1 = unstable_burden(tumour_equilibria(b,c,betaP(1),par0,RA));
Tmin1 = minimal_duration(xEsc1,b,c,betaP(1),par0,parT,Au1,num);
fprintf('T_min for P1 (combined therapy, eps = %.2f): %.1f days\n',epsT,Tmin1);
if ~isfinite(Tmin1)
    error('P1 does not respond within Tmax; check the parameters.');
end
Aesc2 = max(tumour_equilibria(b,c,betaP(2),par0,RA));
xEsc2 = equilibrium_state(Aesc2,b,par0);
Au2 = unstable_burden(tumour_equilibria(b,c,betaP(2),par0,RA));

cases = struct('x0',{xEsc1,xEsc1,xEsc2},'beta',num2cell(betaP([1 1 2])), ...
    'T',{1.5*Tmin1,0.5*Tmin1,1.5*Tmin1},'Au',{Au1,Au1,Au2}, ...
    'label',{sprintf('P_1, T = %.0f days: durable response',1.5*Tmin1), ...
             sprintf('P_1, T = %.0f days: relapse',0.5*Tmin1), ...
             sprintf('P_2, T = %.0f days: no response',1.5*Tmin1)});
caseColours = [0.00 0.45 0.70; 0.35 0.70 0.90; 0.80 0.10 0.12];
caseStyles = {'-','--','-'};
axB = subplot(1,2,2); hold(axB,'on');
trajRows = zeros(0,3);
hC = gobjects(3,1);
for k = 1:3
    [t,X] = therapy_trajectory(cases(k).x0,b,c,cases(k).beta,par0,parT, ...
        cases(k).T,num.Tplot,num.RelTol);
    hC(k) = plot(axB,t,X(1,:),caseStyles{k},'Color',caseColours(k,:),'LineWidth',2);
    plot(axB,[cases(k).T cases(k).T],[1e-2 1e9],':','Color',caseColours(k,:), ...
        'LineWidth',1.1,'HandleVisibility','off');
    trajRows = [trajRows; [k*ones(numel(t),1), t(:), X(1,:)']]; %#ok<AGROW>
    ok = X(1,end) < cases(k).Au;
    fprintf('Case %d: final A = %.3g (%s)\n',k,X(1,end), ...
        ternary(ok,'control','escape'));
end
set(axB,'YScale','log','Layer','top');
xlim(axB,[0 num.Tplot]); ylim(axB,[1e1 3e8]);
grid(axB,'on'); box(axB,'on'); set(axB,'XMinorGrid','off','YMinorGrid','off');
xlabel(axB,'Time (days)'); ylabel(axB,'Tumour burden A(t)');
title(axB,sprintf('(b) Combined therapy, \\epsilon = %.1f, on [0, T]',epsT));
legend(axB,hC,{cases.label},'Location','southwest','FontSize',9);
hold(axB,'off');

set(axA,'Position',[0.07 0.12 0.40 0.78]);
set(axB,'Position',[0.56 0.12 0.40 0.78]);
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(outdir,'secao5_ilustracao.png'),'-dpng','-r220');

T = array2table(trajRows,'VariableNames',{'caseID','t','A'});
writetable(T,fullfile(outdir,'secao5_ilustracao_trajetorias.csv'));
save(fullfile(outdir,'secao5_ilustracao.mat'),'foldsBase','foldsT','foldsF', ...
    'betaP','epsT','epsP2','Tmin1','par0','c','b','num');
fprintf('Saved illustrative figure to: %s\n',outdir);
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

function p = apply_both(par,e)
p = par; p.nu = (1-e)*par.nu; p.rho = (1-e)*par.rho;
end

function Tm = minimal_duration(x0,b,c,beta,par,parT,Au,num)
ok = @(T) therapy_success(x0,b,c,beta,par,parT,T,Au,num);
if ~ok(num.Tmax), Tm = Inf; return, end
lo = 0; hi = num.Tmax;
while hi-lo > num.Ttol
    mid = 0.5*(lo+hi);
    if ok(mid), hi = mid; else, lo = mid; end
end
Tm = hi;
end

function s = therapy_success(x0,b,c,beta,par,parT,T,Au,num)
[~,~,x1] = integrate_log(x0,b,c,beta,parT,T,num.RelTol);
[~,~,x2] = integrate_log(x1,b,c,beta,par,num.Tpost,num.RelTol);
s = x2(1) < Au;
end

function [t,X] = therapy_trajectory(x0,b,c,beta,par,parT,T,Ttotal,RelTol)
[t1,X1,x1] = integrate_log(x0,b,c,beta,parT,T,RelTol);
[t2,X2] = integrate_log(x1,b,c,beta,par,Ttotal-T,RelTol);
t = [t1, T+t2(2:end)]; X = [X1, X2(:,2:end)];
end

function [t,X,xEnd] = integrate_log(x0,b,c,beta,par,T,RelTol)
if T <= 0, t = 0; X = x0(:); xEnd = x0(:); return, end
y0 = x0(:); y0(1) = log(max(x0(1),realmin));
scale = max(abs(equilibrium_state(1e6,b,par)),1); scale(1) = 1;
opts = odeset('RelTol',RelTol,'AbsTol',RelTol*scale,'NonNegative',2:10);
sol = ode15s(@(tt,y) rhs_log(tt,y,b,c,beta,par),[0 T],y0,opts);
t = sol.x; X = sol.y; X(1,:) = exp(X(1,:)); xEnd = X(:,end);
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

function draw_branch(ax,beta,A,stable,colour)
% Groups contiguous stretches of equal stability (keeps dash patterns).
if numel(A) < 2, return, end
changes = find(diff(stable) ~= 0);
starts = [1, changes+1]; ends = [changes, numel(A)];
for j = 1:numel(starts)
    idx = starts(j):ends(j);
    if numel(idx) < 2 && j < numel(starts), idx = [idx idx(end)+1]; end
    if stable(starts(j)), ls = '-'; else, ls = '--'; end
    plot(ax,beta(idx),A(idx),ls,'Color',colour,'LineWidth',1.8, ...
        'HandleVisibility','off');
end
end

function Aplus = domain_upper_endpoint(b,c,par,RA,c_th)
% Upper endpoint A_+ of D = {A>0 : H(A)>0} (Proposition 3).
b_th = par.mun*par.ra/(RA*par.K);
c_hat = c/c_th;
delta = RA^2*((b-b_th)^2-4*(c_hat-1)*b*b_th);
Aplus = par.K/(2*par.ra*b)*(RA*(b-b_th)+sqrt(max(delta,0)));
end

function v = ternary(c,a,b)
if c, v = a; else, v = b; end
end

function Au = unstable_burden(eqA)
% Weak response: three equilibria -> the middle one.
eqA = sort(eqA);
if numel(eqA) == 3, Au = eqA(2); else, Au = NaN; end
end

function [f,fA] = all_folds(b,c,par,RA)
% Sorted values of beta at the folds of B(A), and the corresponding A.
Amax = RA*par.K/par.ra;
Ag = logspace(-4,log10(Amax*(1-1e-12)),6000);
g = arrayfun(@(A) fold_condition(A,b,c,RA,par),Ag);
f = []; fA = [];
for i = 1:numel(Ag)-1
    if isfinite(g(i)) && isfinite(g(i+1)) && g(i)*g(i+1) < 0
        Af = fzero(@(A) fold_condition(A,b,c,RA,par),[Ag(i),Ag(i+1)]);
        f(end+1) = tumour_beta(Af,b,c,RA,par); %#ok<AGROW>
        fA(end+1) = Af; %#ok<AGROW>
    end
end
keep = isfinite(f) & f > 0;
f = f(keep); fA = fA(keep);
[f,ord] = sort(f); fA = fA(ord);
end

function eqA = tumour_equilibria(b,c,beta,par,RA)
Amax = RA*par.K/par.ra;
Ag = logspace(-6,log10(Amax*(1-1e-12)),6000);
g = arrayfun(@(A) tumour_beta(A,b,c,RA,par),Ag)-beta;
eqA = [];
for i = 1:numel(Ag)-1
    if isfinite(g(i)) && isfinite(g(i+1)) && g(i)*g(i+1) < 0
        eqA(end+1) = fzero(@(A) tumour_beta(A,b,c,RA,par)-beta, ...
                           [Ag(i),Ag(i+1)]); %#ok<AGROW>
    end
end
end

function g = fold_condition(A,b,c,RA,par)
[C,dlogC] = tumour_ctl(A,par);
N = par.rn/(par.mun+b*A);
H = RA-par.ra*A/par.K-c*N;
dH = -par.ra/par.K+c*par.rn*b/(par.mun+b*A)^2;
g = dH-H*dlogC;
if ~isfinite(C) || C <= 0, g = NaN; end
end

function beta = tumour_beta(A,b,c,RA,par)
C = tumour_ctl(A,par);
N = par.rn/(par.mun+b*A);
H = RA-par.ra*A/par.K-c*N;
beta = H/C;
end

function [C,dlogC] = tumour_ctl(A,par)
D = par.rd/(par.mud+par.gamma*A);
Da = par.gamma*A*D/(par.phid+par.muda+par.nu*A);
Dal = par.p*par.phid*Da/par.mudal;
Hv = par.rh/(par.muhv+par.sigmah*Dal);
Hl = par.sigmah*Hv*Dal/par.muh;
Cv = par.rc/(par.mucv+par.sigmac*Hl);
Cl = par.sigmac*Cv*Hl/(par.phic+par.mucl);
C = par.q*par.phic*Cl/(par.muc+par.rho*A);
dlogDa = 1/A-par.gamma/(par.mud+par.gamma*A) ...
    -par.nu/(par.phid+par.muda+par.nu*A);
dlogDal = dlogDa;
dlogHv = -par.sigmah*Dal/(par.muhv+par.sigmah*Dal)*dlogDal;
dlogHl = dlogHv+dlogDal;
dlogCv = -par.sigmac*Hl/(par.mucv+par.sigmac*Hl)*dlogHl;
dlogCl = dlogCv+dlogHl;
dlogC = dlogCl-par.rho/(par.muc+par.rho*A);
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

function J = full_jacobian(x,b,beta,c,par)
A=x(1); N=x(2); D=x(3); Da=x(4); Dal=x(5);
Hv=x(6); Hl=x(7); Cv=x(8); Cl=x(9); C=x(10);
J=zeros(10);
J(1,1)=par.ra*(1-2*A/par.K)-c*N-beta*C-par.mua;
J(1,2)=-c*A; J(1,10)=-beta*A;
J(2,1)=-b*N; J(2,2)=-(par.mun+b*A);
J(3,1)=-par.gamma*D; J(3,3)=-(par.mud+par.gamma*A);
J(4,1)=par.gamma*D-par.nu*Da; J(4,3)=par.gamma*A;
J(4,4)=-(par.phid+par.muda+par.nu*A);
J(5,4)=par.p*par.phid; J(5,5)=-par.mudal;
J(6,5)=-par.sigmah*Hv; J(6,6)=-(par.muhv+par.sigmah*Dal);
J(7,5)=par.sigmah*Hv; J(7,6)=par.sigmah*Dal; J(7,7)=-par.muh;
J(8,7)=-par.sigmac*Cv; J(8,8)=-(par.mucv+par.sigmac*Hl);
J(9,7)=par.sigmac*Cv; J(9,8)=par.sigmac*Hl;
J(9,9)=-(par.phic+par.mucl);
J(10,1)=-par.rho*C; J(10,9)=par.q*par.phic;
J(10,10)=-(par.muc+par.rho*A);
end