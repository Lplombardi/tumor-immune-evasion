function secao4_bacias
% SECAO4_BACIAS
% Section 4.3: critical initial tumour burden A_c along the homeostatic
% line of initial conditions, as a function of the evasion scale s, for
% three values of the CTL killing rate beta. The unstable tumour
% equilibrium A^- of the same parameter set is shown for comparison.
%
% Evasion scale s (as in Fig. 7b of the manuscript):
%   (nu, rho) = s * (nu_E2, rho_E2),  nu_E2 = 2.6e-6, rho_E2 = 5.9e-8,
%   s = 0 -> E0 (no evasion), s = 1 -> E2 (Table 2), s = 2 -> E3.
%
% Initial condition: homeostasis (tumour-free state P0: N, D, Hv, Cv at
% r/mu, all activated populations zero) plus A0 tumour cells.
% A_c = smallest A0 whose trajectory reaches the escape state; it is the
% point where the separatrix (boundary of the basins) crosses this line
% of initial conditions. It is NOT the whole basin, and it differs from
% the unstable equilibrium A^-, which is another point of the separatrix.
%
% Cases (column 'flag' of the CSV):
%   0  regular: A_c finite;
%   1  escape already from A0 = 1 cell (A_c = 0);
%   2  escape state exists but no A0 < A_+ reaches it from homeostasis
%      (A_c = Inf; drawn as a gap between the dashed and solid curves);
%   3  no escape state for this (beta, s) (control-only or tumour-free-only);
%      A_c = Inf and A^- = NaN.
%
% Numerics: the tumour equation is integrated in log(A) (troughs can be
% many orders of magnitude below one cell); ode15s, RelTol = 1e-9,
% AbsTol scaled by population size. The outcome is classified at
% t = Tend by A(Tend) > A^- (escape) or not (control / tumour-free).
% Bisection in log(A0) until the bracket is narrower than 0.1%.
%
% Populations as numbers of cells (Table 2 of the manuscript).
% Run from MATLAB with:  secao4_bacias
% Results are saved in ../Resultados_Secao4_Bacias/.

%% Parameters (Table 2 of the manuscript)
par = baseline_parameters();
RA = par.ra-par.mua;
c_th = par.mun*RA/par.rn;
b = 1.63e-7;                       % b/b_th ~ 35, as in Figs. 2 and 5
c_values = [0.8,1.5]*c_th;
nuE2 = 2.6e-6; rhoE2 = 5.9e-8;     % reference evasion (E2)

beta_values = [3e-4,1e-3,3e-3];    % same three values in both panels
s_values = [0,0.01,0.02,0.05,0.10:0.10:2.0];

num.Tend = 3000;          % days
num.RelTol = 1e-9;
num.logTol = 1e-3;        % bisection stops when log(A_hi/A_lo) < 1e-3
num.convTol = 0.01;       % |Delta log A| over the last 5% of the run

% Sequential single-hue palette (light -> dark with increasing beta).
% Deliberately different from the E0--E3 colours of Figs. 5 and 6.
betaColours = [0.267 0.005 0.329; ...
               0.128 0.567 0.551; ...
               0.369 0.789 0.383];

outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Secao4_Bacias');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Computation
% Columns: c, beta, s, nu, rho, A_c, A_unstable, flag, converged, minA_at_Ac
rows = zeros(0,10);
for ic = 1:numel(c_values)
    c = c_values(ic);
    for ib = 1:numel(beta_values)
        beta = beta_values(ib);
        for is = 1:numel(s_values)
            s = s_values(is);
            par.nu = s*nuE2;
            par.rho = s*rhoE2;
            [Ac,Au,flag,conv,minA] = critical_burden(b,c,beta,par,RA,c_th,num);
            rows(end+1,:) = [c,beta,s,par.nu,par.rho,Ac,Au,flag,conv,minA]; %#ok<AGROW>
            fprintf('c=%.1fc_th beta=%.0e s=%.2f  A_c=%-10.4g A^-=%-10.4g flag=%d\n', ...
                c/c_th,beta,s,Ac,Au,flag);
        end
    end
end
if any(rows(:,9) == 0)
    warning('Some trajectories did not converge by Tend = %g days.',num.Tend);
end

%% Figure
fig = figure('Color','w','Position',[100 100 1350 600]);
axs = gobjects(1,2);
yLow = Inf; yHigh = 0;
for ic = 1:numel(c_values)
    ax = subplot(1,2,ic); axs(ic) = ax; hold(ax,'on');
    c = c_values(ic);
    for ib = 1:numel(beta_values)
        sel = rows(:,1) == c & rows(:,2) == beta_values(ib);
        sS = rows(sel,3); Ac = rows(sel,6); Au = rows(sel,7);
        AcPlot = Ac; AcPlot(~isfinite(AcPlot) | AcPlot <= 0) = NaN;
        mk = {'o','s','^'};
        idxMk = find(ismember(round(sS*100),[50 100 150 200]));
        plot(ax,sS,AcPlot,'-','Color',betaColours(ib,:),'LineWidth',2.0, ...
            'Marker',mk{ib},'MarkerIndices',idxMk, ...
            'MarkerFaceColor',betaColours(ib,:),'MarkerSize',6);
        plot(ax,sS,Au,'--','Color',betaColours(ib,:),'LineWidth',1.4);
        yLow = min([yLow; Au(isfinite(Au)); AcPlot(isfinite(AcPlot))]);
    end
    [~,Aplus] = domain_endpoints(b,c,par,RA,c_th);
    plot(ax,[s_values(1) s_values(end)],[Aplus Aplus],':', ...
        'Color',[0.45 0.45 0.45],'LineWidth',1.1);
    yHigh = max(yHigh,Aplus);
    if c < c_th
        title(ax,'(a) Weak tissue response, $c = 0.8\,c^{th}$','Interpreter','latex');
    else
        title(ax,'(b) Strong tissue response, $c = 1.5\,c^{th}$','Interpreter','latex');
    end
    set(ax,'YScale','log'); grid(ax,'on'); box(ax,'on');
    set(ax,'XMinorGrid','off','YMinorGrid','off');
    xlabel(ax,'Evasion scale $s$, $(\nu,\rho) = s\,(\nu_{E_2},\rho_{E_2})$', ...
        'Interpreter','latex');
    ylabel(ax,'Initial tumour burden $A_0$','Interpreter','latex');
    hold(ax,'off');
end
% Common y range and E2/E3 markers
yl = [10^floor(log10(0.7*yLow)), 1.6*yHigh];
for ic = 1:2
    ax = axs(ic); hold(ax,'on');
    ylim(ax,yl); xlim(ax,[s_values(1) s_values(end)]);
    for sv = [1 2]
        plot(ax,[sv sv],yl,':','Color',[0.6 0.6 0.6],'LineWidth',1.0);
        text(ax,sv,yl(2)/1.15,sprintf('$E_%d$',2*(sv==1)+3*(sv==2)), ...
            'Interpreter','latex','HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontSize',12);
    end
    text(ax,0.02,yHigh*1.12,'$A_+$','Interpreter','latex', ...
        'VerticalAlignment','bottom','FontSize',11,'Color',[0.35 0.35 0.35]);
    hold(ax,'off');
end

% Single legend below the panels: colour = beta, line style = quantity
ax = axs(2); hold(ax,'on');
hB = gobjects(numel(beta_values),1);
labB = cell(numel(beta_values),1);
for ib = 1:numel(beta_values)
    hB(ib) = plot(ax,nan,nan,'-','Color',betaColours(ib,:),'LineWidth',2.0, ...
    'Marker',mk{ib},'MarkerFaceColor',betaColours(ib,:),'MarkerSize',6);
    labB{ib} = sprintf('$\\beta = %s$',latex_power10(beta_values(ib)));
end
hAc = plot(ax,nan,nan,'k-','LineWidth',2.0);
hAu = plot(ax,nan,nan,'k--','LineWidth',1.4);
hold(ax,'off');
lg = legend(ax,[hB;hAc;hAu], ...
    [labB;{'$A_c$ (homeostatic start)';'$A^-$ (unstable equilibrium)'}], ...
    'Interpreter','latex','Orientation','horizontal','FontSize',11);
set(axs(1),'Position',[0.07 0.20 0.40 0.70]);
set(axs(2),'Position',[0.56 0.20 0.40 0.70]);
set(lg,'Units','normalized','Position',[0.15 0.03 0.70 0.05]);

set(fig,'PaperPositionMode','auto');
set(findall(fig,'-property','FontSize'),'FontSize',13);
set(lg,'FontSize',11);
print(fig,fullfile(outdir,'secao4_Ac_evasao.png'),'-dpng','-r220');

%% Save data
T = array2table(rows,'VariableNames',{'c','beta','s','nu','rho','A_c', ...
    'A_unstable','flag','converged','minA_at_Ac'});
writetable(T,fullfile(outdir,'secao4_Ac_evasao.csv'));
save(fullfile(outdir,'secao4_bacias.mat'),'rows','par','c_th','c_values', ...
     'b','beta_values','s_values','nuE2','rhoE2','num');

%% Summary for the text
fprintf('\nSummary (for Section 4.3)\n');
for ic = 1:2
    for ib = 1:numel(beta_values)
        sel = rows(:,1) == c_values(ic) & rows(:,2) == beta_values(ib);
        sS = rows(sel,3); Ac = rows(sel,6); Au = rows(sel,7); fl = rows(sel,8);
        sEsc = sS(find(isfinite(Au),1));           % escape state appears
        sReach = sS(find(fl == 0,1));               % reachable from homeostasis
        Ac0 = Ac(sS == 0); Ac1 = Ac(sS == 1); Au1 = Au(sS == 1);
        fprintf(['c=%.1fc_th beta=%.0e: escape exists from s=%.2f; reachable ' ...
                 'from s=%.2f; A_c(s=0)=%.3g; A_c(E2)=%.3g; A_c/A^-(E2)=%.2f\n'], ...
            c_values(ic)/c_th,beta_values(ib),empty_nan(sEsc),empty_nan(sReach), ...
            Ac0,Ac1,Ac1/Au1);
    end
end
fprintf('Saved Section 4.3 results to: %s\n',outdir);
end

%% ======================================================================
function par = baseline_parameters()
par.rn = 6.6e6;  par.rd = 5.0e2;  par.rh = 1.0e3;  par.rc = 1.0e3;
par.ra = 0.431;  par.mua = 0.143; par.mun = 0.143; par.mud = 0.01;
par.muda = 0.2;  par.mudal = 0.2; par.muhv = 0.1;  par.muh = 0.3;
par.mucv = 0.1;  par.muc = 0.3;   par.mucl = 0.3;  par.K = 4.6e7;
par.gamma = 9.7e-8; par.phid = 0.9; par.phic = 0.9;
par.p = 0.5; par.q = 0.5; par.sigmah = 1.0e-5; par.sigmac = 3.0e-4;
par.nu = 0; par.rho = 0;
end

function [Ac,Au,flag,conv,minAc] = critical_burden(b,c,beta,par,RA,c_th,num)
% Critical initial burden from homeostasis, by bisection in log(A0).
Ac = Inf; Au = NaN; flag = 3; conv = 1; minAc = NaN;
eqA = tumour_equilibria(b,c,beta,par,RA);
Au = unstable_burden(eqA,c,c_th);
if isnan(Au)
    % Weak response with a single equilibrium: it is the escape state if
    % beta lies below the lower fold (escape only), otherwise control only.
    if c < c_th && numel(eqA) == 1 && beta < lower_fold(b,c,par,RA)
        Ac = 0; flag = 1;
    end
    return
end
Amax = 0.999*RA*par.K/par.ra;
[eLo,~,cLo] = escapes(1,b,c,beta,par,num,Au);
if eLo, Ac = 0; flag = 1; conv = cLo; return, end
[eHi,~,cHi] = escapes(Amax,b,c,beta,par,num,Au);
if ~eHi, Ac = Inf; flag = 2; conv = cHi; return, end
lo = 0; hi = log(Amax); flag = 0;
while hi-lo > num.logTol
    mid = 0.5*(lo+hi);
    [e,mA,cv] = escapes(exp(mid),b,c,beta,par,num,Au);
    conv = conv && cv;
    if e, hi = mid; else, lo = mid; minAc = mA; end
end
Ac = exp(hi);
end

function [esc,minA,conv] = escapes(A0,b,c,beta,par,num,Au)
x0 = [A0; par.rn/par.mun; par.rd/par.mud; 0; 0; par.rh/par.muhv; 0; ...
      par.rc/par.mucv; 0; 0];
[Af,minA,conv] = simulate(x0,b,c,beta,par,num);
esc = Af > Au;
end

function [Af,minA,conv] = simulate(x0,b,c,beta,par,num)
y0 = x0; y0(1) = log(max(x0(1),realmin));
scale = max(abs(equilibrium_state(1e6,b,par)),1); scale(1) = 1;
opts = odeset('RelTol',num.RelTol,'AbsTol',num.RelTol*scale, ...
              'NonNegative',2:10);
sol = ode15s(@(t,y) rhs_log(t,y,b,c,beta,par),[0 num.Tend],y0,opts);
logA = sol.y(1,:);
Af = exp(logA(end));
minA = exp(min(logA));
tLate = sol.x >= 0.95*num.Tend;
conv = all(abs(logA(tLate)-logA(end)) < num.convTol);
end

function dy = rhs_log(~,y,b,c,beta,par)
% Reduced order [A,N,D,Da,Dal,Hv,Hl,Cv,Cl,C]; y(1) = log(A).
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

function Au = unstable_burden(eqA,c,c_th)
% Weak: three equilibria -> the middle one. Strong: two -> the lower one.
eqA = sort(eqA);
if c < c_th
    if numel(eqA) == 3, Au = eqA(2); else, Au = NaN; end
else
    if numel(eqA) == 2, Au = eqA(1); else, Au = NaN; end
end
end

function eqA = tumour_equilibria(b,c,beta,par,RA)
% Roots of B(A) = beta on a fine log grid, refined with fzero.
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

function betaL = lower_fold(b,c,par,RA)
% Smallest fold value of B(A) (lower fold in the weak regime).
Amax = RA*par.K/par.ra;
Ag = logspace(-4,log10(Amax*(1-1e-12)),6000);
g = arrayfun(@(A) fold_condition(A,b,c,RA,par),Ag);
vals = [];
for i = 1:numel(Ag)-1
    if isfinite(g(i)) && isfinite(g(i+1)) && g(i)*g(i+1) < 0
        Af = fzero(@(A) fold_condition(A,b,c,RA,par),[Ag(i),Ag(i+1)]);
        vals(end+1) = tumour_beta(Af,b,c,RA,par); %#ok<AGROW>
    end
end
vals = vals(isfinite(vals) & vals > 0);
if isempty(vals), betaL = 0; else, betaL = min(vals); end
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

function [Aminus,Aplus] = domain_endpoints(b,c,par,RA,c_th)
% Endpoints of D = {A>0 : H(A)>0} (Proposition 3).
b_th = par.mun*par.ra/(RA*par.K);
c_hat = c/c_th;
delta = RA^2*((b-b_th)^2-4*(c_hat-1)*b*b_th);
Aplus = par.K/(2*par.ra*b)*(RA*(b-b_th)+sqrt(max(delta,0)));
if c_hat > 1
    Aminus = par.K/(2*par.ra*b)*(RA*(b-b_th)-sqrt(max(delta,0)));
else
    Aminus = 0;
end
end

function label = latex_power10(value)
exponent = floor(log10(abs(value)));
mantissa = value/10^exponent;
if abs(mantissa-1) < 1e-10
    label = sprintf('10^{%d}',exponent);
else
    label = sprintf('%g\\times10^{%d}',mantissa,exponent);
end
end

function v = empty_nan(x)
if isempty(x), v = NaN; else, v = x; end
end