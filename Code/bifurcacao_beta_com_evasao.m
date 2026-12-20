function bifurcacao_beta_com_evasao
% BIFURCACAO_BETA_COM_EVASAO
% Parametric equilibrium diagrams A*(beta) for weak and strong tissue
% response, comparing four evasion levels E0--E3 at b = 1.63e-7
% (Fig. 5 of the manuscript), and the weak-response case below b_th
% (Fig. 7). Stability is determined from the Jacobian eigenvalues along
% beta = B(A). Populations as numbers of cells (Table 2).
%
% Run from MATLAB with:
%   bifurcacao_beta_com_evasao

%% Baseline parameters (Table 2 of the manuscript)
par.rn = 6.6e6;   par.rd = 5.0e2;   par.rh = 1.0e3;   par.rc = 1.0e3;
par.ra = 0.431;   par.mua = 0.143;  par.mun = 0.143;  par.mud = 0.01;
par.muda = 0.2;   par.mudal = 0.2;  par.muhv = 0.1;   par.muh = 0.3;
par.mucv = 0.1;   par.muc = 0.3;    par.mucl = 0.3;   par.K = 4.6e7;
par.gamma = 9.7e-8; par.phid = 0.9; par.phic = 0.9;
par.p = 0.5; par.q = 0.5; par.sigmah = 1.0e-5; par.sigmac = 3.0e-4;

RA   = par.ra-par.mua;
c_th = par.mun*RA/par.rn;
b_th = par.mun*par.ra/(RA*par.K);
c_values = [0.8,1.5]*c_th;
b_values = 1.63e-7;
beta_min = 1e-5;
beta_max = 1e-1;

% Evasion levels E0--E3 (Table 4) and fixed colours, shared by Figs. 5--7.
evasion_values = [0,0; ...
                  8.1e-7,2.0e-8; ...
                  2.6e-6,5.9e-8; ...
                  5.2e-6,1.18e-7];
nScenarios = size(evasion_values,1);
scenario_labels = cell(nScenarios,1);
for is = 1:nScenarios
    scenario_labels{is} = sprintf('E_%d: \\nu=%s, \\rho=%s',is-1, ...
        format_power10(evasion_values(is,1)), ...
        format_power10(evasion_values(is,2)));
end
scenarioColours = [0.00 0.00 0.00; ...   % E0 black
                   0.00 0.45 0.70; ...   % E1 blue
                   0.90 0.50 0.00; ...   % E2 orange
                   0.00 0.55 0.35];      % E3 green

% Figure style
fontName   = 'Arial';
fontAxes   = 14;
fontLegend = 12;
lineW      = 1.8;
yLow       = 1e1;                        % lower limit of the A* axis

eigTol = 1.0e-8;
balanceTol = 1.0e-8;
dataRows = zeros(0,8);   % c, b, nu, rho, beta, A, maxReEig, stabilityCode

outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Bifurcacao_Beta_Com_Evasao');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% Parametric branches beta = B(A)
A_max = RA*par.K/par.ra;
A_min = 1e-8;
nA = 5000;
A_values = [logspace(log10(A_min),log10(0.9*A_max),nA).'; ...
            A_max*(1-logspace(-1,-9,200)).'];
for ic = 1:numel(c_values)
    [Am,Ap] = domain_endpoints(b_values(1),c_values(ic),par,RA,c_th);
    A_values = [A_values; Ap*(1-logspace(-1,-12,800)).']; %#ok<AGROW>
    if Am > 0
        A_values = [A_values; Am*(1+logspace(-12,-1,800)).']; %#ok<AGROW>
    end
end
A_values = unique(A_values);
branches = cell(numel(c_values),nScenarios);
par_baseline = par; par_baseline.nu = 0; par_baseline.rho = 0;

for ic = 1:numel(c_values)
    c = c_values(ic);
    for is = 1:nScenarios
        par.nu  = evasion_values(is,1);
        par.rho = evasion_values(is,2);
        betaStable = nan(size(A_values));   AStable = nan(size(A_values));
        betaUnstable = nan(size(A_values)); AUnstable = nan(size(A_values));
        betaMarginal = nan(size(A_values)); AMarginal = nan(size(A_values));
        for ia = 1:numel(A_values)
            A = A_values(ia);
            [beta,C] = tumour_beta(A,b_values(1),c,RA,par);
            if ~isfinite(beta) || beta < beta_min || beta > beta_max || ...
                    ~isfinite(C) || C <= 0
                continue
            end
            xstar = equilibrium_state(A,b_values(1),par);
            balance = par.ra*(1-A/par.K)-par.mua-c*xstar(2)-beta*xstar(10);
            if abs(balance) > balanceTol, continue, end
            J = full_jacobian(xstar,b_values(1),beta,c,par);
            maxRe = max(real(eig(J)));
            if maxRe < -eigTol
                stabilityCode = 1;  betaStable(ia) = beta;   AStable(ia) = A;
            elseif maxRe > eigTol
                stabilityCode = -1; betaUnstable(ia) = beta; AUnstable(ia) = A;
            else
                stabilityCode = 0;  betaMarginal(ia) = beta; AMarginal(ia) = A;
            end
            dataRows(end+1,:) = [c,b_values(1),par.nu,par.rho,beta,A, ...
                                 maxRe,stabilityCode]; %#ok<AGROW>
        end
        branches{ic,is} = struct('betaStable',betaStable,'AStable',AStable, ...
            'betaUnstable',betaUnstable,'AUnstable',AUnstable, ...
            'betaMarginal',betaMarginal,'AMarginal',AMarginal);
    end
end

%% Figure 5: weak and strong tissue response
fig = figure('Color','w','Units','pixels','Position',[0 0 1350 650]);
movegui(fig,'center');
ax1 = axes(fig,'Position',[0.08 0.13 0.39 0.79]);
ax2 = axes(fig,'Position',[0.56 0.13 0.39 0.79]);
axesList = [ax1,ax2];
for ic = 1:numel(c_values)
    ax = axesList(ic);
    hold(ax,'on');
    for is = 1:nScenarios
        br = branches{ic,is};
        plot(ax,br.betaStable,br.AStable,'-','Color',scenarioColours(is,:), ...
            'LineWidth',lineW);
        plot(ax,br.betaUnstable,br.AUnstable,'--','Color',scenarioColours(is,:), ...
            'LineWidth',lineW);
        plot(ax,br.betaMarginal,br.AMarginal,'o','Color',scenarioColours(is,:), ...
            'MarkerFaceColor','w','MarkerSize',4,'LineStyle','none');
    end
    style_axes(ax,[beta_min,beta_max],[yLow,1.05*A_max]);
    set(ax,'XTick',10.^(-5:-1));
    xlabel(ax,'\beta');
    ylabel(ax,'Tumor burden A^*');
    if ic == 1
        title(ax,'(a) Weak tissue response, c = 0.8 c^{th}');
    else
        title(ax,'(b) Strong tissue response, c = 1.5 c^{th}');
    end
    hold(ax,'off');
end

% Legend in panel (b), in the empty region below the unstable branch.
hold(ax2,'on');
hScenario = gobjects(nScenarios,1);
for is = 1:nScenarios
    hScenario(is) = plot(ax2,nan,nan,'-','Color',scenarioColours(is,:), ...
        'LineWidth',lineW);
end
hStable   = plot(ax2,nan,nan,'k-','LineWidth',lineW);
hUnstable = plot(ax2,nan,nan,'k--','LineWidth',lineW);
hold(ax2,'off');
lg = legend(ax2,[hScenario;hStable;hUnstable], ...
    [scenario_labels;{'Stable';'Unstable'}], ...
    'NumColumns',2,'Location','south');
lg.ItemTokenSize = [26,18];

apply_fonts(fig,lg,fontName,fontAxes,fontLegend);

T = array2table(dataRows,'VariableNames', ...
    {'c','b','nu','rho','beta','A','maxRealEigenvalue','stabilityCode'});
writetable(T,fullfile(outdir,'ramos_beta_com_evasao.csv'));
save(fullfile(outdir,'ramos_beta_com_evasao.mat'), ...
     'T','par_baseline','c_th','c_values','b_values','beta_min','beta_max', ...
     'A_values','evasion_values','eigTol','balanceTol');
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(outdir,'bifurcacao_beta_com_evasao.png'),'-dpng','-r300');

%% Figure 7: weak response below b_th
b_sub  = 0.5*b_th;
c_weak = 0.8*c_th;
betaB_min = 1e-5;
betaB_max = 1e-2;
beta0 = 2.5e-4;
scenarioIdxB = 1:4;          % E0--E3 (use [1,3,4] to omit E1)
sMax = 2;

[~,ApB] = domain_endpoints(b_sub,c_weak,par,RA,c_th);
A_valuesB = unique([A_values; ApB*(1-logspace(-1,-12,800)).']);
subRowsBeta = zeros(0,8);

figB = figure('Color','w','Units','pixels','Position',[0 0 1350 650]);
movegui(figB,'center');
axB1 = axes(figB,'Position',[0.08 0.13 0.39 0.79]);
axB2 = axes(figB,'Position',[0.56 0.13 0.39 0.79]);

% Panel (a): A* against beta
hold(axB1,'on');
for iq = 1:numel(scenarioIdxB)
    is = scenarioIdxB(iq);
    par.nu  = evasion_values(is,1);
    par.rho = evasion_values(is,2);
    br = equilibrium_branch(b_sub,c_weak,par,RA,A_valuesB);
    [bs,As,bu,Au,bm,Am,rowsB] = classify_branch( ...
        br,b_sub,c_weak,par,betaB_min,betaB_max,eigTol);
    subRowsBeta = [subRowsBeta; ...
        [repmat(c_weak,size(rowsB,1),1),repmat(b_sub,size(rowsB,1),1), ...
         repmat(par.nu,size(rowsB,1),1),repmat(par.rho,size(rowsB,1),1),rowsB]]; %#ok<AGROW>
    plot(axB1,bs,As,'-','Color',scenarioColours(is,:),'LineWidth',lineW);
    plot(axB1,bu,Au,'--','Color',scenarioColours(is,:),'LineWidth',lineW);
    plot(axB1,bm,Am,'o','Color',scenarioColours(is,:), ...
        'MarkerFaceColor','w','MarkerSize',4,'LineStyle','none');
end
style_axes(axB1,[betaB_min,betaB_max],[yLow,1.05*A_max]);
set(axB1,'XTick',10.^(-5:-2));
xlabel(axB1,'\beta');
ylabel(axB1,'Tumor burden A^*');
title(axB1,['(a) b = 0.5 b^{th} = ' format_power10(b_sub)],'Interpreter','tex');

% Legend in panel (a), in the empty lower-left region
hScenarioB = gobjects(numel(scenarioIdxB),1);
for iq = 1:numel(scenarioIdxB)
    is = scenarioIdxB(iq);
    hScenarioB(iq) = plot(axB1,nan,nan,'-','Color',scenarioColours(is,:), ...
        'LineWidth',lineW);
end
hStableB   = plot(axB1,nan,nan,'k-','LineWidth',lineW);
hUnstableB = plot(axB1,nan,nan,'k--','LineWidth',lineW);
hold(axB1,'off');
legendB = legend(axB1,[hScenarioB;hStableB;hUnstableB], ...
    [scenario_labels(scenarioIdxB);{'Stable';'Unstable'}], ...
    'NumColumns',1,'Location','southwest');
legendB.ItemTokenSize = [26,18];

% Panel (b): A* along the E2 evasion ray at fixed beta
sVals = linspace(0,sMax,1000);
maxEquilibria = 5;
AeqGrid = nan(numel(sVals),maxEquilibria);
stableGrid = false(numel(sVals),maxEquilibria);
subRowsS = zeros(0,9);
for k = 1:numel(sVals)
    s = sVals(k);
    par.nu  = s*evasion_values(3,1);
    par.rho = s*evasion_values(3,2);
    br = equilibrium_branch(b_sub,c_weak,par,RA,A_valuesB);
    Aroots = sort(find_curve_crossings(br.A,br.beta,beta0),'ascend');
    if numel(Aroots) > maxEquilibria, Aroots = Aroots(1:maxEquilibria); end
    for ir = 1:numel(Aroots)
        Ai = Aroots(ir);
        xstar = equilibrium_state(Ai,b_sub,par);
        J = full_jacobian(xstar,b_sub,beta0,c_weak,par);
        maxRe = max(real(eig(J)));
        AeqGrid(k,ir) = Ai;
        stableGrid(k,ir) = maxRe < 0;
        subRowsS(end+1,:) = [s,c_weak,b_sub,par.nu,par.rho, ...
            beta0,Ai,maxRe,double(maxRe < 0)]; %#ok<AGROW>
    end
end

hold(axB2,'on');
plot(axB2,[1,1],[yLow,1.05*A_max],':','Color',[0.5 0.5 0.5],'LineWidth',1.1);
for ir = 1:maxEquilibria
    AS = AeqGrid(:,ir); AS(~stableGrid(:,ir)) = NaN;
    AU = AeqGrid(:,ir); AU(stableGrid(:,ir))  = NaN;
    plot(axB2,sVals,break_large_jumps(AS),'-','Color',scenarioColours(3,:), ...
        'LineWidth',lineW);
    plot(axB2,sVals,break_large_jumps(AU),'--','Color',scenarioColours(3,:), ...
        'LineWidth',lineW);
end
hold(axB2,'off');
style_axes(axB2,[0,sMax],[yLow,1.05*A_max]);
set(axB2,'XScale','linear','XTick',0:0.5:sMax, ...
    'XTickLabel',{'0','0.5','1 (E_2)','1.5','2 (E_3)'});
xlabel(axB2,'Evasion scale s, (\nu,\rho) = s(\nu_{E_2},\rho_{E_2})');
ylabel(axB2,'Tumor burden A^*');
title(axB2,'(b) \beta = 2.5\times10^{-4}','Interpreter','tex');

apply_fonts(figB,legendB,fontName,fontAxes,fontLegend);

TBeta = array2table(subRowsBeta,'VariableNames', ...
    {'c','b','nu','rho','beta','A','maxRealEigenvalue','stabilityCode'});
TS = array2table(subRowsS,'VariableNames', ...
    {'s','c','b','nu','rho','beta','A','maxRealEigenvalue','isStable'});
writetable(TBeta,fullfile(outdir,'figura_B_equilibrios_beta.csv'));
writetable(TS,fullfile(outdir,'figura_B_equilibrios_s.csv'));
save(fullfile(outdir,'figura_B_subthreshold.mat'), ...
    'TBeta','TS','b_th','b_sub','c_weak','betaB_min','betaB_max', ...
    'beta0','sVals','A_values','scenarioIdxB','evasion_values');
set(figB,'PaperPositionMode','auto');
print(figB,fullfile(outdir,'figura_B_subthreshold.png'),'-dpng','-r300');

fprintf('c_th = %.10g\nb = %.10g\n',c_th,b_values(1));
fprintf('Saved Figures 5 and 7 and branch data to: %s\n',outdir);
end

%% =====================================================================
function style_axes(ax,xl,yl)
% Log axes with a tiny margin so that the end ticks (e.g. 10^-5) are kept.
set(ax,'XScale','log','YScale','log','XMinorGrid','off','YMinorGrid','off', ...
    'YTick',10.^(1:2:7));
xlim(ax,xl.*[0.999 1.001]); ylim(ax,yl);
grid(ax,'on'); box(ax,'on');
end

function apply_fonts(fig,lg,fontName,fontAxes,fontLegend)
set(findall(fig,'-property','FontName'),'FontName',fontName);
set(findall(fig,'-property','FontSize'),'FontSize',fontAxes);
set(lg,'FontSize',fontLegend);
end

function [beta,C] = tumour_beta(A,b,c,RA,par)
C = tumour_ctl(A,par);
N = par.rn./(par.mun+b.*A);
H = RA-par.ra.*A./par.K-c.*N;
beta = H./C;
end

function br = equilibrium_branch(b,c,par,RA,A_values)
[beta,C] = tumour_beta(A_values,b,c,RA,par);
br = struct('A',A_values,'beta',beta,'C',C);
end

function [betaStable,AStable,betaUnstable,AUnstable, ...
          betaMarginal,AMarginal,rows] = ...
    classify_branch(br,b,c,par,betaMin,betaMax,eigTol)
betaStable = nan(size(br.A));   AStable = nan(size(br.A));
betaUnstable = nan(size(br.A)); AUnstable = nan(size(br.A));
betaMarginal = nan(size(br.A)); AMarginal = nan(size(br.A));
rows = zeros(0,4);
for ia = 1:numel(br.A)
    beta = br.beta(ia);
    A = br.A(ia);
    if ~isfinite(beta) || beta < betaMin || beta > betaMax || ...
            ~isfinite(br.C(ia)) || br.C(ia) <= 0
        continue
    end
    xstar = equilibrium_state(A,b,par);
    J = full_jacobian(xstar,b,beta,c,par);
    maxRe = max(real(eig(J)));
    if maxRe < -eigTol
        stabilityCode = 1;  betaStable(ia) = beta;   AStable(ia) = A;
    elseif maxRe > eigTol
        stabilityCode = -1; betaUnstable(ia) = beta; AUnstable(ia) = A;
    else
        stabilityCode = 0;  betaMarginal(ia) = beta; AMarginal(ia) = A;
    end
    rows(end+1,:) = [beta,A,maxRe,stabilityCode]; %#ok<AGROW>
end
end

function Aroots = find_curve_crossings(A_values,beta_values,beta0)
g = beta_values-beta0;
pairFinite = isfinite(g(1:end-1)) & isfinite(g(2:end));
crossingIndices = find(pairFinite & g(1:end-1).*g(2:end)<0);
exactIndices = find(isfinite(g) & g==0);
Aroots = A_values(exactIndices);
for ii = 1:numel(crossingIndices)
    i = crossingIndices(ii);
    t = g(i)/(g(i)-g(i+1));
    Ai = exp(log(A_values(i)) + t*(log(A_values(i+1))-log(A_values(i))));
    Aroots(end+1,1) = Ai; %#ok<AGROW>
end
Aroots = sort(Aroots(:));
if numel(Aroots)>1
    keep = [true;abs(diff(log(Aroots)))>1e-8];
    Aroots = Aroots(keep);
end
end

function Aplot = break_large_jumps(Aplot)
for i = 2:numel(Aplot)
    if isfinite(Aplot(i-1)) && isfinite(Aplot(i)) && ...
            abs(log(Aplot(i)/Aplot(i-1))) > 1
        Aplot(i) = NaN;
    end
end
end

function C = tumour_ctl(A,par)
D = par.rd./(par.mud+par.gamma.*A);
Da = (par.gamma.*A.*D)./(par.phid+par.muda+par.nu.*A);
Dal = (par.p*par.phid.*Da)./par.mudal;
Hv = par.rh./(par.muhv+par.sigmah.*Dal);
Hl = (par.sigmah.*Hv.*Dal)./par.muh;
Cv = par.rc./(par.mucv+par.sigmac.*Hl);
Cl = (par.sigmac.*Cv.*Hl)./(par.phic+par.mucl);
C = (par.q*par.phic.*Cl)./(par.muc+par.rho.*A);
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
Hv=x(6); Hl=x(7); Cv=x(8); C=x(10);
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

function label = format_power10(value)
if value == 0
    label = '0';
    return
end
exponent = floor(log10(abs(value)));
mantissa = value/10^exponent;
if abs(mantissa-1) < 1.0e-10
    label = sprintf('10^{%d}',exponent);
else
    label = sprintf('%.3g\\times10^{%d}',mantissa,exponent);
end
end

function [Aminus,Aplus] = domain_endpoints(b,c,par,RA,c_th)
% Endpoints of D = {A>0 : H(A)>0} (Proposition 3).
% For c < c_th, A_- = 0 and only A_+ is returned as positive.
b_th = par.mun*par.ra/(RA*par.K);
c_hat = c/c_th;
delta = RA^2*((b-b_th)^2-4*(c_hat-1)*b*b_th);
if c_hat > 1 && delta <= 0
    error('Para c>c_th, o dominio tumoral exige b>b_Delta(c).');
end
Aplus = par.K/(2*par.ra*b)*(RA*(b-b_th)+sqrt(max(delta,0)));
if c_hat > 1
    Aminus = par.K/(2*par.ra*b)*(RA*(b-b_th)-sqrt(delta));
else
    Aminus = 0;
end
if ~(Aplus > 0 && (c_hat <= 1 || Aminus > 0))
    error('Os parametros nao produziram o dominio de A esperado.');
end
end