function mapa_comparativo_curvas_dobra_evasao
% MAPA_COMPARATIVO_CURVAS_DOBRA_EVASAO
% Fold curves in the (beta,b) plane for weak and strong tissue response,
% comparing the baseline model with three increasing evasion combinations.
%
% Folds are computed from beta(A;b,c,nu,rho) at positive equilibria and
% satisfy d beta/dA = 0. This is equivalent to P5(A)=0 and dP5/dA=0.
% The C_d compartment is downstream when tau=0 and does not affect these
% fold curves or the stability of the reduced 10-dimensional subsystem.
%
% Run from MATLAB with:
%   mapa_comparativo_curvas_dobra_evasao
%
% One black-and-white figure is saved with weak and strong response panels.
% The fold points are also exported to MAT and CSV files.

%% Baseline parameters (Table 2 of the manuscript, numbers of cells)
par.rn = 6.6e6;
par.rd = 5.0e2;
par.rh = 1.0e3;
par.rc = 1.0e3;
par.ra = 0.431;
par.mua = 0.143;
par.mun = 0.143;
par.mud = 0.01;
par.muda = 0.2;
par.mudal = 0.2;
par.muhv = 0.1;
par.muh = 0.3;
par.mucv = 0.1;
par.muc = 0.3;
par.mucl = 0.3;
par.K = 4.6e7;
par.gamma = 9.7e-8;
par.phid = 0.9;
par.phic = 0.9;
par.p = 0.5;
par.q = 0.5;
par.sigmah = 1.0e-5;
par.sigmac = 3.0e-4;

RA = par.ra-par.mua;
c_th = par.mun*RA/par.rn;
b_th = par.mun*par.ra/(RA*par.K);
c_values = [0.8,1.5]*c_th;

% Baseline plus three jointly increasing evasion scenarios
% (same proportions as before relative to the Table 2 reference E_2).
evasion_values = [0,0; ...
                  8.1e-7,2.0e-8; ...
                  2.6e-6,5.9e-8; ...
                  5.2e-6,1.18e-7];
scenario_labels = cell(size(evasion_values,1),1);
for is = 1:size(evasion_values,1)
    scenario_labels{is} = sprintf('E_%d: \\nu=%s, \\rho=%s',is-1, ...
        format_parameter(evasion_values(is,1)), ...
        format_parameter(evasion_values(is,2)));
end
scenario_colors = [0.00 0.00 0.00; ...   % E_0 (no evasion)
                   0.00 0.45 0.70; ...   % E_1
                   0.90 0.62 0.00; ...   % E_2 (reference)
                   0.80 0.10 0.12];      % E_3
line_styles = {'--',':','-.','-'};

%% Parameter and tumour-burden grids
nbBase = 251;
b_min = 0.3*b_th;
b_max = 5e-7;              % ~107 b_th (same relative range as before)
b_values = logspace(log10(b_min),log10(b_max),nbBase);
b_values = unique([b_values,b_th]);
% Refine the b grid just above b_Delta(c) for the strong response,
% where beta_* -> 0 as b -> b_Delta.
chat_s = c_values(2)/c_th;
b_delta_s = b_th*(sqrt(chat_s)+sqrt(chat_s-1))^2;
b_values = unique([b_values, b_delta_s*(1+logspace(-8,-1,60))]);

beta_min = 1e-5;
beta_max = 1e-1;
A_max = RA*par.K/par.ra;
A_min = max(1.0e-10,A_max*1.0e-12);
nA = 1600;
A_values = logspace(log10(A_min),log10(A_max*(1-1.0e-10)),nA);
maxFoldsPerB = 8;
nScenarios = size(evasion_values,1);
nResponse = numel(c_values);
foldA = nan(numel(b_values),maxFoldsPerB,nScenarios,nResponse);
foldBeta = nan(size(foldA));
foldRows = zeros(0,6);

%% Locate folds for each b, c, nu and rho
for is = 1:nScenarios
    par.nu = evasion_values(is,1);
    par.rho = evasion_values(is,2);
    for ic = 1:nResponse
        c = c_values(ic);
        for ib = 1:numel(b_values)
            b = b_values(ib);
            gValues = zeros(size(A_values));
            for ia = 1:numel(A_values)
                gValues(ia) = fold_condition(A_values(ia),b,c,RA,par);
            end

            A_folds = [];
            for ia = 1:numel(A_values)-1
                g1 = gValues(ia);
                g2 = gValues(ia+1);
                if ~isfinite(g1) || ~isfinite(g2)
                    continue
                end
                if g1 == 0
                    A_candidate = A_values(ia);
                elseif g1*g2 < 0
                    try
                        A_candidate = fzero( ...
                            @(A) fold_condition(A,b,c,RA,par), ...
                            [A_values(ia),A_values(ia+1)]);
                    catch
                        continue
                    end
                else
                    continue
                end

                if A_candidate <= 0 || A_candidate >= A_max
                    continue
                end
                if isempty(A_folds) || all(abs(A_folds-A_candidate) > ...
                        1.0e-7*max(1,abs(A_candidate)))
                    [beta_candidate,~] = tumour_beta(A_candidate,b,c,RA,par);
                    if isfinite(beta_candidate) && beta_candidate >= beta_min
                        A_folds(end+1) = A_candidate; %#ok<AGROW>
                    end
                end
            end

            A_folds = sort(A_folds);
            for jf = 1:min(numel(A_folds),maxFoldsPerB)
                A_fold = A_folds(jf);
                [beta_fold,~] = tumour_beta(A_fold,b,c,RA,par);
                foldA(ib,jf,is,ic) = A_fold;
                foldBeta(ib,jf,is,ic) = beta_fold;
                foldRows(end+1,:) = ...
                    [c,par.nu,par.rho,b,A_fold,beta_fold]; %#ok<AGROW>
            end
        end
    end
end

%% Plot the fold curves
fig = figure('Color','w','Position',[100 100 1350 700]);
ax1 = gobjects(1);
ax2 = gobjects(1);
scenarioHandles = gobjects(nScenarios,1);
for ic = 1:nResponse
    ax = subplot(1,2,ic);
    if ic == 1
        ax1 = ax;
    else
        ax2 = ax;
    end
    hold(ax,'on');
    if ic == 1
                hBth = plot(ax,[beta_min,beta_max],[b_th,b_th],':', ...
            'Color',[0.45 0.45 0.45],'LineWidth',1.6);
    else
        chat = c_values(ic)/c_th;
        b_delta = b_th*(sqrt(chat)+sqrt(chat-1))^2;
        hBd = plot(ax,[beta_min,beta_max],[b_delta,b_delta],'--', ...
            'Color',[0.15 0.55 0.15],'LineWidth',1.5);
    end
    hLegend = gobjects(nScenarios,1);
    for is = nScenarios:-1:1
        for jf = 1:maxFoldsPerB
            yFold = foldBeta(:,jf,is,ic);
            if ~any(isfinite(yFold))
                continue
            end
                        h = plot(ax,yFold,b_values(:),line_styles{is}, ...
                'Color',scenario_colors(is,:),'LineWidth',1.8);
            if ~isgraphics(hLegend(is))
                hLegend(is) = h;
            end
        end
    end
    set(ax,'XScale','log','YScale','log');
    xlim(ax,[1e-5,1e-1]);
    ylim(ax,[b_min,b_max]);
    xlabel(ax,'\beta');
    ylabel(ax,'b');
    if c_values(ic) < c_th
        title(ax,'(a) Weak tissue response, c = 0.8 c^{th}');
    else
        title(ax,'(b) Strong tissue response, c = 1.5 c^{th}');
    end
    grid(ax,'on');
    set(ax,'XMinorGrid','off','YMinorGrid','off');
    box(ax,'on');
    if ic == 1
        scenarioHandles = hLegend;
         text(ax,1.8e-5,2.5e-7,{'lower','folds \rightarrow'}, ...
        'FontSize',11,'HorizontalAlignment','left');
        text(ax,1.5e-3,2.5e-7,'upper folds', ...
          'FontSize',11,'HorizontalAlignment','left');
    end
    hold(ax,'off');
end

% Taller panels: the legend now sits inside panel (b), below b_Delta(c)
ax1.Position = [0.07 0.11 0.40 0.80];
ax2.Position = [0.55 0.11 0.40 0.80];

% After the loop, hLegend holds the scenario handles of panel (b) (ic = 2).
% b^th is drawn only in panel (a), so a dummy line is added to panel (b).
hold(ax2,'on');
hBthLegend = plot(ax2,nan,nan,':','Color',[0.45 0.45 0.45],'LineWidth',1.6);
hold(ax2,'off');
validScenario = isgraphics(hLegend);
lg = legend(ax2,[hBthLegend;hBd;hLegend(validScenario)], ...
    [{'b^{th}';'b_{\Delta}(c)'}; ...
     scenario_labels(validScenario)], ...
    'NumColumns',2,'Location','south','FontSize',10);
lg.ItemTokenSize = [22,18];
outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Dobras_Evasao');
if ~exist(outdir,'dir'), mkdir(outdir); end
set(fig,'PaperPositionMode','auto');
set(findall(fig,'-property','FontSize'),'FontSize',14);
set(lg,'FontSize',10);
lg.ItemTokenSize = [22,18];   % shorter line samples in the legend
print(fig,fullfile(outdir,'mapa_comparativo_curvas_dobra_evasao.png'), ...
      '-dpng','-r220');

T = array2table(foldRows,'VariableNames', ...
    {'c','nu','rho','b','A_fold','beta_fold'});
writetable(T,fullfile(outdir,'pontos_dobra_evasao.csv'));
par_baseline = par;
par_baseline.nu = 0;
par_baseline.rho = 0;
save(fullfile(outdir,'curvas_dobra_evasao.mat'), ...
     'par_baseline','c_th','b_th','c_values','b_values','evasion_values', ...
     'foldA','foldBeta','foldRows','scenario_labels','beta_max');

fprintf('c_th = %.10g; b_th = %.10g\n',c_th,b_th);
fprintf('Saved fold comparison to: %s\n',outdir);
end

function g = fold_condition(A,b,c,RA,par)
[C,dlogC] = tumour_ctl(A,par);
N = par.rn/(par.mun+b*A);
H = RA-par.ra*A/par.K-c*N;
dH = -par.ra/par.K+c*par.rn*b/(par.mun+b*A)^2;
g = dH-H*dlogC;
if ~isfinite(C) || C <= 0
    g = NaN;
end
end

function [beta,C] = tumour_beta(A,b,c,RA,par)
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

function label = format_parameter(x)
if x == 0
    label = '0';
else
    exponent = floor(log10(abs(x)));
    mantissa = x/10^exponent;
    label = sprintf('%.1f\\times10^{%d}',mantissa,exponent);
end
end
