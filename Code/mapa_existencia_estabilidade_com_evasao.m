function mapa_existencia_estabilidade_com_evasao
% MAPA_EXISTENCIA_ESTABILIDADE_COM_EVASAO
% Numerical maps of positive tumour equilibria in the baseline model:
% tumour evasion through dendritic-cell disruption (nu) and CTL inactivation
% (rho), with no clonal expansion and no Treg cells.
%
% Parameter convention: Table 2 of the manuscript (populations as numbers
% of cells). c is fixed at 0.8*c_th and 1.5*c_th.
% The b and beta ranges are sampled/plotted logarithmically.
%
% Run from MATLAB with:
%   mapa_existencia_estabilidade_com_evasao
%
% Two PNG panels are saved: one per c value, each with existence/stability
% maps, baseline reference levels, and numerically located fold curves.
% Equilibrium and fold data are also saved as MAT and CSV files.

%% Baseline parameters (Table 2 of the manuscript)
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

% Evasion parameters: reference values of Table 2.
% Clonal expansion, Treg cells, and CTL return are absent: tau=theta_h=theta_c=0.
par.nu = 2.6e-6;
par.rho = 5.9e-8;
RA = par.ra - par.mua;
c_th = par.mun*RA/par.rn;
c_values = [0.8, 1.5]*c_th;
b_th = par.mun*par.ra/(RA*par.K);

%% Map grid: include values below and above b_th; beta remains linear.
nbBase = 251;
nbeta = 251;
b_min = 0.3*b_th;
b_max = 5e-7;              % ~107 b_th (same relative range as before)
b_values = logspace(log10(b_min),log10(b_max),nbBase);
% Include b_th exactly so that its analytical boundary is sampled.
b_values = unique([b_values,b_th]);
nb = numel(b_values);
beta_values = logspace(-5,-1,nbeta);

% Reduced state order: [A,N,D,Da,Dal,Hv,Hl,Cv,Cl,C]. With tau=0,
% C_d is downstream and does not feed back into this subsystem.
% The tumour-free equilibrium (A=0) is excluded from nPositive/nStable.
% The two final panels each contain an existence map and a stable-count map.
nPositive = zeros(nb, nbeta, 2);
nStable = zeros(nb, nbeta, 2);
maxRealEigenvalue = nan(nb, nbeta, 2);

% A scaling improves conditioning of the quintic root calculation.
A_scale = 1.0e6;
eigTol = 1.0e-8;
rootTol = 1.0e-7;

for ic = 1:2
    c = c_values(ic);
    for ib = 1:nb
        b = b_values(ib);
        for ibe = 1:nbeta
            beta = beta_values(ibe);
            % a1 and a2 are affine in beta; evaluate the original quintic.
            % The coefficient formulas are conveniently evaluated directly
            % at this beta to avoid subtractive cancellation in beta hats.
            [a0b,a1b,a2b,a3b,a4b,a5b] = ...
                quintic_coefficients_at_beta(b,beta,c,par,c_th,RA);
            rootsScaled = roots([a5b*A_scale^5, a4b*A_scale^4, ...
                                 a3b*A_scale^3, a2b*A_scale^2, ...
                                 a1b*A_scale, a0b]);
            realRoots = real(rootsScaled(abs(imag(rootsScaled)) <= ...
                               rootTol.*max(1,abs(real(rootsScaled)))));
            Aroots = sort(realRoots(realRoots > 1.0e-9)*A_scale);
            Aroots = deduplicate_roots(Aroots, 1.0e-6);
            nPositive(ib,ibe,ic) = numel(Aroots);
            eigMax = -inf;
            for ir = 1:numel(Aroots)
                xstar = equilibrium_state(Aroots(ir),b,beta,c,par);
                J = full_jacobian(xstar,b,beta,c,par);
                ev = eig(J);
                maxRe = max(real(ev));
                eigMax = max(eigMax,maxRe);
                if maxRe < -eigTol
                    nStable(ib,ibe,ic) = nStable(ib,ibe,ic) + 1;
                end
            end
            if isfinite(eigMax)
                maxRealEigenvalue(ib,ibe,ic) = eigMax;
            end
        end
    end
end

%% Locate actual fold curves for the map's evasion parameter pair
% A fold satisfies d beta(A;b,c,nu,rho)/dA = 0 along the positive
% equilibrium curve. Keep all detected folds in the displayed beta range.
A_max = RA*par.K/par.ra;
A_min = max(1.0e-10,A_max*1.0e-12);
nA = 1600;
A_values = logspace(log10(A_min),log10(A_max*(1-1.0e-10)),nA);
maxFoldsPerB = 8;
foldA = nan(nb,maxFoldsPerB,2);
foldBeta = nan(size(foldA));
foldRows = zeros(0,5);
for ic = 1:2
    c = c_values(ic);
    for ib = 1:nb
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
                if isfinite(beta_candidate) && ...
                        beta_candidate >= beta_values(1) && ...
                        beta_candidate <= beta_values(end)
                    A_folds(end+1) = A_candidate; %#ok<AGROW>
                end
            end
        end

        A_folds = sort(A_folds);
        for jf = 1:min(numel(A_folds),maxFoldsPerB)
            A_fold = A_folds(jf);
            [beta_fold,~] = tumour_beta(A_fold,b,c,RA,par);
            foldA(ib,jf,ic) = A_fold;
            foldBeta(ib,jf,ic) = beta_fold;
            foldRows(end+1,:) = ...
                [c,b,A_fold,beta_fold,jf]; %#ok<AGROW>
        end
    end
end

%% Plot maps
outdir = fullfile(fileparts(mfilename('fullpath')), ...
                  '..','Resultados_Mapas_Com_Evasao');
if ~exist(outdir,'dir'), mkdir(outdir); end

for ic = 1:2
    c = c_values(ic);
    if c < c_th
        tfText = 'weak tissue response';
    else
        tfText = 'strong tissue response';
    end
    nStablePlot = nStable(:,:,ic);
    if c > c_th
        % A=0 is stable for c>c_th; include it in the displayed count.
        nStablePlot = nStablePlot + 1;
    end
    fig = figure('Color','w','Position',[100 100 1350 570]);
    ax1 = subplot(1,2,1);
    pcolor(ax1,beta_values,b_values,double(nPositive(:,:,ic)));
    shading(ax1,'flat');
    nuText = format_parameter(par.nu);
    rhoText = format_parameter(par.rho);
    title(ax1,'(a) Tumour equilibria');
    xlabel('\beta'); ylabel('b');
    set(ax1,'XScale','log','YScale','log');
    xlim([1e-5,1e-1]);
    ylim([b_min,b_max]); caxis([-0.5 3.5]);
    colormap(ax1,count_colours());
    cb = colorbar(ax1); set(cb,'Ticks',0:3,'TickLabels',{'0','1','2','3'});
    ylabel(cb,'Number of tumour equilibria');
    [hRefs,legendLabels] = plot_reference_curves( ...
        ax1,beta_values,b_th,c,c_th,b_min,b_max);
    hFold = plot_fold_curves(ax1,b_values,foldBeta(:,:,ic));
    hLegend = [hRefs(:);hFold(:)];
    if ~isempty(hFold)
        legendLabels{end+1} = 'Fold curve';
    end
    add_regime_labels(ax1,ic);

    ax2 = subplot(1,2,2);
    pcolor(ax2,beta_values,b_values,double(nStablePlot));
    shading(ax2,'flat');
    title(ax2,'(b) Stable equilibria');
    xlabel('\beta'); ylabel('b');
    set(ax2,'XScale','log','YScale','log');
    xlim([1e-5,1e-1]);
    ylim([b_min,b_max]); caxis([-0.5 3.5]);
    colormap(ax2,count_colours());
    cb = colorbar(ax2); set(cb,'Ticks',0:3,'TickLabels',{'0','1','2','3'});
    if c < c_th
        ylabel(cb,'Number of stable equilibria');
    else
        ylabel(cb,{'Number of stable equilibria', ...
            '(incl. P_0; blue = tumour-free only)'});
    end
    plot_reference_curves(ax2,beta_values,b_th,c,c_th,b_min,b_max);
    plot_fold_curves(ax2,b_values,foldBeta(:,:,ic));
    add_regime_labels(ax2,ic);
    lg = legend(ax1,hLegend,legendLabels,'Orientation','horizontal');
    set(lg,'Units','normalized','Position',[0.30 0.01 0.40 0.05]);
    sgtitle(sprintf('%s: \\nu = %s, \\rho = %s', ...
        tfText,nuText,rhoText),'Interpreter','tex');

    set(fig,'PaperPositionMode','auto');
    if ic == 1
        outname = 'mapa_c_abaixo_cth_com_evasao.png';
    else
        outname = 'mapa_c_acima_cth_com_evasao.png';
    end
    set(findall(fig,'-property','FontSize'),'FontSize',14);
    set(findall(fig,'Tag','RegimeLabel'),'FontSize',10);
    print(fig,fullfile(outdir,outname),'-dpng','-r220');
end

%% Save numerical arrays and long-form CSV
save(fullfile(outdir,'mapas_existencia_estabilidade_com_evasao.mat'), ...
     'par','c_th','c_values','b_th','b_values','beta_values','nPositive', ...
     'nStable','maxRealEigenvalue','eigTol','rootTol','foldA','foldBeta', ...
     'foldRows');

[BB,BE] = ndgrid(b_values,beta_values);
rows = zeros(2*numel(BB),6);
for ic = 1:2
    np = nPositive(:,:,ic); ns = nStable(:,:,ic);
    me = maxRealEigenvalue(:,:,ic);
    irow = (ic-1)*numel(BB)+(1:numel(BB));
    rows(irow,:) = [repmat(c_values(ic),numel(BB),1), BB(:), BE(:), ...
        np(:), ns(:), me(:)];
end
T = array2table(rows,'VariableNames', ...
    {'c','b','beta','nPositive','nStable','maxRealEigenvalue'});
writetable(T,fullfile(outdir,'mapas_existencia_estabilidade_com_evasao.csv'));

TFold = array2table(foldRows,'VariableNames', ...
    {'c','b','A_fold','beta_fold','fold_index'});
writetable(TFold,fullfile(outdir,'curvas_dobra_mapa_evasao.csv'));

fprintf('c_th = %.10g\n',c_th);
fprintf('c values = %.10g and %.10g\n',c_values(1),c_values(2));
fprintf('nu = %.10g; rho = %.10g\n',par.nu,par.rho);
fprintf('Maximum number of positive tumour equilibria on the grid: %d\n', ...
        max(nPositive(:)));
fprintf('b_th = %.10g; mapped b range = [%.10g, %.10g]\n', ...
        b_th,b_min,b_max);
fprintf('Saved maps and data to: %s\n',outdir);
end

function [h,labels] = plot_reference_curves(ax,beta_values,b_th,c,c_th,b_min,b_max)
hold(ax,'on');
h = gobjects(0,1);
labels = {};

if b_th >= b_min && b_th <= b_max
    h(end+1,1) = plot(ax,beta_values([1 end]),[b_th b_th], ...
        'k--','LineWidth',1.3);
    labels{end+1} = 'b^{th}';
end

% b_Delta(c) is the beta=0 tumor-existence threshold for c>c_th.
% It is not real for c<c_th, so no b_Delta line is drawn there.
chat = c/c_th;
if chat > 1
    b_delta = b_th*(sqrt(chat)+sqrt(chat-1))^2;
    if b_delta >= b_min && b_delta <= b_max
        h(end+1,1) = plot(ax,beta_values([1 end]), ...
            [b_delta b_delta],'--','Color',[0.15 0.55 0.15], ...
            'LineWidth',1.5);
        labels{end+1} = 'b_{\Delta}(c)';
    end
end
hold(ax,'off');
end

function h = plot_fold_curves(ax,b_values,foldBetaForC)
hold(ax,'on');
h = gobjects(0,1);
for jf = 1:size(foldBetaForC,2)
    betaFold = foldBetaForC(:,jf);
    if ~any(isfinite(betaFold))
        continue
    end
    hp = plot(ax,betaFold,b_values(:),'-','Color',[0.80 0.10 0.10], ...
        'LineWidth',1.8);
    if isempty(h)
        h = hp;
    end
end
hold(ax,'off');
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

function cmap = count_colours()
% Discrete, colour-vision-friendly categories for counts 0 through 3.
cmap = [0.88 0.88 0.88; ... % 0: light grey
        0.00 0.45 0.70; ... % 1: blue
        0.90 0.62 0.00; ... % 2: orange
        0.00 0.60 0.45];    % 3: green
end

function add_regime_labels(ax,ic)
lab = @(x,y,s) text(ax,x,y,s,'HorizontalAlignment','center', ...
    'BackgroundColor','w','Margin',1,'FontSize',10,'Clipping','on', ...
    'Tag','RegimeLabel');
if ic == 1
    lab(4e-5,5e-8,sprintf('escape\nonly'));
    lab(1.5e-3,5e-8,sprintf('control +\nescape'));
    lab(4e-2,5e-8,sprintf('control\nonly'));
else
    lab(1e-3,8e-8,sprintf('tumour-free\n+ escape'));
    lab(5e-2,8e-8,sprintf('tumour-free\nonly'));
    lab(1e-3,9e-9,sprintf('no tumour\nequilibrium'));
end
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

function [a0,a1,a2,a3,a4,a5] = ...
    quintic_coefficients_at_beta(b,beta,c,par,c_th,RA)
[U,V,W] = grouped_constants(par);
b_th = par.mun*par.ra/(RA*par.K);
q = evasion_q_coefficients(par,U,V);
bh1 = RA*(U+V)/W*(1-c/c_th) + ...
      U*par.mud*RA/(W*par.mun*par.gamma)*(b-b_th) - ...
      par.rn*(c-c_th)*q.q4/(W*par.mun*par.gamma);
bh2 = RA*(U+V)/W*(1-b_th/b) - ...
      U*par.mud*par.ra/(W*par.gamma*par.K) + ...
      (par.rn*(c_th-c)*q.q2 + RA*(b-b_th)*q.q4) / ...
      (W*par.gamma*b);
a0 = U*par.mud*par.rn*(c-c_th);
a1 = W*par.mun*par.gamma*(beta-bh1);
a2 = W*par.gamma*b*(beta-bh2);
a3 = par.rn*(c-c_th)*q.q3 - RA*(b-b_th)*q.q2 + ...
     par.ra*b*q.q1/par.K;
a4 = par.ra*b*q.q2/par.K - RA*(b-b_th)*q.q3;
a5 = par.ra*b*q.q3/par.K;
end

function q = evasion_q_coefficients(par,U,V)
L = par.muda+par.phid;
q.q4 = par.mud*U*(par.nu/L+par.rho/par.muc);
q.q1 = par.gamma*(U+V)+q.q4;
q.q2 = par.gamma*U*par.nu/L + ...
       par.gamma*(U+V)*par.rho/par.muc + ...
       par.mud*U*par.nu*par.rho/(par.muc*L);
q.q3 = par.gamma*U*par.nu*par.rho/(par.muc*L);
end

function [U,V,W] = grouped_constants(par)
U = par.muc*par.mucv*par.mudal*par.muh*par.muhv* ...
    (par.mucl+par.phic)*(par.muda+par.phid);
V = par.p*par.sigmah*par.rd*par.muc*par.phid* ...
    (par.mucl+par.phic)*(par.sigmac*par.rh+par.mucv*par.muh);
W = par.p*par.q*par.sigmah*par.sigmac*par.rd*par.rc*par.rh*par.phic*par.phid;
end

function x = equilibrium_state(A,b,~,~,par)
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

function vals = deduplicate_roots(vals,tol)
if numel(vals)<2, return; end
keep = true(size(vals));
for k=2:numel(vals)
    if abs(vals(k)-vals(k-1)) <= tol*max(1,abs(vals(k)))
        keep(k)=false;
    end
end
vals=vals(keep);
end
