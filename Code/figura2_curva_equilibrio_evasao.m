function figura2_curva_equilibrio_evasao
% FIGURA2_CURVA_EQUILIBRIO_EVASAO
% Gera a Figura 2: beta = B(A) para b = 1.63e-7 (b/b_th ~ 35), sem evasao
% (L0) e com o nivel de evasao de referencia da Tabela 2 (L2), para
% c=1.5 c_th e c=0.8 c_th. A estabilidade e avaliada pelo Jacobiano
% completo 10x10. Populacoes em numero de celulas.
%
% L0: nu=rho=0, linha tracejada.
% L2: nu e rho nos valores da Tabela 2, linha continua.
%
% Execute no MATLAB a partir de qualquer pasta. A figura PNG e salva em
% Resultados_Figura2, dentro da pasta Programas.

%% Parametros da Tabela 2 do manuscrito (parametrizacao em numero de celulas)
par.rn = 6.6e6;
par.rd = 5e2;
par.rh = 1e3;
par.rc = 1e3;
par.ra = 4.31e-1;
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
par.sigmah = 1e-5;
par.sigmac = 3e-4;

% Cenarios da legenda: L0 e ausencia de evasao; L2 usa ambos os
% mecanismos nos valores de referencia da Tabela 2.
scenarios(1).label = 'L_0: b=1.63e-7, nu=rho=0';
scenarios(1).style = '--';
scenarios(1).nu = 0;
scenarios(1).rho = 0;
scenarios(2).label = 'L_2: b=1.63e-7, nu=2.6e-6, rho=5.9e-8';
scenarios(2).style = '-';
scenarios(2).nu = 2.6e-6;
scenarios(2).rho = 5.9e-8;

b = 1.63e-7;   % mesmo b/b_th (~35) do b = 1e-5 da parametrizacao antiga
RA = par.ra - par.mua;
c_th = par.mun*RA/par.rn;
c_values = [1.5, 0.8]*c_th;
panel_titles = {'(a) Strong tissue response: c=1.5c^{th}', ...
                '(b) Weak tissue response: c=0.8c^{th}'};

% Janela logaritmica comum. No ramo fraco, beta diverge quando A tende a
% zero; a janela exibe apenas o intervalo finito indicado abaixo.
beta_limits = [1e-5 1e-1];
nA = 2400;
colors.stable = [0.00 0.30 0.75];
colors.unstable = [0.80 0.10 0.12];

fig = figure('Color','w','Position',[100 100 1250 520]);

for ip = 1:2
    c = c_values(ip);
    [Aminus,Aplus] = domain_endpoints(b,c,par,RA,c_th);
    if ip == 1
        Aleft = Aminus;
    else
        % A=0 nao pode ser representado em escala logaritmica. Aproxima-se
        % a extremidade por uma fração pequena de Aplus.
        Aleft = Aplus*1e-8;
    end
    Agrid = logspace(log10(Aleft),log10(Aplus*(1-1e-10)),nA);

    % subplot e print sao usados para compatibilidade com versoes antigas
    % do MATLAB, anteriores a tiledlayout/exportgraphics.
    ax = subplot(1,2,ip,'Parent',fig);
    hold(ax,'on');
    for is = 1:numel(scenarios)
        parCase = par;
        parCase.nu = scenarios(is).nu;
        parCase.rho = scenarios(is).rho;
        beta = arrayfun(@(A) tumour_beta(A,b,c,RA,parCase),Agrid);
        keep = isfinite(beta) & beta > 0;
        Aplot = Agrid(keep);
        betaPlot = beta(keep);
        stable = false(size(Aplot));

        % Classificacao por Jacobiano. O lema garante instabilidade quando
        % B'(A)>0; nos outros pontos verifica-se o espectro numericamente.
        for k = 1:numel(Aplot)
            [~,dB] = beta_and_slope(Aplot(k),b,c,RA,parCase);
            if dB > 1e-10*max(1,abs(betaPlot(k))/Aplot(k))
                stable(k) = false;
            else
                xstar = equilibrium_state(Aplot(k),b,parCase);
                J = full_jacobian(xstar,b,betaPlot(k),c,parCase);
                stable(k) = max(real(eig(J))) < -1e-8;
            end
        end

        draw_coloured_branch(ax,Aplot,betaPlot,stable, ...
            scenarios(is).style,colors);
        % marcador branco/negro na legenda, para conservar o estilo de L0/L2
        plot(ax,nan,nan,'k','LineStyle',scenarios(is).style, ...
            'LineWidth',1.8,'DisplayName',scenarios(is).label);

        folds = locate_folds(Aplot,betaPlot);
        if ~isempty(folds)
            plot(ax,Aplot(folds),betaPlot(folds),'ko', ...
                'MarkerFaceColor','w','MarkerSize',6, ...
                'HandleVisibility','off');
        end

        if ip == 1
            [~,kmax] = max(betaPlot);
            kleft = max(1,kmax-2);
            kright = min(numel(Aplot),kmax+2);
            Astar = fminbnd(@(A) -tumour_beta(A,b,c,RA,parCase), ...
                Aplot(kleft),Aplot(kright));
            betaStar = tumour_beta(Astar,b,c,RA,parCase);
            plot(ax,Astar,betaStar,'kp','MarkerFaceColor',[0.95 0.8 0.1], ...
                'MarkerSize',11,'HandleVisibility','off');
            if is == 1
                starLabel = sprintf('\\beta_*(0,0)=%.2e',betaStar);
                labelOffset = 1.35;
            else
                starLabel = sprintf('\\beta_*(ref)=%.2e',betaStar);
                labelOffset = 1.15;
            end
            text(ax,Astar,betaStar*labelOffset,starLabel, ...
                'HorizontalAlignment','center','Interpreter','tex');
        end
    end

    set(ax,'XScale','log','FontSize',11,'Box','on');
    set(ax,'YScale','log');
    xlim(ax,[Aleft Aplus]);
    ylim(ax,beta_limits);
    xlabel(ax,'Tumour burden, A');
    ylabel(ax,'\beta','Interpreter','tex');
    title(ax,panel_titles{ip},'Interpreter','tex');
    grid(ax,'on');

    plot(ax,[Aplus Aplus],beta_limits,':k','HandleVisibility','off');
    text(ax,Aplus,beta_limits(1)*1.12,'A_+','VerticalAlignment','bottom', ...
        'HorizontalAlignment','right','Interpreter','tex');
    if ip == 1
        plot(ax,[Aminus Aminus],beta_limits,':k','HandleVisibility','off');
        text(ax,Aminus,beta_limits(1)*1.12,'A_-','VerticalAlignment','bottom', ...
            'HorizontalAlignment','left','Interpreter','tex');
    else
        text(ax,1.5e3,4e-5,'Curves coincide for A \lesssim 10^3', ...
            'Interpreter','tex','FontSize',9);
    end
    if ip == 1
        plot(ax,nan,nan,'-','Color',colors.stable,'LineWidth',1.8, ...
            'DisplayName','Locally stable');
        plot(ax,nan,nan,'-','Color',colors.unstable,'LineWidth',1.8, ...
            'DisplayName','Unstable');
        legend(ax,'Location','best');
    end
    hold(ax,'off');
end

outdir = fullfile(fileparts(mfilename('fullpath')),'..','Resultados_Figura2');
if ~exist(outdir,'dir'), mkdir(outdir); end
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(outdir,'figura2_curva_equilibrio_evasao.png'), ...
    '-dpng','-r300');
fprintf('c_th = %.8g; c forte = %.8g; c fraco = %.8g; b = %.3g\n', ...
    c_th,c_values(1),c_values(2),b);
fprintf('Figura salva em: %s\n',outdir);
end

function [Aminus,Aplus] = domain_endpoints(b,c,par,RA,c_th)
b_th = par.mun*par.ra/(RA*par.K);
c_hat = c/c_th;
delta = RA^2*((b-b_th)^2-4*(c_hat-1)*b*b_th);
if c_hat > 1 && delta <= 0
    error('Para c>c_th, o dominio tumoral exige b>b_Delta(c).');
end
Apm = par.K/(2*par.ra*b)*(RA*(b-b_th)+sqrt(max(delta,0)));
if c_hat > 1
    Aminus = par.K/(2*par.ra*b)*(RA*(b-b_th)-sqrt(delta));
else
    Aminus = 0;
end
Aplus = Apm;
if ~(Aplus > 0 && (c_hat <= 1 || Aminus > 0))
    error('Os parametros nao produziram o dominio de A esperado.');
end
end

function beta = tumour_beta(A,b,c,RA,par)
N = par.rn/(par.mun+b*A);
H = RA-par.ra*A/par.K-c*N;
C = tumour_ctl(A,par);
beta = H/C;
end

function [beta,dBeta] = beta_and_slope(A,b,c,RA,par)
N = par.rn/(par.mun+b*A);
H = RA-par.ra*A/par.K-c*N;
dH = -par.ra/par.K+c*par.rn*b/(par.mun+b*A)^2;
[C,dlogC] = tumour_ctl_slope(A,par);
beta = H/C;
dBeta = (dH-H*dlogC)/C;
end

function [C,dlogC] = tumour_ctl_slope(A,par)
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

function C = tumour_ctl(A,par)
[C,~] = tumour_ctl_slope(A,par);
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

function draw_coloured_branch(ax,A,beta,stable,lineStyle,colors)
if numel(A)<2, return; end
% Desenhar milhares de segmentos com dois pontos reinicia o padrao de
% tracejado a cada segmento e pode faze-lo parecer continuo. Agrupa cada
% trecho de estabilidade antes de chamar plot.
changes = find(diff(stable) ~= 0);
starts = [1, changes+1];
ends = [changes, numel(A)];
for j = 1:numel(starts)
    idx = starts(j):ends(j);
    if stable(starts(j))
        colour = colors.stable;
    else
        colour = colors.unstable;
    end
    plot(ax,A(idx),beta(idx),'Color',colour, ...
        'LineStyle',lineStyle,'LineWidth',1.8,'HandleVisibility','off');
end
end

function indices = locate_folds(A,beta)
d = diff(beta)./diff(log(A));
cross = find(d(1:end-1).*d(2:end) <= 0)+1;
indices = unique(max(1,min(numel(A),cross)));
if ~isempty(indices)
    indices = indices([true diff(indices)>2]);
end
end