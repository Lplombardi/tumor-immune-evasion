%% checagem_autovalores.m  -- A4 (e confirmação do A2)
clear; clc;
P0p = params(); nuE2 = 2.6e-6; rhoE2 = 5.9e-8;
betas = logspace(log10(3e-5), -1, 60);
svals = 0:0.05:2;
tol = 1e-10;   % limiar para parte real "positiva"
for reg = {'weak','strong'}
  nInt = []; nOther = []; nEq = 0; reIntMax2 = -Inf;
  for beta = betas
    for s = svals
      P  = setcase(P0p, reg{1}, beta, s*nuE2, s*rhoE2);
      eq = equilibria(P);
      Ar = eq.roots;  if isempty(Ar), continue; end
      Bv = arrayfun(@(A) gfun(A,P), Ar);       %#ok<NASGU>
      for i = 1:numel(Ar)
        x  = slaved(Ar(i), P);
        ev = eig(jac(x, P));
        nu_ = sum(real(ev) > tol);  nEq = nEq + 1;
        % intermediário: raiz do meio (fraco, 3 raízes) ou a menor (forte, 2 raízes)
        isInt = (strcmp(reg{1},'weak') && numel(Ar)==3 && i==2) || ...
                (strcmp(reg{1},'strong') && numel(Ar)==2 && i==1);
        if isInt
          nInt(end+1) = nu_;                           %#ok<AGROW>
          r = sort(real(ev),'descend'); reIntMax2 = max(reIntMax2, r(2));
        else
          nOther(end+1) = nu_;                         %#ok<AGROW>
        end
      end
    end
  end
  fprintf('\n=== Regime %s: %d equilíbrios tumorais ===\n', reg{1}, nEq);
  fprintf('Intermediário: %d casos; nº de autovalores instáveis = %s\n', ...
          numel(nInt), mat2str(unique(nInt)));
  fprintf('  maior parte real do 2º autovalor (deve ser < 0): %.3e\n', reIntMax2);
  fprintf('Controle/escape: %d casos; nº de autovalores instáveis = %s\n', ...
          numel(nOther), mat2str(unique(nOther)));
end

function J = jac(x, P)   % ordem: N A C Cd D Da Dal Hv Hl Cv Cl
N=x(1);A=x(2);C=x(3);D=x(5);Da=x(6);Dal=x(7);Hv=x(8);Hl=x(9);Cv=x(10);
J = zeros(11);
J(1,1) = -P.b*A - P.mun;            J(1,2) = -P.b*N;
J(2,1) = -P.c*A;  J(2,3) = -P.beta*A;
J(2,2) = P.ra*(1-2*A/P.K) - P.c*N - P.beta*C - P.mua;
J(3,2) = -P.rho*C; J(3,3) = -P.rho*A - P.muc; J(3,11) = P.q*P.phic;
J(4,2) = P.rho*C;  J(4,3) = P.rho*A;          J(4,4) = -P.muc;
J(5,2) = -P.gam*D; J(5,5) = -P.gam*A - P.mud;
J(6,2) = P.gam*D - P.nu*Da; J(6,5) = P.gam*A; J(6,6) = -P.nu*A - (P.phid+P.muda);
J(7,6) = P.p*P.phid; J(7,7) = -P.mudal;
J(8,7) = -P.sh*Hv;   J(8,8) = -P.sh*Dal - P.muhv;
J(9,7) = P.sh*Hv;    J(9,8) = P.sh*Dal;   J(9,9) = -P.muhl;
J(10,9) = -P.sc*Cv;  J(10,10) = -P.sc*Hl - P.mucv;
J(11,9) = P.sc*Cv;   J(11,10) = P.sc*Hl;  J(11,11) = -(P.phic+P.mucl);
end

%% ======================= funções locais ===============================
function P = params()
P.ra=0.431; P.mua=0.143; P.K=4.6e7; P.rn=6.6e6; P.mun=0.143; P.b=1.63e-7;
P.rd=500; P.mud=0.01; P.muda=0.2; P.mudal=0.2; P.gam=9.7e-8; P.phid=0.9; P.p=0.5;
P.rh=1e3; P.rc=1e3; P.muhv=0.1; P.mucv=0.1; P.muhl=0.3; P.mucl=0.3; P.muc=0.3;
P.sh=1e-5; P.sc=3e-4; P.phic=0.9; P.q=0.5;
P.RA = P.ra-P.mua; P.cth = P.mun*P.RA/P.rn;
end

function P = setcase(P, regime, beta, nu, rho)
if strcmp(regime,'weak'), P.c = 0.8*P.cth; else, P.c = 1.5*P.cth; end
P.beta = beta; P.nu = nu; P.rho = rho; P.regime = regime;
end

function x = slaved(A, P)   % ordem: N A C Cd D Da Dal Hv Hl Cv Cl
N  = P.rn/(P.mun+P.b*A);   D  = P.rd/(P.mud+P.gam*A);
Da = P.gam*A*D/(P.muda+P.phid+P.nu*A);  Dal = P.p*P.phid*Da/P.mudal;
Hv = P.rh/(P.muhv+P.sh*Dal);  Hl = P.sh*Hv*Dal/P.muhl;
Cv = P.rc/(P.mucv+P.sc*Hl);   Cl = P.sc*Cv*Hl/(P.phic+P.mucl);
C  = P.q*P.phic*Cl/(P.muc+P.rho*A);  Cd = P.rho*A*C/P.muc;
x = [N A C Cd D Da Dal Hv Hl Cv Cl];
end

function g = gfun(A, P)     % H(A) - beta*C*(A)
x = slaved(A,P);
g = P.RA - P.ra/P.K*A - P.c*P.rn/(P.mun+P.b*A) - P.beta*x(3);
end

function eq = equilibria(P)
% raízes de Q (Prop. 3) para o domínio D
al = P.ra*P.b/P.K; bth = P.mun*P.ra/(P.RA*P.K);
r = roots([al, -P.RA*(P.b-bth), P.rn*(P.c-P.cth)]);
r = sort(real(r(abs(imag(r))<1e-12 & real(r)>0)));
Aplus = r(end); Amin = 1e-3; if numel(r)==2, Amin = r(1); end
Ag = logspace(log10(Amin*(1+1e-9)), log10(Aplus*(1-1e-9)), 6000);
gv = arrayfun(@(A) gfun(A,P), Ag);
idx = find(sign(gv(1:end-1)).*sign(gv(2:end)) < 0);
Ar = arrayfun(@(i) fzero(@(A) gfun(A,P), [Ag(i) Ag(i+1)]), idx);
eq.Aplus = Aplus; eq.roots = Ar;
P0 = [P.rn/P.mun 0 0 0 P.rd/P.mud 0 0 P.rh/P.muhv 0 P.rc/P.mucv 0];
eq.P0 = P0; eq.esc = []; eq.ctrl = [];
if strcmp(P.regime,'weak')
  if numel(Ar)==3, eq.ctrl = slaved(Ar(1),P); eq.Aminus = Ar(2); eq.esc = slaved(Ar(3),P); end
else
  eq.ctrl = P0;
  if numel(Ar)==2, eq.Aminus = Ar(1); eq.esc = slaved(Ar(2),P); end
end
end

function dy = rhs(~, y, P)  % y(2) = log A
N=y(1); A=exp(y(2)); C=y(3); Cd=y(4); D=y(5); Da=y(6); Dal=y(7);
Hv=y(8); Hl=y(9); Cv=y(10); Cl=y(11);
dy = [ P.rn - P.b*N*A - P.mun*N;
       P.ra*(1-A/P.K) - P.c*N - P.beta*C - P.mua;
       P.q*P.phic*Cl - P.rho*A*C - P.muc*C;
       P.rho*A*C - P.muc*Cd;
       P.rd - P.gam*A*D - P.mud*D;
       P.gam*A*D - P.nu*A*Da - (P.phid+P.muda)*Da;
       P.p*P.phid*Da - P.mudal*Dal;
       P.rh - P.sh*Hv*Dal - P.muhv*Hv;
       P.sh*Hv*Dal - P.muhl*Hl;
       P.rc - P.sc*Cv*Hl - P.mucv*Cv;
       P.sc*Cv*Hl - (P.phic+P.mucl)*Cl ];
end

function x = run(x0, T, P, opts)    % estados em células; integra em log A
y0 = x0; y0(2) = log(x0(2));
[~, Y] = ode15s(@(t,y) rhs(t,y,P), [0 T], y0, opts);
x = Y(end,:); x(2) = exp(x(2));
end

function [cls, d] = classify(x, eq, TOL)
dist = @(xs) max(abs(x - xs) ./ max(abs(xs),1));
dc = dist(eq.ctrl); de = dist(eq.esc);
if dc < TOL, cls='ctrl'; d=dc; elseif de < TOL, cls='esc '; d=de;
else, cls='NONE'; d=min(dc,de); end
end

function [Ac, info] = bisect_Ac(P, eq, H, opts, TOL)
x0 = eq.P0; out = @(A0) run(setA(x0,A0), H, P, opts);
lo = log(1); hi = log(0.99*eq.Aplus);
[chi,dhi] = classify(out(exp(hi)), eq, TOL);
if ~strcmp(chi,'esc '), Ac = NaN; info = struct('lo_cls','-','lo_d',NaN,'hi_cls',chi,'hi_d',dhi); return; end
[clo,dlo] = classify(out(exp(lo)), eq, TOL);
while hi - lo > log(1+1e-3)
  m = (lo+hi)/2; [cm,dm] = classify(out(exp(m)), eq, TOL);
  if strcmp(cm,'esc '), hi=m; chi=cm; dhi=dm; else, lo=m; clo=cm; dlo=dm; end
end
Ac = exp(hi); info = struct('lo_cls',clo,'lo_d',dlo,'hi_cls',chi,'hi_d',dhi);
end

function x = setA(x, A0), x(2) = A0; end

function [Tm, info] = bisect_Tmin(P, Pt, eq, H, opts, TOL)
out = @(T) run(run(eq.esc, T, Pt, opts), H, P, opts);
lo = 0; hi = 2000; [chi,dhi] = classify(out(hi), eq, TOL);
if ~strcmp(chi,'ctrl'), Tm = Inf; info = struct('lo_cls','-','lo_d',NaN,'hi_cls',chi,'hi_d',dhi); return; end
clo='esc '; dlo=0;
while hi - lo > 0.5
  m = (lo+hi)/2; [cm,dm] = classify(out(m), eq, TOL);
  if strcmp(cm,'ctrl'), hi=m; chi=cm; dhi=dm; else, lo=m; clo=cm; dlo=dm; end
end
Tm = hi; info = struct('lo_cls',clo,'lo_d',dlo,'hi_cls',chi,'hi_d',dhi);
end