"""
Sensibilidade global (LHS + PRCC) das eficacias criticas do modelo tumor-imune.

O que e calculado
-----------------
Tumores em equilibrio resolvem beta = B(A) = H(A)/C*(A) (Lema 1 do artigo). As dobras de B
(zeros de B') dao as eficacias criticas:
  - regime fraco (c<c^th): B tem um minimo local (dobra inferior, beta_L) e um maximo local
    (dobra superior, beta_F); largura da histerese = ln(beta_F/beta_L).
  - regime forte (c>c^th): B tem um unico maximo, beta_*.
Nao ha integracao de EDOs: so a curva B(A) numa grade de A.

Parametros amostrados (LHS, N por regime), demais parametros fixos na Tabela 2:
  sigma_h, sigma_c, nu, rho : log-uniformes, +-1 decada em torno da referencia
  b  : fraco  [0.5, 50] b^th (log-uniforme);  forte [6, 60] b^th (log-uniforme)
  c  : fraco  [0.5, 0.95] c^th (uniforme);    forte [1.1, 2.0] c^th (uniforme)
  (beta nao entra: as saidas nao dependem dele)

Saidas: log beta_F (fraco), largura ln(beta_F/beta_L) (fraco), log beta_* (forte).
Estatistica: PRCC (correlacao parcial de postos).

Uso:   python sensibilidade_global_final.py                (calcula, imprime, salva figura e CSV)
       python sensibilidade_global_final.py --jacobiano    (checa Lema 1 contra autovalores do Jacobiano)
"""
import sys, csv
import numpy as np

# ---------------------------------------------------------------- parametros (Tabela 2)
P = dict(rn=6.6e6, rd=5e2, rh=1e3, rc=1e3, ra=0.431, mua=0.143, mun=0.143, mud=0.01,
         muda=0.2, mudal=0.2, muhv=0.1, muh=0.3, mucv=0.1, muc=0.3, mucl=0.3, K=4.6e7,
         gamma=9.7e-8, phid=0.9, phic=0.9, p=0.5, q=0.5)
REF = dict(sh=1e-5, sc=3e-4, nu=2.6e-6, rho=5.9e-8)           # referencias (E2)
RA = P['ra'] - P['mua']
CTH = P['mun'] * RA / P['rn']                                  # c^th
BTH = P['mun'] * P['ra'] / (RA * P['K'])                       # b^th
AMAX = RA * P['K'] / P['ra']
GRID = np.unique(np.concatenate([np.logspace(0, np.log10(0.9 * AMAX), 2500),
                                 AMAX * (1 - np.logspace(-1.05, -9, 1500))]))
rng = np.random.default_rng(20261209)

def lhs(n, d):
    u = np.empty((n, d))
    for j in range(d):
        u[:, j] = (rng.permutation(n) + rng.random(n)) / n
    return u

def sample(n, regime):
    """colunas: sigma_h, sigma_c, nu, rho, b (absoluto), c (absoluto)"""
    u = lhs(n, 6); X = np.empty((n, 6))
    for j, k in enumerate(['sh', 'sc', 'nu', 'rho']):
        X[:, j] = REF[k] * 10 ** (-1 + 2 * u[:, j])
    if regime == 'weak':
        X[:, 4] = BTH * 0.5 * 10 ** (2 * u[:, 4])             # b in [0.5, 50] b^th
        X[:, 5] = CTH * (0.5 + 0.45 * u[:, 5])                # c in [0.5, 0.95] c^th
    else:
        X[:, 4] = BTH * 6 * 10 ** (u[:, 4])                   # b in [6, 60] b^th
        X[:, 5] = CTH * (1.1 + 0.9 * u[:, 5])                 # c in [1.1, 2.0] c^th
    return X

def curve(A, sh, sc, nu, rho, b, c):
    """B(A)=H/C* e H, vetorizado (parametros como colunas)."""
    D = P['rd'] / (P['mud'] + P['gamma'] * A)
    Da = P['gamma'] * A * D / (P['phid'] + P['muda'] + nu * A)
    Dal = P['p'] * P['phid'] * Da / P['mudal']
    Hv = P['rh'] / (P['muhv'] + sh * Dal); Hl = sh * Hv * Dal / P['muh']
    Cv = P['rc'] / (P['mucv'] + sc * Hl); Cl = sc * Cv * Hl / (P['phic'] + P['mucl'])
    C = P['q'] * P['phic'] * Cl / (P['muc'] + rho * A)
    H = RA - P['ra'] * A / P['K'] - c * P['rn'] / (P['mun'] + b * A)
    return np.where(H > 0, H / C, 0.0), H

def outputs(X, regime):
    """retorna existe, beta_F (ou beta_*), largura (fraco)"""
    n = len(X); ex = np.zeros(n, bool); bF = np.full(n, np.nan); wd = np.full(n, np.nan)
    for s in range(0, n, 400):
        x = X[s:s + 400]; m = len(x); A = GRID[None, :]
        Bc, _ = curve(A, *[x[:, i][:, None] for i in range(6)])
        sg = np.sign(np.diff(Bc, axis=1))
        for i in range(m):
            pos = Bc[i] > 0
            if not pos.any():
                continue
            if regime == 'strong':
                ex[s + i] = True; bF[s + i] = Bc[i].max(); continue
            idx = np.where(sg[i, 1:] != sg[i, :-1])[0] + 1
            idx = [k for k in idx if pos[k] and pos[k - 1] and pos[min(k + 1, len(GRID) - 1)]]
            mx = [k for k in idx if sg[i, k - 1] > 0]; mn = [k for k in idx if sg[i, k - 1] < 0]
            if mx and mn:
                ex[s + i] = True; bF[s + i] = Bc[i, mx[-1]]
                wd[s + i] = np.log(Bc[i, mx[-1]] / Bc[i, mn[0]])
    return ex, bF, wd

def prcc(X, y):
    rk = lambda a: np.argsort(np.argsort(a)).astype(float)
    R = np.column_stack([rk(X[:, j]) for j in range(X.shape[1])]); ry = rk(y); out = []
    for j in range(X.shape[1]):
        o = [k for k in range(X.shape[1]) if k != j]; Z = np.column_stack([np.ones(len(y)), R[:, o]])
        rx = R[:, j] - Z @ np.linalg.lstsq(Z, R[:, j], rcond=None)[0]
        ryy = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        out.append(np.corrcoef(rx, ryy)[0, 1])
    return np.array(out)

def selftest():
    """reproduz as dobras de referencia usadas na secao 4.1"""
    for reg, c, nu, rho, esperado in (('weak', 0.8, 0, 0, 3.523e-4), ('weak', 0.8, 2.6e-6, 5.9e-8, 1.749e-2),
                                      ('strong', 1.5, 2.6e-6, 5.9e-8, 1.593e-2)):
        X = np.array([[1e-5, 3e-4, nu, rho, 1.63e-7, c * CTH]]); _, bF, _ = outputs(X, reg)
        print('  autoteste %-6s c=%.1f nu=%.1e: beta_crit=%.4e (esperado %.3e)' % (reg, c, nu, bF[0], esperado))

# ---------------------------------------------------------------- checagem do Jacobiano
def jacobiano(n=300):
    def chain(A, sh, sc, nu, rho, b):
        N = P['rn'] / (P['mun'] + b * A); D = P['rd'] / (P['mud'] + P['gamma'] * A)
        Da = P['gamma'] * A * D / (P['phid'] + P['muda'] + nu * A); Dal = P['p'] * P['phid'] * Da / P['mudal']
        Hv = P['rh'] / (P['muhv'] + sh * Dal); Hl = sh * Hv * Dal / P['muh']
        Cv = P['rc'] / (P['mucv'] + sc * Hl); Cl = sc * Cv * Hl / (P['phic'] + P['mucl'])
        return N, D, Da, Dal, Hv, Hl, Cv, Cl, P['q'] * P['phic'] * Cl / (P['muc'] + rho * A)
    def J(A, sh, sc, nu, rho, b, c, be):
        p = P; N, D, Da, Dal, Hv, Hl, Cv, Cl, C = chain(A, sh, sc, nu, rho, b); M = np.zeros((10, 10))
        M[0, 0] = p['ra'] * (1 - 2 * A / p['K']) - c * N - be * C - p['mua']; M[0, 1] = -c * A; M[0, 9] = -be * A
        M[1, 0] = -b * N; M[1, 1] = -(p['mun'] + b * A); M[2, 0] = -p['gamma'] * D; M[2, 2] = -(p['mud'] + p['gamma'] * A)
        M[3, 0] = p['gamma'] * D - nu * Da; M[3, 2] = p['gamma'] * A; M[3, 3] = -(p['phid'] + p['muda'] + nu * A)
        M[4, 3] = p['p'] * p['phid']; M[4, 4] = -p['mudal']; M[5, 4] = -sh * Hv; M[5, 5] = -(p['muhv'] + sh * Dal)
        M[6, 4] = sh * Hv; M[6, 5] = sh * Dal; M[6, 6] = -p['muh']; M[7, 6] = -sc * Cv; M[7, 7] = -(p['mucv'] + sc * Hl)
        M[8, 6] = sc * Cv; M[8, 7] = sc * Hl; M[8, 8] = -(p['phic'] + p['mucl'])
        M[9, 0] = -rho * C; M[9, 8] = p['q'] * p['phic']; M[9, 9] = -(p['muc'] + rho * A)
        return M
    r = np.random.default_rng(5)
    for reg in ('weak', 'strong'):
        X = sample(5000, reg); tot = mis = 0
        for i in r.choice(len(X), n, replace=False):
            sh, sc, nu, rho, b, c = X[i]
            As = np.logspace(0.5, np.log10(AMAX * (1 - 1e-6)), 60)
            be, H = curve(As, sh, sc, nu, rho, b, c)
            for k in np.where(H > 0)[0][1:-1]:
                a = As[k]; h = a * 1e-4
                dB = (curve(a + h, sh, sc, nu, rho, b, c)[0] - curve(a - h, sh, sc, nu, rho, b, c)[0]) / (2 * h)
                if abs(dB) * a / be[k] < 1e-3:
                    continue                                   # perto demais de uma dobra
                ev = np.linalg.eigvals(J(a, sh, sc, nu, rho, b, c, be[k])); tot += 1
                mis += (dB < 0) != (ev.real.max() < 0)         # Lema 1: estavel <=> B'<0
        print('Jacobiano %-6s: %d pontos, %d discordancias com o Lema 1' % (reg, tot, mis))

# ---------------------------------------------------------------- figura
def figura(res, nomes, arq):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    paineis = [('weak', 'bF', r'(a) weak response: $\log\beta_F$'),
               ('weak', 'wd', r'(b) weak response: hysteresis width'),
               ('strong', 'bF', r'(c) strong response: $\log\beta_*$')]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    for a, (reg, key, tit) in zip(ax, paineis):
        v = res[(reg, key)]; bars = a.bar(range(6), v, color='#2a6fb0', width=0.62)
        a.axhline(0, color='#555', lw=0.8)
        for x, val in zip(range(6), v):
            a.text(x, val + (0.04 if val >= 0 else -0.04), '%.2f' % val, ha='center',
                   va='bottom' if val >= 0 else 'top', fontsize=9)
        a.set_xticks(range(6)); a.set_xticklabels(nomes, fontsize=11); a.set_title(tit, fontsize=10)
        a.set_ylim(-1.15, 1.15)
        for s in ('top', 'right'):
            a.spines[s].set_visible(False)
        a.grid(axis='y', color='#ddd', lw=0.6); a.set_axisbelow(True)
    ax[0].set_ylabel('PRCC'); plt.tight_layout(); plt.savefig(arq, dpi=200); plt.close()

if __name__ == '__main__':
    if '--jacobiano' in sys.argv:
        jacobiano(); sys.exit()
    N = 20000; nomes = [r'$\sigma_h$', r'$\sigma_c$', r'$\nu$', r'$\rho$', r'$b$', r'$c$']
    print('Autoteste (referencias da secao 4.1):'); selftest()
    res = {}; linhas = []
    for reg in ('weak', 'strong'):
        X = sample(N, reg); ex, bF, wd = outputs(X, reg); k = ex & np.isfinite(bF)
        print('[%s] P(existe)=%.3f  n=%d' % (reg, ex.mean(), k.sum()))
        res[(reg, 'bF')] = prcc(X[k], np.log(bF[k]))
        q = np.quantile(bF[k], [.05, .5, .95]); print('   beta_crit quantis 5/50/95%%: %.2e %.2e %.2e' % tuple(q))
        linhas.append([reg, 'log beta_F' if reg == 'weak' else 'log beta_*'] + list(np.round(res[(reg, 'bF')], 3)))
        if reg == 'weak':
            kw = ex & np.isfinite(wd); res[(reg, 'wd')] = prcc(X[kw], wd[kw])
            q = np.exp(np.quantile(wd[kw], [.05, .5, .95])); print('   beta_F/beta_L quantis 5/50/95%%: %.1f %.1f %.1f' % tuple(q))
            linhas.append([reg, 'width'] + list(np.round(res[(reg, 'wd')], 3)))
        for kk in [kk for kk in res if kk[0] == reg]:
            print('   PRCC', kk[1], np.round(res[kk], 2))
    with open('prcc_final.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['regime', 'saida', 'sigma_h', 'sigma_c', 'nu', 'rho', 'b', 'c']); w.writerows(linhas)
    figura(res, nomes, 'fig_prcc_final.png')
