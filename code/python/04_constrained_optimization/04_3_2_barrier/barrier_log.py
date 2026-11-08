"""Método da barreira logarítmica (penalização interior, IPFM).

min f(x)  s.a.  g_j(x) <= 0 (j = 1..m), a partir de x_1 com todos os g_j < 0:
minimiza-se phi(x, mu) = f(x) - mu sum_j ln(-g_j(x)) (só definida se todos os
g_j < 0; phi = inf se algum g_j >= 0) para mu decrescente (mu_{k+1} = alpha mu_k,
0 < alpha < 1), com arranque a quente: o ciclo k minimiza phi(., mu_k) a partir
de x_k e dá x_{k+1}.

Otimização — deck 4.3.2 (Método da função de penalização interior).
Reproduz os exemplos dos slides: ver ex04_3_2_barrier.py
Implementação didática — algumas salvaguardas de software profissional
não estão incluídas (p. ex. não tem Fase I: exige um ponto estritamente
admissível; não trata igualdades).

Importa `nelder_mead_comp` de code/python/common/. Os exemplos ex*.py tratam do caminho
(import uc_setup); fora deles, é preciso primeiro
    sys.path.insert(0, "<repo>/code/python"); import uc_setup

J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).
"""
from dataclasses import dataclass, field

import numpy as np

from nelder_mead_comp import nelder_mead_comp


def _vetor(v):
    return np.atleast_1d(np.asarray(v, float)).ravel()


def pbar(f, g, x, mu, contador=None):
    """phi(x, mu) = f(x) - mu sum_j ln(-g_j(x)); inf (sem avaliar f) se algum g_j(x) >= 0.

    contador : (opcional) dicionário; cada chamada com x fora de X soma 1 a
    contador["fora"] (essas chamadas avaliam g mas não f).
    """
    gx = _vetor(g(x))
    if np.any(gx >= 0):                    # só definida se todas as g_j < 0
        if contador is not None:
            contador["fora"] += 1
        return np.inf
    return f(x) - mu * np.sum(np.log(-gx))


@dataclass
class BarrierResult:
    """Resultado de `barrier_log` (os mesmos campos que `info` no MATLAB)."""
    x: np.ndarray             # x_{k+1} do último ciclo k (estritamente admissível)
    fx: float                 # f(x)
    nit: int                  # ciclos exteriores k feitos
    nfev: int                 # chamadas a phi nos ciclos + 1 (f(x) final): majorante de n_f
    nPev: int                 # chamadas a phi nos ciclos (sem a avaliação final)
    nfora: int                # chamadas a phi com x fora de X (avaliam g, não f)
    nfev_efetivo: int         # avaliações de f de facto: nPev - nfora + 1
    mu: float                 # mu_k do último ciclo
    lam: np.ndarray = field(default_factory=lambda: np.zeros(0))   # lambda_j = -mu/g_j(x) > 0
    ngev: int = 0             # o minimizador interno por omissão só usa valores de f
    nhev: int = 0
    history: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))
    cols: tuple = ()
    flag: int = 0
    message: str = ""


def barrier_log(f, g, x1, mu1, alpha, tol, tolx, kmax, interno=None, verbose=False):
    """Barreira logarítmica com arranque a quente (assinatura do slide).

    Parâmetros
    ----------
    f : função objetivo de x (vetor numpy)
    g : x -> valor ou vetor com as desigualdades g_j(x) <= 0
    x1 : ponto inicial x_1 ESTRITAMENTE admissível (todos os g_j(x1) < 0)
    mu1 : mu_1 > 0;  alpha : fator de redução, mu_{k+1} = alpha mu_k, 0 < alpha < 1
    tol, tolx : para no ciclo k se m mu_k <= tol (m mu = sum_j lambda_j (-g_j),
        complementaridade perturbada; m = número de desigualdades) e
        ||x_{k+1} - x_k|| / max(1, ||x_k||) <= tolx
    kmax : número máximo de ciclos exteriores
    interno : minimizador sem restrições do cap. 3, interno(phi, x) -> objeto com
        .x e .nfev (chamadas a phi); tem de aceitar phi = inf. Por omissão, o
        Nelder–Mead da UC (nelder_mead_comp, tolx = 1e-10, tolf = 1e-12, kmax = 2000)
    verbose : se True, imprime a tabela dos ciclos

    O ciclo k (k = 1, 2, ...) minimiza phi(., mu_k) a partir de x_k e dá x_{k+1}.

    Devolve
    -------
    BarrierResult com x, fx = f(x), nit (ciclos), nfev = chamadas a phi + 1
    (como no slide: majorante de n_f), nPev (chamadas a phi), nfora (chamadas a
    phi fora de X, que avaliam g mas não f), nfev_efetivo = nPev - nfora + 1,
    mu (o mu_k do último ciclo), lam = -mu/g(x) (estimativas dos lambda_j > 0), e
    history com a linha 0 = ponto inicial x_1 e a linha k (k = 1, ..., nit) = ciclo k:
    [k, mu_k, chamadas a phi (ciclo), fora de X (ciclo), chamadas a phi (acum.),
     x_{k+1}, lambda_1..lambda_m]
    (na linha 0: [0, nan, 0, 0, 0, x_1, nan...]).
    """
    if interno is None:
        interno = lambda phi, x: nelder_mead_comp(phi, x)
    x = np.array(x1, float).ravel()
    n = x.size
    g1 = _vetor(g(x)); m = g1.size
    if np.any(g1 >= 0):
        raise ValueError("barrier_log: x1 tem de ser estritamente admissível (g_j(x1) < 0).")
    cont = {"fora": 0}
    nPev = 0
    hist = [[0, np.nan, 0, 0, 0, *x] + [np.nan] * m]
    mu = float(mu1); flag = 1

    # --- núcleo (o dos slides, com as contagens) --------------------------
    for k in range(1, kmax + 1):
        phi = lambda z, mu=mu: pbar(f, g, z, mu, cont)  # inf fora de X
        fora0 = cont["fora"]
        r = interno(phi, x)                             # a partir de x_k
        xn = np.asarray(r.x, float).ravel()
        nPev += r.nfev
        lam = -mu / _vetor(g(xn))                       # lambda_j = -mu/g_j > 0
        hist.append([k, mu, r.nfev, cont["fora"] - fora0, nPev, *xn, *lam])
        if m * mu <= tol and np.linalg.norm(xn - x) / max(1, np.linalg.norm(x)) <= tolx:
            x = xn; flag = 0                            # m*mu = sum(lambda*(-g))
            break
        x = xn; mu = alpha * mu                         # reduzir mu
    # ----------------------------------------------------------------------

    hist = np.array(hist, float)
    nit = len(hist) - 1
    mu = float(hist[-1, 1]) if nit > 0 else mu          # mu_k do último ciclo
    fx = f(x)                                           # avaliação final
    nfev = nPev + 1
    nfora = cont["fora"]
    lam = -mu / _vetor(g(x))
    cols = (("k", "mu", "phi(ciclo)", "fora(ciclo)", "phi(acum)")
            + tuple("x%d" % (i + 1) for i in range(n))
            + tuple("lambda%d" % (j + 1) for j in range(m)))
    if flag == 0:
        msg = "m*mu <= tol e passo relativo <= tolx no ciclo %d (mu = %g)" % (nit, mu)
    else:
        msg = "atingiu kmax = %d ciclos (mu = %g)" % (kmax, mu)

    if verbose:
        print(("%3s %9s %10s %11s %9s" + " %10s" * (n + m)) % cols)
        for row in hist:
            mus = "%9s" % "-" if np.isnan(row[1]) else "%9.1e" % row[1]
            rest = " ".join("%10s" % "-" if np.isnan(v) else "%10.6f" % v for v in row[5:])
            print("%3d %s %10d %11d %9d %s" % (row[0], mus, row[2], row[3], row[4], rest))

    return BarrierResult(x=x, fx=fx, nit=nit, nfev=nfev, nPev=nPev, nfora=nfora,
                         nfev_efetivo=nPev - nfora + 1, mu=mu, lam=lam, history=hist,
                         cols=cols, flag=flag, message=msg)
