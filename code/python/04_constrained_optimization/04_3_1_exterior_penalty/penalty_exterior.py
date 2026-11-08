"""Método da função de penalização exterior (EPFM).

min f(x)  s.a.  h_i(x) = 0 (i = 1..p),  g_j(x) <= 0 (j = 1..m):
minimiza-se phi(x, mu) = f(x) + mu [ sum_j (max{0, g_j(x)})^2 + sum_i h_i(x)^2 ],
mu > 0, para mu crescente (mu_{k+1} = c mu_k, c > 1), com arranque a quente:
o ciclo k minimiza phi(., mu_k) a partir de x_k e dá x_{k+1}.

Otimização — deck 4.3.1 (Método da função de penalização exterior).
Reproduz os exemplos dos slides: ver ex04_3_1_exterior_penalty.py
Implementação didática — algumas salvaguardas de software profissional
não estão incluídas (p. ex. não põe as restrições em escalas comparáveis
nem adapta c ou a tolerância interna ao longo dos ciclos).

Importa `nelder_mead_comp` de code/python/common/. Os exemplos ex*.py tratam do caminho
(import uc_setup); fora deles, é preciso primeiro
    sys.path.insert(0, "<repo>/code/python"); import uc_setup

J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).
"""
from dataclasses import dataclass, field

import numpy as np

from nelder_mead_comp import nelder_mead_comp


@dataclass
class PenaltyResult:
    """Resultado de `penalty_exterior` (os mesmos campos que `info` no MATLAB)."""
    x: np.ndarray             # x_{k+1} do último ciclo k
    fx: float                 # f(x)
    nit: int                  # ciclos exteriores k feitos
    nfev: int                 # avaliações de f: chamadas a phi nos ciclos + 1 (f(x) final)
    mu: float                 # mu_k do último ciclo
    lam: np.ndarray = field(default_factory=lambda: np.zeros(0))     # 2 mu max{0, g_j(x)}  (info.lambda)
    lam_eq: np.ndarray = field(default_factory=lambda: np.zeros(0))  # 2 mu h_i(x)  (info.lambda_eq)
    ngev: int = 0             # o minimizador interno por omissão só usa valores de f
    nhev: int = 0
    history: np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))
    cols: tuple = ()
    flag: int = 0
    message: str = ""


def _vetor(v):
    return np.atleast_1d(np.asarray(v, float)).ravel()


def penalty_exterior(f, g, h, x1, mu1, c, tolviol, tolx, kmax, interno=None, verbose=False):
    """Penalização exterior com arranque a quente (assinatura do slide).

    Parâmetros
    ----------
    f : função objetivo de x (vetor numpy)
    g : x -> valor ou vetor com as desigualdades g_j(x) <= 0 (lambda x: [] se não houver)
    h : x -> valor ou vetor com as igualdades h_i(x) = 0 (lambda x: [] se não houver)
    x1 : ponto inicial x_1 (não precisa de ser admissível)
    mu1 : mu_1 > 0;  c : fator de aumento, mu_{k+1} = c mu_k, c > 1
    tolviol, tolx : para no ciclo k se v(x_{k+1}) <= tolviol e
        ||x_{k+1} - x_k|| / max(1, ||x_k||) <= tolx, com a violação
        v(x) = max(max_j max{0, g_j(x)}, max_i |h_i(x)|)
    kmax : número máximo de ciclos exteriores
    interno : minimizador sem restrições do cap. 3, interno(phi, x) -> objeto com
        .x e .nfev (chamadas a phi); por omissão, o Nelder–Mead da UC
        (nelder_mead_comp, tolx = 1e-10, tolf = 1e-12, kmax = 2000)
    verbose : se True, imprime a tabela dos ciclos

    O ciclo k (k = 1, 2, ...) minimiza phi(., mu_k) a partir de x_k e dá x_{k+1}.

    Devolve
    -------
    PenaltyResult com x, fx = f(x), nit (ciclos), nfev (todas as chamadas a f:
    chamadas a phi nos ciclos + a avaliação final f(x); cada chamada a phi avalia
    f uma vez), mu (o mu_k do último ciclo), lam = 2 mu max{0, g(x)} (estimativas
    dos lambda_j, KKT com g <= 0), lam_eq = 2 mu h(x) (o multiplicador lambda de
    4.1, L = f + lambda h; = -beta de 4.2), e history com a linha 0 = ponto
    inicial x_1 e a linha k (k = 1, ..., nit) = ciclo k:
    [k, mu_k, n_f(ciclo), n_f(acum.), viol(x_{k+1}), x_{k+1}, lambda_1..lambda_m,
     lambda_eq_1..lambda_eq_p]
    (na linha 0: [0, nan, 0, 0, viol(x_1), x_1, nan...]).
    """
    if interno is None:
        interno = lambda phi, x: nelder_mead_comp(phi, x)
    x = np.array(x1, float).ravel()
    n = x.size
    m = _vetor(g(x)).size
    p = _vetor(h(x)).size
    viol = lambda z: max(np.max(np.maximum(_vetor(g(z)), 0), initial=0.0),
                         np.max(np.abs(_vetor(h(z))), initial=0.0))
    nfev = 0
    hist = [[0, np.nan, 0, 0, viol(x), *x] + [np.nan] * (m + p)]
    mu = float(mu1); flag = 1

    # --- núcleo (o dos slides, com as contagens) --------------------------
    mx = lambda z: np.maximum(z, 0)                     # max{0, g}
    for k in range(1, kmax + 1):
        phi = lambda z, mu=mu: f(z) + mu * (np.sum(mx(_vetor(g(z)))**2) + np.sum(_vetor(h(z))**2))
        r = interno(phi, x)                             # a partir de x_k
        xn = np.asarray(r.x, float).ravel()
        nfev += r.nfev
        v = viol(xn)
        hist.append([k, mu, r.nfev, nfev, v, *xn,
                     *(2 * mu * mx(_vetor(g(xn)))), *(2 * mu * _vetor(h(xn)))])
        if v <= tolviol and np.linalg.norm(xn - x) / max(1, np.linalg.norm(x)) <= tolx:
            x = xn; flag = 0
            break
        x = xn; mu = c * mu                             # aumentar mu
    # ----------------------------------------------------------------------

    hist = np.array(hist, float)
    nit = len(hist) - 1
    mu = float(hist[-1, 1]) if nit > 0 else mu          # mu_k do último ciclo
    fx = f(x); nfev += 1                                # avaliação final
    lam = 2 * mu * mx(_vetor(g(x)))                     # lambda_j = 2 mu max{0, g_j}
    lam_eq = 2 * mu * _vetor(h(x))                      # 2 mu h_i: o lambda de 4.1 (L = f + lambda h)
    cols = (("k", "mu", "n_f(ciclo)", "n_f(acum)", "viol")
            + tuple("x%d" % (i + 1) for i in range(n))
            + tuple("lambda%d" % (j + 1) for j in range(m))
            + tuple("lambda_eq%d" % (i + 1) for i in range(p)))
    if flag == 0:
        msg = "viol <= tolviol e passo relativo <= tolx no ciclo %d (mu = %g)" % (nit, mu)
    else:
        msg = "atingiu kmax = %d ciclos (mu = %g)" % (kmax, mu)

    if verbose:
        print(("%3s %9s %10s %9s %10s" + " %10s" * (n + m + p)) % cols)
        for row in hist:
            mus = "%9s" % "-" if np.isnan(row[1]) else "%9.1e" % row[1]
            rest = " ".join("%10s" % "-" if np.isnan(v) else "%10.6f" % v for v in row[5:])
            print("%3d %s %10d %9d %10.2e %s" % (row[0], mus, row[2], row[3], row[4], rest))

    return PenaltyResult(x=x, fx=fx, nit=nit, nfev=nfev, mu=mu, lam=lam, lam_eq=lam_eq,
                         history=hist, cols=cols, flag=flag, message=msg)
