"""Reproduz os exemplos do deck 4.3.1 (penalização exterior).

Notação de 4.3 (a das aulas): g_j(x) <= 0, h_i(x) = 0,
phi(x, mu) = f(x) + mu [ sum_j (max{0, g_j(x)})^2 + sum_i h_i(x)^2 ]; x(mu) minimiza phi(., mu).

1. «Ideia»: min x^2 s.a. 1 - x <= 0; x(mu) = mu/(1+mu): 1/2, 0.909 (mu = 1, 10).
2. «O exemplo nas contas» e «As KKT reaparecem»: min x1^2 + x2^2 s.a.
   1 - x1 - x2 <= 0, mu = 1, 10, 100, 1000: x(mu), g(x(mu)), ||x(mu) - x*|| = O(1/mu),
   lambda(mu) = 2 mu max{0, g(x(mu))}.
3. Restrição inativa: min (x1-1)^2 + (x2-1)^2 s.a. x1^2 + x2^2 - 9 <= 0:
   x(mu) = (1,1) e lambda(mu) = 0 para todo o mu.
4. «A escala das restrições importa»: g1 = x1 - 1, g2 = 100(x2 - 1), mu = 1, 10, 100.
5. «E com igualdades?»: min 2x1^2 + x2^2 s.a. x1 + x2 - 1 = 0: x(mu), h(x(mu)),
   lambda(mu) = 2 mu h(x(mu)) (o multiplicador lambda de 4.1, L = f + lambda h: lambda* = -4/3).
6. A chamada do slide «No computador» (tolviol = tolx = 1e-6, kmax = 12).
7. A comparação do deck 4.3.2 (lado exterior): de (0,0), 6 ciclos, n_f = 844;
   de (1,1), 6 ciclos, n_f = 864 (até ||x_{k+1} - x*|| <= 1e-4, sem a avaliação final).

Minimizador interno: o Nelder–Mead da UC na versão do script da comparação
(nelder_mead_comp, tolx = 1e-10, tolf = 1e-12, kmax = 2000; ver o cabeçalho
de nelder_mead_comp.py e o README). As tabelas 2-5 são uma única corrida
com arranque a quente (mu_1 = 1, c = 10), lida em history (linha k: mu_k e
x_{k+1} = x(mu_k)).
Os slides usam vírgula decimal; aqui usa-se o ponto.
Correr (de qualquer pasta):  python ex04_3_1_exterior_penalty.py

Otimização — deck 4.3.1.  J. F. A. Madeira — Licença MIT.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import uc_setup  # noqa: F401,E402  (acrescenta as pastas do código da UC ao caminho)

import numpy as np

from nelder_mead_comp import nelder_mead_comp
from penalty_exterior import penalty_exterior



def confere(v, s, d):
    """v confere com o valor s do slide, mostrado com d casas decimais?"""
    v = np.ravel(np.asarray(v, float)); s = np.ravel(np.asarray(s, float))
    d = np.ravel(np.asarray(d, float))
    return bool(np.all(np.abs(v - s) <= 0.5 * 10.0 ** (-d) * (1 + 1e-6)))


def simnao(c):
    return tuple("sim" if ci else "não" for ci in c)


NM = lambda phi, x: nelder_mead_comp(phi, x, 1e-10, 1e-12, 2000)   # interno dos exemplos
sem = lambda x: []                                                  # sem restrições deste tipo
ok = True
print("Otimização — deck 4.3.1: penalização exterior")

# ------------------------------------------------------------ 1. Ideia (1D)
r = penalty_exterior(lambda x: x[0]**2, lambda x: 1 - x[0], sem, [0.0], 1, 10, 0, 0, 2, NM)
xm = r.history[1:, 5]
print("\n1. min x^2 s.a. 1 - x <= 0: x(mu) = mu/(1+mu) (mu = 0: x(mu) = 0, o mínimo livre)")
for mui, xi in zip(r.history[1:, 1], xm):
    print("   mu = %4g: x(mu) = %.4f  (exato %.4f)" % (mui, xi, mui / (1 + mui)))
c = [confere(xm, [0.5, 0.909], 3)]
print("  x(mu) = 1/2, 0.909: %s" % simnao(c))
ok = ok and all(c)

# ------------------------------------------------------------ 2. O exemplo nas contas
f = lambda x: x[0]**2 + x[1]**2
g = lambda x: 1 - (x[0] + x[1])     # 1 - x1 - x2 <= 0 (com os parênteses: ver «Arredondamentos» no README)
xs = np.array([0.5, 0.5])
r = penalty_exterior(f, g, sem, [0, 0], 1, 10, 0, 0, 4, NM)
H = r.history[1:]
muv = H[:, 1]; X = H[:, 5:7]; lam = H[:, 7]
gv = 1 - X.sum(axis=1); err = np.linalg.norm(X - xs, axis=1)
print("\n2. min x1^2 + x2^2 s.a. 1 - x1 - x2 <= 0, de (0,0), mu_1 = 1, c = 10 (x* = (1/2,1/2), lambda* = 1)")
print("  %6s %18s %10s %14s %16s %11s %6s"
      % ("mu", "x(mu)", "g(x(mu))", "||x(mu)-x*||", "mu*||x(mu)-x*||", "lambda(mu)", "n_f"))
for i in range(4):
    print("  %6g  (%.4f; %.4f) %10.4f %14.5f %16.4f %11.4f %6d"
          % (muv[i], X[i, 0], X[i, 1], gv[i], err[i], muv[i] * err[i], lam[i], H[i, 2]))
print("  erro O(1/mu): mu*||x(mu) - x*|| -> 1/(2 sqrt 2) = %.4f;  lambda(mu) = 2mu/(1+2mu) -> 1"
      % (1 / (2 * np.sqrt(2))))
c = [confere(X, np.repeat([0.333, 0.476, 0.4975, 0.4998], 2).reshape(4, 2),
             np.repeat([3, 3, 4, 4], 2).reshape(4, 2)),
     confere(gv, [0.333, 0.0476, 0.0050, 0.0005], [3, 4, 4, 4]),
     confere(err, [0.236, 0.0337, 0.0035, 0.00035], [3, 4, 4, 5]),
     confere(lam, [0.667, 0.952, 0.995, 0.9995], [3, 3, 3, 4])]
print("  x(mu): %s | g(x(mu)): %s | ||x(mu) - x*||: %s | lambda(mu): %s" % simnao(c))
ok = ok and all(c)

# ------------------------------------------------------------ 3. Restrição inativa
r = penalty_exterior(lambda x: (x[0] - 1)**2 + (x[1] - 1)**2, lambda x: x[0]**2 + x[1]**2 - 9,
                     sem, [0, 0], 1, 10, 0, 0, 4, NM)
H = r.history[1:]
print("\n3. Restrição inativa: min (x1-1)^2 + (x2-1)^2 s.a. x1^2 + x2^2 - 9 <= 0")
for row in H:
    print("   mu = %4g: x(mu) = (%.4f; %.4f), g = %.4f, lambda(mu) = %.4f"
          % (row[1], row[5], row[6], row[5]**2 + row[6]**2 - 9, row[7]))
print("   (%s: x não mudou e a violação é 0)" % r.message)
c = [confere(H[:, 5:7], np.ones_like(H[:, 5:7]), 4), confere(H[:, 7], 0 * H[:, 7], 4)]
print("  x(mu) = (1,1): %s | lambda(mu) = 0: %s" % simnao(c))
ok = ok and all(c)

# ------------------------------------------------------------ 4. Escala das restrições
fe = lambda x: (x[0] - 2)**2 + (x[1] - 2)**2
r = penalty_exterior(fe, lambda x: [x[0] - 1, 100 * (x[1] - 1)], sem, [0, 0], 1, 10, 0, 0, 3, NM)
H = r.history[1:]
kap = (2 + 2e4 * H[:, 1]) / (2 + 2 * H[:, 1])     # Hessiana de phi em x(mu): diag(2+2mu, 2+2e4 mu)
print("\n4. Escala: min (x1-2)^2 + (x2-2)^2 s.a. x1 - 1 <= 0 e 100(x2 - 1) <= 0 (x* = (1,1))")
print("  %6s %10s %12s %10s" % ("mu", "x1(mu)", "x2(mu)", "kappa"))
for i in range(3):
    print("  %6g %10.4f %12.7f %10.0f" % (H[i, 1], H[i, 5], H[i, 6], kap[i]))
r2 = penalty_exterior(fe, lambda x: [x[0] - 1, x[1] - 1], sem, [0, 0], 1, 10, 0, 0, 1, NM)
print("  com g2 = x2 - 1 e mu = 1: x(mu) = (%.4f; %.4f) = ((2+mu)/(1+mu), (2+mu)/(1+mu)), kappa = 1"
      % tuple(r2.x))
c = [confere(H[:, 5], [1.50, 1.091, 1.0099], [2, 3, 4]),
     confere(H[:, 6], [1.0001, 1.00001, 1.000001], [4, 5, 6]),
     confere(kap, [5000, 9091, 9901], 0), confere(r2.x, [1.5, 1.5], 4)]
print("  x1(mu): %s | x2(mu): %s | kappa: %s | com g2: %s" % simnao(c))
ok = ok and all(c)

# ------------------------------------------------------------ 5. Igualdades
r = penalty_exterior(lambda x: 2 * x[0]**2 + x[1]**2, sem, lambda x: x[0] + x[1] - 1,
                     [0, 0], 1, 10, 0, 0, 4, NM)
H = r.history[1:]
X = H[:, 5:7]; hv = X.sum(axis=1) - 1; lam_eq = H[:, 7]
print("\n5. Igualdade: min 2x1^2 + x2^2 s.a. x1 + x2 - 1 = 0 (x* = (1/3, 2/3), lambda* = -4/3, L = f + lambda h)")
for i in range(4):
    print("   mu = %4g: x(mu) = (%.4f; %.4f), h = %.4f, lambda(mu) = 2 mu h = %.3f"
          % (H[i, 1], X[i, 0], X[i, 1], hv[i], lam_eq[i]))
c = [confere(X, [[0.2000, 0.4000], [0.3125, 0.6250], [0.3311, 0.6623], [0.3331, 0.6662]], 4),
     confere(hv, [-0.4000, -0.0625, -0.0066, -0.0007], 4),
     confere(lam_eq, [-0.800, -1.250, -1.325, -1.332], 3)]
print("  x(mu): %s | h(x(mu)): %s | lambda(mu): %s" % simnao(c))
ok = ok and all(c)

# ------------------------------------------------------------ 6. Chamada do slide
print("\n6. Chamada do slide: penalty_exterior(f, g, h, [0, 0], 0.1, 10, 1e-6, 1e-6, 12)")
print("   (interno por omissão: nelder_mead_comp; o slide usa o fminsearch do MATLAB)")
r = penalty_exterior(f, g, sem, [0, 0], 0.1, 10, 1e-6, 1e-6, 12, verbose=True)
nfc = r.history[1:, 2]
print("   nit = %d (mu = %g), lambda = %.4f, n_f por ciclo %d-%d, nfev = %d (inclui f(x) final)"
      % (r.nit, r.mu, r.lam[0], nfc.min(), nfc.max(), r.nfev))
print("   %s" % r.message)
H = r.history
print("   nota: com x(mu) exatos o critério valeria no ciclo 9 (viol = 5e-8, passo = %.1e); aqui o passo"
      % (np.sqrt(2) * (1e7 / (1 + 2e7) - 1e6 / (1 + 2e6))))
print("         no ciclo 9 é %.1e > 1e-6 (erro do interno ao longo de g = 0, phi mal condicionada)"
      % (np.linalg.norm(H[9, 5:7] - H[8, 5:7]) / max(1, np.linalg.norm(H[8, 5:7]))))
print("   slide (fminsearch do MATLAB): nit = 10 (mu = 1e8); lambda ~ 1; nfev ~ 130-210 por ciclo")
c = [abs(r.lam[0] - 1) <= 0.01]
print("  lambda ~ 1 (a menos de 1 %%): %s | nit = 10: %s (informativo: depende do minimizador interno)"
      % (simnao(c)[0], "sim" if r.nit == 10 else "não"))
ok = ok and all(c)

# ------------------------------------------------------------ 7. Comparação (deck 4.3.2)
print("\n7. Comparação exterior vs. interior (deck 4.3.2), lado exterior: mu_1 = 0.1, c = 10,")
print("   tolerâncias internas 1e-10; para no 1.º ciclo k com ||x_{k+1} - x*|| <= 1e-4 (lido em history)")


def ciclos_ate(r, tol=1e-4):
    """1.º ciclo k com ||x_{k+1} - x*|| <= tol e n_f acumulado até aí (sem a avaliação final)."""
    H = r.history
    e = np.linalg.norm(H[1:, 5:7] - xs, axis=1)
    k = int(np.argmax(e <= tol)) + 1
    return k, int(H[k, 3]), H[1:k + 1, 2]


res = {}
for x1 in ([0.0, 0.0], [1.0, 1.0]):
    r = penalty_exterior(f, g, sem, x1, 0.1, 10, 0, 0, 12, NM)
    k, nf, nfc = ciclos_ate(r)
    res[tuple(x1)] = (k, nf, int(np.median(nfc)))
    print("   de x_1 = (%g,%g):" % tuple(x1))
    for row in r.history[1:k + 1]:
        print("     k = %d  mu = %8.1e  x_{k+1} = (%.5f, %.5f)  ||x_{k+1} - x*|| = %.1e  n_f = %3d  acum. = %d"
              % (row[0], row[1], row[5], row[6], np.linalg.norm(row[5:7] - xs), row[2], row[3]))
    print("     -> %d ciclos, n_f = %d, mediana por ciclo = %d" % res[tuple(x1)])
c = [res[(0.0, 0.0)][:2] == (6, 844), res[(0.0, 0.0)][2] == 140, res[(1.0, 1.0)][:2] == (6, 864)]
print("  (0,0): 6 ciclos, n_f = 844: %s | mediana 140 (~140 por ciclo): %s | (1,1): 6 ciclos, n_f = 864: %s"
      % simnao(c))
ok = ok and all(c)

# informativo: o mesmo com o nelder_mead do deck 3.2.3 (contração exterior aceite com <=)
from nelder_mead import nelder_mead  # noqa: E402  (deck 3.2.3)
NM3 = lambda phi, x: nelder_mead(phi, x, 1e-10, 1e-12, 2000)
v = [ciclos_ate(penalty_exterior(f, g, sem, x1, 0.1, 10, 0, 0, 12, NM3))[:2]
     for x1 in ([0, 0], [1, 1])]
print("   informativo — com nelder_mead do deck 3.2.3 (aceita a contração exterior com <=):")
print("   (0,0): %d ciclos, n_f = %d;  (1,1): %d ciclos, n_f = %d" % (*v[0], *v[1]))

print("\nconfere com os slides: %s" % ("sim" if ok else "não"))
