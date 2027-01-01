"""Simulated annealing com permutações: o problema do caixeiro-viajante (TSP).

Complemento do deck 5.2, sem slide próprio. Retoma a aplicação «Logística —
rotas de entrega» do deck 1.2, com um só veículo: sair do depósito, visitar
12 clientes uma vez cada e voltar, pelo caminho mais curto. A decisão é uma
ordem, e há 12!/2 = 239 500 800 voltas diferentes.

1. Referências: o ótimo exato (programação dinâmica), a heurística do vizinho
   mais próximo e a mesma volta melhorada por 2-opt.
2. Simulated annealing com duas vizinhanças, 30 corridas de voltas aleatórias
   (sementes 1..30): trocar duas posições ou inverter um troço. O algoritmo e
   os parâmetros são os mesmos; só muda o vizinho.
3. Com 60 clientes já não há ótimo exato por este método: comparam-se as
   heurísticas com 5 corridas do simulated annealing (sementes 1..5), sozinho e
   seguido de 2-opt (a ideia «SA -> método local» do deck).

A última linha confirma que nenhuma volta é mais curta do que o ótimo exato e
que o simulated annealing o encontra em mais de metade das corridas, com as duas
vizinhanças. Demora cerca de 15 segundos.
Correr (de qualquer pasta):  python ex05_2_tsp.py

Otimização — deck 5.2.  J. F. A. Madeira — Licença MIT.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import uc_setup  # noqa: F401,E402  (acrescenta as pastas do código da UC ao caminho)

import numpy as np

from sa_permutations import sa_permutations
from tsp import comprimento, distancias, dois_opt, held_karp, vizinho_mais_proximo

# Depósito (primeiro ponto) e 12 clientes, em km. Dados fictícios.
XY = np.array([[50, 50], [12, 80], [25, 15], [88, 30], [70, 90], [35, 62], [60, 20],
               [95, 70], [8, 40], [45, 88], [78, 55], [40, 35], [20, 58]])
D = distancias(XY)
m = len(D)

print("1. Depósito e 12 clientes")
vo, fo = held_karp(D)
vn = vizinho_mais_proximo(D)
v2 = dois_opt(vn, D)
fn, f2 = comprimento(vn, D), comprimento(v2, D)
print(f"   ótimo exato          {fo:8.3f} km   volta {' '.join(map(str, vo))}")
print(f"   vizinho mais próximo {fn:8.3f} km   (+{100 * (fn / fo - 1):.1f} %)")
print(f"   idem, com 2-opt      {f2:8.3f} km   (+{100 * (f2 / fo - 1):.1f} %)")

print("\n2. Simulated annealing: T0 = 50, alpha = 0.9, n = 20, Ts = 3, 30 corridas")
print("   vizinhança   chega ao ótimo   mediana      pior     n_f mediano")
sucesso, valores = {}, []
for tipo in ("troca", "inverte"):
    fs, nf = [], []
    for s in range(1, 31):
        rng = np.random.default_rng(s)
        _, fb, info = sa_permutations(lambda p: comprimento(p, D), rng.permutation(m),
                                      50, 0.9, 20, 3, tipo, rng)
        fs.append(fb)
        nf.append(info["nfev"])
    sucesso[tipo] = np.mean(np.array(fs) < fo + 1e-6)
    valores += fs
    print(f"   {tipo:10s}   {100 * sucesso[tipo]:10.0f} %   {np.median(fs):8.3f}  {max(fs):8.3f}"
          f"   {np.median(nf):10.0f}")

print("\n3. Depósito e 60 clientes (posições aleatórias, semente 0)")
DG = distancias(100 * np.random.default_rng(0).random((61, 2)))
vn = vizinho_mais_proximo(DG)
fn, f2g = comprimento(vn, DG), comprimento(dois_opt(vn, DG), DG)
fs, fl = [], []
for s in range(1, 6):
    rng = np.random.default_rng(s)
    vs, fb, _ = sa_permutations(lambda p: comprimento(p, DG), rng.permutation(61),
                                50, 0.9, 200, 2, "inverte", rng, nfmax=200000)
    fs.append(fb)
    fl.append(comprimento(dois_opt(vs, DG), DG))
print(f"   vizinho mais próximo {fn:8.3f} km")
print(f"   idem, com 2-opt      {f2g:8.3f} km")
for nome, v in (("SA, 5 corridas  ", fs), ("SA e depois 2-opt", fl)):
    print(f"   {nome:20s} {np.median(v):8.3f} km (mediana), {min(v):.3f} (melhor), {max(v):.3f} (pior)")

ok = min(valores + [f2]) > fo - 1e-6 and min(sucesso.values()) > 0.5
print(f"\nconfere com o ótimo exato: {'sim' if ok else 'não'}")
