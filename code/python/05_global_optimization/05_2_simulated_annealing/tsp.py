"""Problema do caixeiro-viajante (TSP): funções de apoio a ex05_2_tsp.py.

Uma volta é uma permutação dos m pontos; depois do último volta-se ao primeiro.

  distancias(XY)              matriz das distâncias euclidianas
  comprimento(volta, D)       comprimento da volta fechada
  vizinho_mais_proximo(D)     heurística: ir sempre ao ponto livre mais próximo
  dois_opt(volta, D)          pesquisa local: inverter troços enquanto melhora
  held_karp(D)                ótimo exato por programação dinâmica (m pequeno)

Otimização — deck 5.2.  J. F. A. Madeira — Licença MIT.
"""
import numpy as np


def distancias(XY):
    XY = np.asarray(XY, float)
    return np.sqrt(((XY[:, None, :] - XY[None, :, :]) ** 2).sum(axis=2))


def comprimento(volta, D):
    volta = np.asarray(volta)
    return float(D[volta, np.roll(volta, -1)].sum())


def vizinho_mais_proximo(D, inicio=0):
    livres = [i for i in range(len(D)) if i != inicio]
    volta = [inicio]
    while livres:
        k = min(livres, key=lambda j: D[volta[-1], j])
        livres.remove(k)
        volta.append(k)
    return np.array(volta)


def dois_opt(volta, D):
    """Percorre os troços [i, j] e aceita logo a primeira inversão que melhora."""
    v = np.array(volta)
    m = len(v)
    melhorou = True
    while melhorou:
        melhorou = False
        for i in range(1, m - 1):
            for j in range(i + 1, m):
                a, b, c, d = v[i - 1], v[i], v[j], v[(j + 1) % m]
                if D[a, c] + D[b, d] < D[a, b] + D[c, d] - 1e-10:
                    v[i:j + 1] = v[i:j + 1][::-1].copy()
                    melhorou = True
    return v


def held_karp(D):
    """C[S, j]: menor caminho que sai de 0, visita o conjunto S e acaba em j.

    Custa da ordem de m^2 * 2^m operações: m = 13 é imediato, m = 30 é impossível.
    """
    m = len(D) - 1                       # pontos 1..m; o bit j-1 representa o ponto j
    E = D[1:, 1:]
    C = np.full((2 ** m, m), np.inf)
    ant = np.zeros((2 ** m, m), int)
    for j in range(m):
        C[1 << j, j] = D[0, j + 1]
    for S in range(1, 2 ** m):
        for j in range(m):
            if S >> j & 1 and S != 1 << j:
                c = C[S ^ (1 << j)] + E[:, j]
                ant[S, j] = np.argmin(c)
                C[S, j] = c[ant[S, j]]
    S = 2 ** m - 1
    j = int(np.argmin(C[S] + D[1:, 0]))
    fbest = float(C[S, j] + D[j + 1, 0])
    volta = []
    while S:
        volta.append(j + 1)
        S, j = S ^ (1 << j), int(ant[S, j])
    return np.array([0] + volta[::-1]), fbest
