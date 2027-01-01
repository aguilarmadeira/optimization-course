"""Simulated annealing para permutações: min f(p), p uma ordem de 0, 1, ..., m-1.

É o algoritmo das aulas (ver simulated_annealing.py), com os mesmos passos e a
mesma regra de aceitação. Só muda o passo 2, a vizinhança:

  "troca"    trocar duas posições:            (1,2,3,4,5) -> (1,4,3,2,5)
  "inverte"  inverter um troço da permutação: (1,2,3,4,5) -> (1,4,3,2,5)
             (numa volta, muda só duas ligações: é o movimento 2-opt)

Otimização — deck 5.2 (Simulated annealing), «Permutações».
Exemplo: ver ex05_2_tsp.py (problema do caixeiro-viajante).

J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).
"""
import math

import numpy as np


def vizinho(p, tipo, rng):
    """Permutação vizinha de p (p não é alterada)."""
    i = rng.integers(len(p))
    j = (i + 1 + rng.integers(len(p) - 1)) % len(p)       # j != i
    if i > j:
        i, j = j, i
    q = p.copy()
    if tipo == "troca":
        q[i], q[j] = p[j], p[i]
    elif tipo == "inverte":
        q[i:j + 1] = p[i:j + 1][::-1]
    else:
        raise ValueError("vizinhança desconhecida: " + str(tipo))
    return q


def sa_permutations(f, p0, T0, alpha, n, Ts, tipo="inverte", rng=None, nfmax=100000):
    """Devolve (pbest, fbest, info): a melhor permutação visitada e o seu valor.

    f : função objetivo de uma permutação (vetor numpy de inteiros)
    p0 : permutação inicial
    T0, alpha, n, Ts : como em simulated_annealing (n aceites por temperatura)
    tipo : vizinhança, "troca" ou "inverte"
    rng : gerador numpy ou semente inteira
    nfmax : limite de avaliações de f (info["flag"] = 1 se for atingido)
    info : p e fp (ponto final), nfev, nacc, T, flag e history, com uma linha
           por avaliação: [n_f, T, f(p_t), f_best]
    """
    if rng is None or np.isscalar(rng):
        rng = np.random.default_rng(rng)
    p = np.array(p0, int)                                  # passo 1
    fp = f(p)
    pbest, fbest = p.copy(), fp
    T, t, nfev, flag = T0, 0, 1, 1
    history = [(1, T, fp, fbest)]
    while nfev < nfmax:
        q = vizinho(p, tipo, rng)                          # passo 2
        fq = f(q)
        nfev += 1
        aceite = fq < fp or rng.random() < math.exp(-(fq - fp) / T)   # passo 3
        Tk = T
        if aceite:
            p, fp, t = q, fq, t + 1
            if fp < fbest:
                pbest, fbest = p.copy(), fp
        history.append((nfev, Tk, fp, fbest))
        if aceite:                                         # passo 4
            if T < Ts:
                flag = 0
                break
            if t % n == 0:
                T *= alpha
    return pbest, fbest, dict(p=p, fp=fp, nfev=nfev, nacc=t, T=T, flag=flag,
                              history=np.array(history))
