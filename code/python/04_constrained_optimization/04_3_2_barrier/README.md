# 4.3.2 — Barreira logarítmica (Python)

Estado: **disponível**.

> **Notação das aulas.** Em 4.3, como nos apontamentos das aulas, as restrições escrevem-se g_j(x) ≤ 0 e h_i(x) = 0 e a função penalizada é φ(x, μ); em 4.2 escreve-se g_j ≥ 0. Os valores dos multiplicadores λ_j são os mesmos. No código, `lam` (`info.lambda` no MATLAB) são as estimativas dos λ_j; nas igualdades (só na penalização exterior, 4.3.1), `lam_eq` (`info.lambda_eq`) = 2μh_i é o multiplicador λ de 4.1 (𝓛 = f + λh), = −β de 4.2.

- Módulo/funções: `barrier_log.py` — `barrier_log(f, g, x1, mu1, alpha, tol, tolx, kmax, interno=None, verbose=False)` → `BarrierResult`, com a assinatura e o núcleo do slide «No computador» (φ = `pbar(f, g, x, mu)`; o ciclo k minimiza φ(·, μ_k) a partir de x_k e dá x_{k+1}; λ = −μ/g; para se m·μ_k ≤ `tol` (m = número de desigualdades) e ‖x_{k+1} − x_k‖/max(1, ‖x_k‖) ≤ `tolx`, senão faz μ_{k+1} = αμ_k); `pbar(f, g, x, mu, contador=None)`: `inf` se algum g_j ≥ 0 (sem avaliar f), senão f − μ Σ ln(−g_j); com `contador` (dicionário), soma 1 a `contador["fora"]` em cada chamada fora de X. Campos `mu`, `lam`, `nfev`.
- Minimizador interno: argumento opcional `interno(phi, x)`, que devolve um objeto com `.x` e `.nfev` (chamadas a φ) e tem de aceitar φ = `inf`. Por omissão, `nelder_mead_comp(phi, x)` (tolx = 10⁻¹⁰, tolf = 10⁻¹², kmax = 2000). O slide usa o `fminsearch` do MATLAB.
- `nelder_mead_comp.py` (em `code/python/common/`, o mesmo de 4.3.1; encontrado através de `import uc_setup`) — o Nelder–Mead da UC na versão do script da comparação (ver o README de `04_3_1_exterior_penalty` para as duas diferenças em relação ao `nelder_mead` do deck 3.2.3).
- Exemplo: `ex04_3_2_barrier.py`, que reproduz os números do deck 4.3.2, incluindo a comparação exterior vs. interior (importa `penalty_exterior` da pasta `04_3_1_exterior_penalty/`, no `sys.path` através de `uc_setup`). Os mesmos números que o exemplo MATLAB com `NelderMeadComp`.
- Apontamentos: `notes/pt/` (deck 4.3.2).

## Como correr

Só precisa de `numpy`. Na pasta desta secção:

```bash
python ex04_3_2_barrier.py
```

## O que o exemplo imprime

1. 1D (min x² s.a. 1 − x ≤ 0, de x = 2): x(μ) = 1.366, 1.048, 1.005 para μ = 1, 0.1, 0.01.
2. 2D (min x₁² + x₂² s.a. 1 − x₁ − x₂ ≤ 0, de (1,1)), μ = 1, 0.1, 0.01, 0.001 com arranque a quente: x(μ), g(x(μ)) = −0.618, −0.0916, −0.0099, −0.0010 (< 0: x(μ) fica dentro de X), ‖x(μ) − x*‖, ‖x(μ) − x*‖/μ → 1/√2 (erro O(μ)), λ(μ) = −μ/g → 1, e as chamadas a φ e fora de X por ciclo.
3. Barreira inversa φ = f − μ/g com μ = 0.01: x(μ) = (0.548; 0.548), contra (0.505; 0.505) da log.
4. Restrição inativa (x₁² + x₂² − 9 ≤ 0): x(μ) = (0.882; 0.882) e (0.986; 0.986) para μ = 1, 0.1; λ(μ) = −μ/g → 0.
5. A chamada do slide, com o interno por omissão.
6. A comparação do slide «Exterior vs. interior» e a tabela ciclos / mediana por ciclo / total.

## Saída esperada (resumo)

- Tabelas 1–4 iguais às dos slides (na notação de 4.3: g(x(μ)) < 0 em 2).
- Chamada do slide: nit = 10 (μ = 10⁻⁹), λ = 1.0075, 144–236 chamadas a φ por ciclo, `nfev` = 1676 (287 fora de X; n_f efetivo 1389). O slide (com o `fminsearch` do MATLAB) indica nit = 10, λ ≈ 1, 140–190 por ciclo. O nit = 10 não depende do minimizador: o μ do ciclo 9 é 0.1⁸ calculado por multiplicações sucessivas, 1.0000000000000005·10⁻⁸ > `tol` = 10⁻⁸, pelo que m·μ ≤ `tol` só pode valer a partir do ciclo 10.
- Comparação (mesmo `nelder_mead_comp`, tolerâncias 10⁻¹⁰): barreira de (1,1) em 5 ciclos, 743 chamadas a φ, 26 fora de X, n_f = 717; exterior de (0,0) em 6 ciclos, n_f = 844, e de (1,1), n_f = 864; medianas por ciclo 140 e 146. Com o `nelder_mead` do deck 3.2.3 (contração exterior aceite com ≤): 739 chamadas a φ, 26 fora, n_f = 713 (informativo).
- Última linha: `confere com os slides: sim` (o nit da chamada do slide é informativo; o λ ≈ 1, a menos de 1 %, entra na verificação).

**Arredondamentos.** No exemplo, g = 1 − x₁ − x₂ escreve-se `1 - (x[0] + x[1])`. Com tolx = 10⁻¹⁰, o Nelder–Mead interno é sensível aos arredondamentos: escrito `1 - x[0] - x[1]`, que é o mesmo g em aritmética exata, a comparação dá 729 chamadas a φ e n_f = 703 em vez de 743 e 717, e na chamada do slide λ = 0.9895. Os números dos slides são os da forma com parênteses.

**Contagens.** Como no slide, `nfev` = chamadas a φ + 1 (a avaliação final f(x)): é um **majorante** de n_f, porque as chamadas com x fora de X avaliam g mas não f. O resultado traz também `nPev` (chamadas a φ, sem a final), `nfora` (fora de X) e `nfev_efetivo` = nPev − nfora + 1. Os números da comparação (743, 717) são sem a avaliação final, como no slide. O ponto inicial x_1 não é avaliado à parte (entra como vértice do simplex do primeiro ciclo). `history` tem a linha 0 = ponto inicial x_1 e uma linha por ciclo k = 1, …, nit: `[k, μ_k, φ(ciclo), fora(ciclo), φ(acum.), x_{k+1}, λ_1…λ_m]` (na linha 0, μ e λ ficam `nan`); `mu` é o μ_k do último ciclo; `ngev = nhev = 0`.
Testado com Python 3.11 e numpy 2.4.
