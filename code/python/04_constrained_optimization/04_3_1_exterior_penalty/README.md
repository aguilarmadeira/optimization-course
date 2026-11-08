# 4.3.1 — Penalização exterior (Python)

Estado: **disponível**.

> **Notação das aulas.** Em 4.3, como nos apontamentos das aulas, as restrições escrevem-se g_j(x) ≤ 0 e h_i(x) = 0 e a função penalizada é φ(x, μ); em 4.2 escreve-se g_j ≥ 0. Os valores dos multiplicadores λ_j são os mesmos. No código, `lam` (`info.lambda` no MATLAB) são as estimativas dos λ_j e `lam_eq` (`info.lambda_eq`) = 2μh_i é o multiplicador λ de 4.1 (𝓛 = f + λh), = −β de 4.2.

- Módulo/função: `penalty_exterior.py` — `penalty_exterior(f, g, h, x1, mu1, c, tolviol, tolx, kmax, interno=None, verbose=False)` → `PenaltyResult`, com a assinatura e o núcleo do slide «No computador» (φ = f + μ(Σ(max{0, g_j})² + Σh_i²); o ciclo k minimiza φ(·, μ_k) a partir de x_k e dá x_{k+1}; para se v(x_{k+1}) ≤ `tolviol` e ‖x_{k+1} − x_k‖/max(1, ‖x_k‖) ≤ `tolx`, senão faz μ_{k+1} = cμ_k). Campos `mu`, `lam`, `lam_eq` (o `info.lambda_eq` do MATLAB), `nfev`.
- Minimizador interno: argumento opcional `interno(phi, x)`, que devolve um objeto com `.x` e `.nfev` (chamadas a φ). Por omissão, o Nelder–Mead da UC na versão da comparação: `nelder_mead_comp(phi, x)` (tolx = 10⁻¹⁰, tolf = 10⁻¹², kmax = 2000). O slide usa o `fminsearch` do MATLAB.
- `nelder_mead_comp.py` (em `code/python/common/`, partilhado com 4.3.2; encontrado através de `import uc_setup`) — o Nelder–Mead da UC na versão do script da comparação de 4.3.2 (ver abaixo).
- Exemplo: `ex04_3_1_exterior_penalty.py`, que reproduz os números do deck 4.3.1 e o lado exterior da comparação de 4.3.2 (os mesmos números que o exemplo MATLAB com `NelderMeadComp`).
- Apontamentos: `notes/pt/` (deck 4.3.1).

## Como correr

Só precisa de `numpy`. Na pasta desta secção:

```bash
python ex04_3_1_exterior_penalty.py
```

O exemplo usa também, a título informativo, `nelder_mead` da pasta `03_multivariate_optimization/03_2_3_nelder_mead/` (no `sys.path` através de `uc_setup`).

## Porquê `nelder_mead_comp` e não o `nelder_mead` do deck 3.2.3

Os números da comparação (844; 864 de (1,1)) vêm do Nelder–Mead didático de `make_figs_4comp.py`. Tem os mesmos coeficientes (1, 2, ½, ½), o mesmo simplex inicial (arestas de 5 %) e a mesma paragem que o `nelder_mead` da UC, mas difere em dois pormenores: (1) aceita a contração exterior só se f(x_oc) < f(x_r) (o pseudocódigo do deck 3.2.3 aceita com ≤) — com tolx = 10⁻¹⁰ há empates exatos perto da convergência; (2) calcula x_e = x_c + 2(x_c − x_w) e x_oc = x_c + ½(x_c − x_w) (os mesmos pontos em aritmética exata, arredondamentos diferentes). Com o `nelder_mead` do deck 3.2.3 obtém-se 866 e 873 em vez de 844 e 864 (o exemplo mostra-o). `nelder_mead_comp` é uma cópia adaptada com essas duas diferenças; é igual à da pasta `04_3_2_barrier`.

## O que o exemplo imprime

1. 1D (min x² s.a. 1 − x ≤ 0): x(μ) = ½, 0.909 para μ = 1, 10.
2. 2D (min x₁² + x₂² s.a. 1 − x₁ − x₂ ≤ 0), μ = 1, 10, 100, 1000 com arranque a quente: x(μ), g(x(μ)) = 0.333, 0.0476, 0.0050, 0.0005 (> 0: x(μ) fica fora de X), ‖x(μ) − x*‖, μ·‖x(μ) − x*‖ → 1/(2√2) (erro O(1/μ)), λ(μ) = 2μ max{0, g} → 1.
3. Restrição inativa (x₁² + x₂² − 9 ≤ 0): x(μ) = (1,1), λ(μ) = 0.
4. Escala das restrições (g̃₂ = 100(x₂ − 1)): x₁(μ), x₂(μ) e κ(∇²φ) para μ = 1, 10, 100.
5. Igualdade (min 2x₁² + x₂² s.a. x₁ + x₂ = 1): x(μ), h(x(μ)), λ(μ) = 2μh = −0.800, −1.250, −1.325, −1.332 → λ* = −4/3 (o λ de 4.1, 𝓛 = f + λh; o β de 4.2 é −λ).
6. A chamada do slide, com o interno por omissão.
7. Comparação (lado exterior): tabela dos ciclos de (0,0) e de (1,1) até ‖x_{k+1} − x*‖ ≤ 10⁻⁴.

## Saída esperada (resumo)

- Tabelas 1–5 iguais às dos slides (na notação de 4.3: g(x(μ)) > 0 em 2 e λ(μ) < 0 em 5).
- Chamada do slide: nit = 10 (μ = 10⁸), λ = 1.0010, 134–257 avaliações por ciclo, `nfev` = 1629. O slide (com o `fminsearch` do MATLAB) indica nit = 10, λ ≈ 1, 130–210 por ciclo. Com x(μ) exatos o critério valeria no ciclo 9; o passo do ciclo 9 é 1.3·10⁻⁶ > 10⁻⁶ por causa do erro do minimizador interno ao longo de g = 0 (φ mal condicionada). O nit depende do minimizador interno: é informativo e não entra na verificação.
- Comparação: de (0,0), 6 ciclos, n_f = 844 (mediana 140 por ciclo); de (1,1), 6 ciclos, n_f = 864.
- Última linha: `confere com os slides: sim`.

**Arredondamentos.** No exemplo, g = 1 − x₁ − x₂ escreve-se `1 - (x[0] + x[1])`. Com tolx = 10⁻¹⁰, o Nelder–Mead interno é sensível aos arredondamentos: escrito `1 - x[0] - x[1]`, que é o mesmo g em aritmética exata, mudam os empates perto da convergência, e a comparação dá 859 (de (0,0)) e 857 (de (1,1)) em vez de 844 e 864; a chamada do slide dá `nfev` = 1525 em vez de 1629. Os números dos slides são os da forma com parênteses.

**Contagens.** Cada chamada a φ avalia f uma vez: `nfev` = soma das chamadas a φ + 1, a avaliação final f(x). As avaliações de g e h não se contam em n_f. O ponto inicial x_1 não é avaliado à parte (entra como vértice do simplex do primeiro ciclo). Os n_f da comparação (844, 864) são sem a avaliação final, como no slide: `history[k, 3]`. `history` tem a linha 0 = ponto inicial x_1 e uma linha por ciclo k = 1, …, nit: `[k, μ_k, n_f(ciclo), n_f(acum.), viol(x_{k+1}), x_{k+1}, λ_1…λ_m, λ_eq_1…λ_eq_p]` (na linha 0, μ e os multiplicadores ficam `nan`); `mu` é o μ_k do último ciclo; `ngev = nhev = 0`.
Testado com Python 3.11 e numpy 2.4.
