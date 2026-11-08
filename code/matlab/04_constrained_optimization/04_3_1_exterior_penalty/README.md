# 4.3.1 — Penalização exterior (MATLAB)

Estado: **disponível**.

> **Notação das aulas.** Em 4.3, como nos apontamentos das aulas, as restrições escrevem-se g_j(x) ≤ 0 e h_i(x) = 0 e a função penalizada é φ(x, μ); em 4.2 escreve-se g_j ≥ 0. Os valores dos multiplicadores λ_j são os mesmos. No código, `info.lambda` (`lam` em Python) são as estimativas dos λ_j e `info.lambda_eq` (`lam_eq`) = 2μh_i é o multiplicador λ de 4.1 (𝓛 = f + λh), = −β de 4.2.

- Função: `PenaltyExterior.m` — `[x, fx, info] = PenaltyExterior(f, g, h, x1, mu1, c, tolviol, tolx, kmax, interno, verbose)`, com a assinatura e o núcleo do slide «No computador» (φ = f + μ(Σ(max{0, g_j})² + Σh_i²); o ciclo k minimiza φ(·, μ_k) a partir de x_k e dá x_{k+1}; para se v(x_{k+1}) ≤ `tolviol` e ‖x_{k+1} − x_k‖/max(1, ‖x_k‖) ≤ `tolx`, senão faz μ_{k+1} = cμ_k). Devolve `info.nfev`, `info.mu`, `info.lambda`, `info.lambda_eq`.
- Minimizador interno: argumento opcional `interno`, um handle `[xn, phin, out] = interno(phi, x)` com `out.nfev` = chamadas a φ. Por omissão, o do slide: `fminsearch(phi, x, opt)` com `opt = optimset('TolX', 1e-10, 'TolFun', 1e-10, 'MaxFunEvals', 2000, 'MaxIter', 2000)` e `out.nfev = funcCount`.
- `NelderMeadComp.m` (em `code/matlab/common/`, partilhado com 4.3.2; posto no caminho por `uc_setup`) — o Nelder–Mead da UC na versão do script da comparação de 4.3.2 (ver abaixo). É o interno dos exemplos: `@(phi, x) NelderMeadComp(phi, x, 1e-10, 1e-12, 2000)`.
- Exemplo: `ex04_3_1_exterior_penalty.m`, que reproduz os números do deck 4.3.1 e o lado exterior da comparação de 4.3.2.
- Apontamentos: `notes/pt/` (deck 4.3.1).

## Como correr

Na pasta desta secção, em MATLAB ou GNU Octave:

```matlab
ex04_3_1_exterior_penalty
```

(em Octave, na linha de comandos: `octave --no-gui --quiet --eval "ex04_3_1_exterior_penalty"`). A ajuda: `help PenaltyExterior`, `help NelderMeadComp`. O exemplo usa também, a título informativo, `NelderMead` da pasta `03_multivariate_optimization/03_2_3_nelder_mead/` (no caminho através de `uc_setup`).

## Porquê `NelderMeadComp` e não o `NelderMead` do deck 3.2.3

Os números da comparação (844; 864 de (1,1)) vêm do Nelder–Mead didático de `make_figs_4comp.py`. Tem os mesmos coeficientes (1, 2, ½, ½), o mesmo simplex inicial (arestas de 5 %) e a mesma paragem que o `NelderMead` da UC, mas difere em dois pormenores: (1) aceita a contração exterior só se f(x_oc) < f(x_r) (o pseudocódigo do deck 3.2.3 aceita com ≤) — com tolx = 10⁻¹⁰ há empates exatos perto da convergência; (2) calcula x_e = x_c + 2(x_c − x_w) e x_oc = x_c + ½(x_c − x_w) (os mesmos pontos em aritmética exata, arredondamentos diferentes). Com o `NelderMead` do deck 3.2.3 obtém-se 866 e 873 em vez de 844 e 864 (o exemplo mostra-o). `NelderMeadComp` é uma cópia adaptada com essas duas diferenças; é igual à da pasta `04_3_2_barrier`.

## O que o exemplo imprime

1. 1D (min x² s.a. 1 − x ≤ 0): x(μ) = ½, 0.909 para μ = 1, 10.
2. 2D (min x₁² + x₂² s.a. 1 − x₁ − x₂ ≤ 0), μ = 1, 10, 100, 1000 com arranque a quente: x(μ), g(x(μ)) = 0.333, 0.0476, 0.0050, 0.0005 (> 0: x(μ) fica fora de X), ‖x(μ) − x*‖, μ·‖x(μ) − x*‖ → 1/(2√2) (erro O(1/μ)), λ(μ) = 2μ max{0, g} → 1.
3. Restrição inativa (x₁² + x₂² − 9 ≤ 0): x(μ) = (1,1), λ(μ) = 0.
4. Escala das restrições (g̃₂ = 100(x₂ − 1)): x₁(μ), x₂(μ) e κ(∇²φ) para μ = 1, 10, 100.
5. Igualdade (min 2x₁² + x₂² s.a. x₁ + x₂ = 1): x(μ), h(x(μ)), λ(μ) = 2μh = −0.800, −1.250, −1.325, −1.332 → λ* = −4/3 (o λ de 4.1, 𝓛 = f + λh; o β de 4.2 é −λ).
6. A chamada do slide, (a) com o `fminsearch` (informativo) e (b) com `NelderMeadComp`.
7. Comparação (lado exterior): tabela dos ciclos de (0,0) e de (1,1) até ‖x_{k+1} − x*‖ ≤ 10⁻⁴.

## Saída esperada (resumo)

- Tabelas 1–5 iguais às dos slides (na notação de 4.3: g(x(μ)) > 0 em 2 e λ(μ) < 0 em 5).
- Chamada do slide com `NelderMeadComp`: nit = 10 (μ = 10⁸), λ = 1.0010, 134–257 avaliações por ciclo, `info.nfev` = 1629.
- Chamada do slide com o `fminsearch` do **Octave 8.4**: nit = 9 (μ = 10⁷), λ = 1.0000, 156–191 por ciclo. O slide (com o `fminsearch` do MATLAB) indica nit = 10 (μ = 10⁸). Não se força: com x(μ) exatos o critério já vale no ciclo 9 (viol = 5·10⁻⁸, passo 3.2·10⁻⁷ ≤ 10⁻⁶); nit = 10 acontece quando o erro do minimizador interno ao longo de g = 0 (onde φ é mal condicionada) faz o passo do ciclo 9 passar 10⁻⁶ — com `NelderMeadComp` é 1.3·10⁻⁶. Depende do minimizador interno e das suas opções, que o slide não mostra.
- Comparação: de (0,0), 6 ciclos, n_f = 844 (mediana 140 por ciclo); de (1,1), 6 ciclos, n_f = 864.
- Última linha: `confere com os slides: sim` (o nit da chamada do slide é informativo e não entra na verificação; o λ ≈ 1 entra).

**Arredondamentos.** No exemplo, g = 1 − x₁ − x₂ escreve-se `1 - (x(1) + x(2))`. Com tolx = 10⁻¹⁰, o Nelder–Mead interno é sensível aos arredondamentos: escrito `1 - x(1) - x(2)`, que é o mesmo g em aritmética exata, mudam os empates perto da convergência, e a comparação dá 859 (de (0,0)) e 857 (de (1,1)) em vez de 844 e 864; a chamada do slide com `NelderMeadComp` dá `info.nfev` = 1525 em vez de 1629. Os números dos slides são os da forma com parênteses.

**Contagens.** Cada chamada a φ avalia f uma vez: `info.nfev` = soma das chamadas a φ (via `out.nfev`/`funcCount`) + 1, a avaliação final f(x). As avaliações de g e h não se contam em n_f. O ponto inicial x_1 não é avaliado à parte (entra como vértice do simplex do primeiro ciclo). Os n_f da comparação (844, 864) são sem a avaliação final, como no slide: `info.history(k+1, 4)`. `info.history` tem a linha 1 = ponto inicial x_1 e a linha k + 1 = ciclo k (k = 1, …, nit): `[k μ_k n_f(ciclo) n_f(acum.) viol(x_{k+1}) x_{k+1} λ_1…λ_m λ_eq_1…λ_eq_p]` (na linha 1, μ e os multiplicadores são NaN); `info.mu` é o μ_k do último ciclo; `info.ngev = info.nhev = 0`.
Testado em GNU Octave 8.4; só usa funções comuns a MATLAB e Octave.
