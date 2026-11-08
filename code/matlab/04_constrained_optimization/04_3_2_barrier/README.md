# 4.3.2 — Barreira logarítmica (MATLAB)

Estado: **disponível**.

> **Notação das aulas.** Em 4.3, como nos apontamentos das aulas, as restrições escrevem-se g_j(x) ≤ 0 e h_i(x) = 0 e a função penalizada é φ(x, μ); em 4.2 escreve-se g_j ≥ 0. Os valores dos multiplicadores λ_j são os mesmos. No código, `info.lambda` (`lam` em Python) são as estimativas dos λ_j; nas igualdades (só na penalização exterior, 4.3.1), `info.lambda_eq` (`lam_eq`) = 2μh_i é o multiplicador λ de 4.1 (𝓛 = f + λh), = −β de 4.2.

- Funções: `BarrierLog.m` — `[x, fx, info] = BarrierLog(f, g, x1, mu1, alpha, tol, tolx, kmax, interno, verbose)`, com a assinatura e o núcleo do slide «No computador» (φ = `Pbar(f, g, x, mu)`; o ciclo k minimiza φ(·, μ_k) a partir de x_k e dá x_{k+1}; λ = −μ./g; para se m·μ_k ≤ `tol` (m = número de desigualdades) e ‖x_{k+1} − x_k‖/max(1, ‖x_k‖) ≤ `tolx`, senão faz μ_{k+1} = αμ_k); `Pbar.m` — `v = Pbar(f, g, x, mu)`: `Inf` se algum g_j ≥ 0 (sem avaliar f), senão f − μ Σ ln(−g_j). Devolve `info.nfev`, `info.mu`, `info.lambda`.
- Minimizador interno: argumento opcional `interno`, um handle `[xn, phin, out] = interno(phi, x)` com `out.nfev` = chamadas a φ; tem de aceitar φ = `Inf`. Por omissão, o do slide: `fminsearch(phi, x, opt)` com `opt = optimset('TolX', 1e-10, 'TolFun', 1e-10, 'MaxFunEvals', 2000, 'MaxIter', 2000)`.
- `NelderMeadComp.m` (em `code/matlab/common/`, o mesmo de 4.3.1; posto no caminho por `uc_setup`) — o Nelder–Mead da UC na versão do script da comparação (ver o README de `04_3_1_exterior_penalty` para as duas diferenças em relação ao `NelderMead` do deck 3.2.3). É o interno dos exemplos.
- Exemplo: `ex04_3_2_barrier.m`, que reproduz os números do deck 4.3.2, incluindo a comparação exterior vs. interior (usa `PenaltyExterior` da pasta `04_3_1_exterior_penalty/`, posta no caminho por `uc_setup`).
- Apontamentos: `notes/pt/` (deck 4.3.2).

## Como correr

Na pasta desta secção, em MATLAB ou GNU Octave:

```matlab
ex04_3_2_barrier
```

(em Octave, na linha de comandos: `octave --no-gui --quiet --eval "ex04_3_2_barrier"`). A ajuda: `help BarrierLog`, `help Pbar`.

## O que o exemplo imprime

1. 1D (min x² s.a. 1 − x ≤ 0, de x = 2): x(μ) = 1.366, 1.048, 1.005 para μ = 1, 0.1, 0.01.
2. 2D (min x₁² + x₂² s.a. 1 − x₁ − x₂ ≤ 0, de (1,1)), μ = 1, 0.1, 0.01, 0.001 com arranque a quente: x(μ), g(x(μ)) = −0.618, −0.0916, −0.0099, −0.0010 (< 0: x(μ) fica dentro de X), ‖x(μ) − x*‖, ‖x(μ) − x*‖/μ → 1/√2 (erro O(μ)), λ(μ) = −μ/g → 1, e as chamadas a φ e fora de X por ciclo.
3. Barreira inversa φ = f − μ/g com μ = 0.01: x(μ) = (0.548; 0.548), contra (0.505; 0.505) da log.
4. Restrição inativa (x₁² + x₂² − 9 ≤ 0): x(μ) = (0.882; 0.882) e (0.986; 0.986) para μ = 1, 0.1; λ(μ) = −μ/g → 0.
5. A chamada do slide, (a) com o `fminsearch` (informativo) e (b) com `NelderMeadComp`.
6. A comparação do slide «Exterior vs. interior» e a tabela ciclos / mediana por ciclo / total.

## Saída esperada (resumo)

- Tabelas 1–4 iguais às dos slides (na notação de 4.3: g(x(μ)) < 0 em 2).
- Chamada do slide com `NelderMeadComp`: nit = 10 (μ = 10⁻⁹), λ = 1.0075, 144–236 chamadas a φ por ciclo, `info.nfev` = 1676 (287 fora de X; n_f efetivo 1389).
- Chamada do slide com o `fminsearch` do **Octave 8.4**: nit = 10 (μ = 10⁻⁹), λ = 0.9825, 147–176 chamadas a φ por ciclo (174 fora de X). O slide indica nit = 10 (μ = 10⁻⁹), λ ≈ 1, 140–190 por ciclo. O nit = 10 não depende do minimizador: o μ do ciclo 9 é 0.1⁸ calculado por multiplicações sucessivas, 1.0000000000000005·10⁻⁸ > `tol` = 10⁻⁸, pelo que m·μ ≤ `tol` só pode valer a partir do ciclo 10. O λ final depende do interno (em μ = 10⁻⁹, g(x) ≈ −10⁻⁹ e um erro de 10⁻¹¹ em x muda λ em 1–2 %).
- Comparação (mesmo `NelderMeadComp`, tolerâncias 10⁻¹⁰): barreira de (1,1) em 5 ciclos, 743 chamadas a φ, 26 fora de X, n_f = 717; exterior de (0,0) em 6 ciclos, n_f = 844, e de (1,1), n_f = 864; medianas por ciclo 140 e 146. Com o `NelderMead` do deck 3.2.3 (contração exterior aceite com ≤): 739 chamadas a φ, 26 fora, n_f = 713 (informativo).
- Última linha: `confere com os slides: sim` (o nit da chamada do slide é informativo; o λ ≈ 1, a menos de 1 %, entra na verificação com `NelderMeadComp`).

**Arredondamentos.** No exemplo, g = 1 − x₁ − x₂ escreve-se `1 - (x(1) + x(2))`. Com tolx = 10⁻¹⁰, o Nelder–Mead interno é sensível aos arredondamentos: escrito `1 - x(1) - x(2)`, que é o mesmo g em aritmética exata, a comparação dá 729 chamadas a φ e n_f = 703 em vez de 743 e 717, e na chamada do slide com `NelderMeadComp` λ = 0.9895. Os números dos slides são os da forma com parênteses.

**Contagens.** Como no slide, `info.nfev` = chamadas a φ + 1 (a avaliação final f(x)): é um **majorante** de n_f, porque as chamadas com x fora de X avaliam g mas não f. `Pbar` conta essas chamadas numa variável persistente (`Pbar('reset')`, `Pbar('fora')`), e `BarrierLog` devolve também `info.nPev` (chamadas a φ, sem a final), `info.nfora` (fora de X) e `info.nfev_efetivo` = nPev − nfora + 1. Os números da comparação (743, 717) são sem a avaliação final, como no slide. O ponto inicial x_1 não é avaliado à parte (entra como vértice do simplex do primeiro ciclo). `info.history` tem a linha 1 = ponto inicial x_1 e a linha k + 1 = ciclo k (k = 1, …, nit): `[k μ_k φ(ciclo) fora(ciclo) φ(acum.) x_{k+1} λ_1…λ_m]` (na linha 1, μ e λ são NaN); `info.mu` é o μ_k do último ciclo; `info.ngev = info.nhev = 0`.
Testado em GNU Octave 8.4; só usa funções comuns a MATLAB e Octave.
