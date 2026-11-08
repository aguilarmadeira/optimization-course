function [x, fx, info] = PenaltyExterior(f, g, h, x1, mu1, c, tolviol, tolx, kmax, interno, verbose)
%PENALTYEXTERIOR  Método da função de penalização exterior (EPFM).
%
%   [x, fx, info] = PenaltyExterior(f, g, h, x1, mu1, c, tolviol, tolx, kmax)
%   [x, fx, info] = PenaltyExterior(..., kmax, interno)
%   [x, fx, info] = PenaltyExterior(..., kmax, interno, verbose)
%
%   min f(x) s.a. h_i(x) = 0 (i = 1..p), g_j(x) <= 0 (j = 1..m): minimiza
%   phi(x,mu) = f(x) + mu [ sum_j (max{0, g_j(x)})^2 + sum_i h_i(x)^2 ], mu > 0,
%   para mu crescente (mu_{k+1} = c mu_k, c > 1), com arranque a quente: o
%   ciclo k minimiza phi(., mu_k) a partir de x_k e dá x_{k+1}.
%
%   Entradas
%     f        função objetivo (handle) de x
%     g        handle x -> valor ou vetor das desigualdades g_j(x) <= 0
%              (@(x) [] se não houver)
%     h        handle x -> valor ou vetor das igualdades h_i(x) = 0
%              (@(x) [] se não houver)
%     x1       ponto inicial x_1 (não precisa de ser admissível)
%     mu1      mu_1 > 0
%     c        fator de aumento de mu, mu_{k+1} = c mu_k, c > 1
%     tolviol  para no ciclo k se v(x_{k+1}) <= tolviol e
%     tolx       ||x_{k+1} - x_k|| / max(1, ||x_k||) <= tolx, com a violação
%              v(x) = max(max_j max{0, g_j(x)}, max_i |h_i(x)|)
%     kmax     número máximo de ciclos exteriores
%     interno  (opcional) minimizador sem restrições do cap. 3, handle
%              [xn, phin, out] = interno(phi, x), com out.nfev = chamadas a phi.
%              Por omissão, o do slide: fminsearch(phi, x, opt), com
%              opt = optimset('TolX', 1e-10, 'TolFun', 1e-10,
%              'MaxFunEvals', 2000, 'MaxIter', 2000) e out.nfev = funcCount.
%              Os exemplos passam @(phi, x) NelderMeadComp(phi, x, 1e-10, 1e-12, 2000)
%              (NelderMeadComp está em code/matlab/common/; ver uc_setup).
%     verbose  (opcional, false) se true, imprime a tabela dos ciclos
%
%   Saídas
%     x        x_{k+1} do último ciclo k
%     fx       f(x)
%     info     estrutura com
%       .nfev      TODAS as chamadas a f: chamadas a phi nas minimizações
%                  internas (cada uma avalia f uma vez) + a avaliação final
%       .lambda    2 mu max{0, g_j(x)} (estimativas dos lambda_j, KKT com g <= 0)
%       .lambda_eq 2 mu h_i(x) (o multiplicador lambda de 4.1, L = f + lambda h;
%                  = -beta de 4.2)
%       .mu        mu_k do último ciclo
%       .ngev, .nhev   0 (o minimizador interno por omissão só usa f)
%       .nit       ciclos exteriores k feitos
%       .history   linha 1 = ponto inicial x_1: [0 NaN 0 0 viol(x_1) x_1 NaN...];
%                  linha k + 1 = ciclo k (k = 1..nit):
%                  [k mu_k n_f(ciclo) n_f(acum.) viol(x_{k+1}) x_{k+1}
%                   lambda_1..lambda_m lambda_eq_1..lambda_eq_p]
%       .cols      nomes das colunas de .history
%       .flag      0 (critério de paragem) ou 1 (atingiu kmax)
%       .message   mensagem de paragem
%
%   Otimização — deck 4.3.1 (Método da função de penalização exterior).
%   Reproduz os exemplos dos slides: ver ex04_3_1_exterior_penalty.m
%   Implementação didática — algumas salvaguardas de software profissional
%   não estão incluídas (p. ex. não põe as restrições em escalas comparáveis
%   nem adapta c ou a tolerância interna ao longo dos ciclos).
%
%   J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).

if nargin < 10 || isempty(interno), interno = @interno_fminsearch; end
if nargin < 11, verbose = false; end

g = @(x) reshape(g(x), [], 1);            % valores de g e h em coluna
h = @(x) reshape(h(x), [], 1);
x = x1(:)';  n = numel(x);
m = numel(g(x));  p = numel(h(x));
hist = [0, NaN, 0, 0, max([max(g(x), 0); abs(h(x)); 0]), x, NaN(1, m + p)];
info.nfev = 0;
mu = mu1;  flag = 1;

% --- núcleo (o dos slides, com as contagens) -----------------------------
mx = @(z) max(z, 0);                      % max{0, g}
for k = 1:kmax
  phi = @(x) f(x) + mu*(sum(mx(g(x)).^2) + sum(h(x).^2));
  [xn, ~, out] = interno(phi, x);  xn = xn(:)';   % a partir de x_k
  info.nfev = info.nfev + out.nfev;
  v = max([mx(g(xn)); abs(h(xn)); 0]);
  hist(end + 1, :) = [k, mu, out.nfev, info.nfev, v, xn, 2*mu*mx(g(xn))', 2*mu*h(xn)'];
  if v <= tolviol && norm(xn - x)/max(1, norm(x)) <= tolx
    x = xn;  flag = 0;  break
  end
  x = xn;  mu = c*mu;                     % aumentar mu
end
% -------------------------------------------------------------------------

info.nit = size(hist, 1) - 1;
if info.nit > 0, mu = hist(end, 2); end   % mu_k do último ciclo
fx = f(x);  info.nfev = info.nfev + 1;    % avaliação final
info.lambda = 2*mu*mx(g(x));              % lambda_j = 2 mu max{0, g_j}
info.lambda_eq = 2*mu*h(x);               % 2 mu h_i: o lambda de 4.1 (L = f + lambda h)
info.mu = mu;
info.ngev = 0;
info.nhev = 0;
info.history = hist;
cols = {'k', 'mu', 'n_f(ciclo)', 'n_f(acum)', 'viol'};
for i = 1:n, cols{end + 1} = sprintf('x%d', i); end
for j = 1:m, cols{end + 1} = sprintf('lambda%d', j); end
for i = 1:p, cols{end + 1} = sprintf('lambda_eq%d', i); end
info.cols = cols;
info.flag = flag;
if flag == 0
  info.message = sprintf('viol <= tolviol e passo relativo <= tolx no ciclo %d (mu = %g)', ...
                         info.nit, mu);
else
  info.message = sprintf('atingiu kmax = %d ciclos (mu = %g)', kmax, mu);
end

if verbose
  fprintf('%3s %9s %10s %9s %10s', cols{1:5});  fprintf(' %10s', cols{6:end});  fprintf('\n');
  for i = 1:size(hist, 1)
    if isnan(hist(i, 2)), mus = sprintf('%9s', '-'); else, mus = sprintf('%9.1e', hist(i, 2)); end
    fprintf('%3d %s %10d %9d %10.2e', hist(i, 1), mus, hist(i, 3), hist(i, 4), hist(i, 5));
    for v = hist(i, 6:end)
      if isnan(v), fprintf(' %10s', '-'); else, fprintf(' %10.6f', v); end
    end
    fprintf('\n');
  end
end
end

% -------------------------------------------------------------------------
function [x, phix, out] = interno_fminsearch(phi, x0)
% minimizador interno por omissão (o do slide): fminsearch, out.nfev = funcCount
opt = optimset('TolX', 1e-10, 'TolFun', 1e-10, 'MaxFunEvals', 2000, 'MaxIter', 2000);
[x, phix, ~, o] = fminsearch(phi, x0, opt);
out.nfev = o.funcCount;
end
