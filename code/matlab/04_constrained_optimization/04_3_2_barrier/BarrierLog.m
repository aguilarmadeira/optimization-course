function [x, fx, info] = BarrierLog(f, g, x1, mu1, alpha, tol, tolx, kmax, interno, verbose)
%BARRIERLOG  Método da barreira logarítmica (penalização interior, IPFM).
%
%   [x, fx, info] = BarrierLog(f, g, x1, mu1, alpha, tol, tolx, kmax)
%   [x, fx, info] = BarrierLog(..., kmax, interno)
%   [x, fx, info] = BarrierLog(..., kmax, interno, verbose)
%
%   min f(x) s.a. g_j(x) <= 0 (j = 1..m), a partir de x1 com todos os
%   g_j(x1) < 0: minimiza phi(x,mu) = f(x) - mu sum_j ln(-g_j(x)) (Pbar; só
%   definida se todos os g_j < 0, Inf se algum g_j >= 0) para mu decrescente
%   (mu_{k+1} = alpha mu_k, 0 < alpha < 1), com arranque a quente: o ciclo k
%   minimiza phi(., mu_k) a partir de x_k e dá x_{k+1}.
%
%   Entradas
%     f        função objetivo (handle) de x
%     g        handle x -> valor ou vetor das desigualdades g_j(x) <= 0
%     x1       ponto inicial x_1 ESTRITAMENTE admissível (g_j(x1) < 0)
%     mu1      mu_1 > 0
%     alpha    fator de redução de mu, mu_{k+1} = alpha mu_k, 0 < alpha < 1
%     tol      para no ciclo k se m*mu_k <= tol (m*mu = sum(lambda.*(-g)),
%              complementaridade perturbada; m = número de desigualdades) e
%     tolx       ||x_{k+1} - x_k|| / max(1, ||x_k||) <= tolx
%     kmax     número máximo de ciclos exteriores
%     interno  (opcional) minimizador sem restrições do cap. 3, handle
%              [xn, phin, out] = interno(phi, x), com out.nfev = chamadas a phi;
%              tem de aceitar phi = Inf. Por omissão, o do slide:
%              fminsearch(phi, x, opt), com opt = optimset('TolX', 1e-10,
%              'TolFun', 1e-10, 'MaxFunEvals', 2000, 'MaxIter', 2000) e
%              out.nfev = funcCount. Os exemplos passam
%              @(phi, x) NelderMeadComp(phi, x, 1e-10, 1e-12, 2000)
%              (NelderMeadComp está em code/matlab/common/; ver uc_setup).
%     verbose  (opcional, false) se true, imprime a tabela dos ciclos
%
%   Saídas
%     x        x_{k+1} do último ciclo k (estritamente admissível)
%     fx       f(x)
%     info     estrutura com
%       .nfev      chamadas a phi nos ciclos + 1 (f(x) final), como no slide:
%                  majorante de n_f
%       .nPev      chamadas a phi nos ciclos (sem a avaliação final)
%       .nfora     chamadas a phi com x fora de X (avaliam g, mas não f)
%       .nfev_efetivo  avaliações de f de facto: nPev - nfora + 1
%       .lambda    -mu./g_j(x) (estimativas dos lambda_j > 0; lambda_j (-g_j) = mu)
%       .mu        mu_k do último ciclo
%       .ngev, .nhev   0 (o minimizador interno por omissão só usa phi)
%       .nit       ciclos exteriores k feitos
%       .history   linha 1 = ponto inicial x_1: [0 NaN 0 0 0 x_1 NaN...];
%                  linha k + 1 = ciclo k (k = 1..nit):
%                  [k mu_k phi(ciclo) fora(ciclo) phi(acum.) x_{k+1} lambda_1..lambda_m]
%       .cols      nomes das colunas de .history
%       .flag      0 (critério de paragem) ou 1 (atingiu kmax)
%       .message   mensagem de paragem
%
%   Otimização — deck 4.3.2 (Método da função de penalização interior).
%   Reproduz os exemplos dos slides: ver ex04_3_2_barrier.m
%   Implementação didática — algumas salvaguardas de software profissional
%   não estão incluídas (p. ex. não tem Fase I: exige um ponto estritamente
%   admissível; não trata igualdades).
%
%   J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).

if nargin < 9 || isempty(interno), interno = @interno_fminsearch; end
if nargin < 10, verbose = false; end

x = x1(:)';  n = numel(x);
g1 = g(x);  m = numel(g1);
if any(g1 >= 0)
  error('BarrierLog: x1 tem de ser estritamente admissível (g_j(x1) < 0).');
end
hist = [0, NaN, 0, 0, 0, x, NaN(1, m)];
Pbar('reset');                              % contador das chamadas fora de X
info.nPev = 0;
mu = mu1;  flag = 1;

% --- núcleo (o dos slides, com as contagens) -----------------------------
for k = 1:kmax
  phi = @(x) Pbar(f, g, x, mu);             % Inf fora de X
  fora0 = Pbar('fora');
  [xn, ~, out] = interno(phi, x);  xn = xn(:)';   % a partir de x_k
  info.nPev = info.nPev + out.nfev;
  lambda = -mu ./ g(xn);                    % lambda_j = -mu/g_j > 0
  hist(end + 1, :) = [k, mu, out.nfev, Pbar('fora') - fora0, info.nPev, xn, lambda(:)'];
  if m*mu <= tol && norm(xn - x)/max(1, norm(x)) <= tolx   % m*mu = sum(lambda.*(-g))
    x = xn;  flag = 0;  break
  end
  x = xn;  mu = alpha*mu;                   % reduzir mu
end
% -------------------------------------------------------------------------

info.nit = size(hist, 1) - 1;
if info.nit > 0, mu = hist(end, 2); end     % mu_k do último ciclo
fx = f(x);                                  % avaliação final
info.nfev = info.nPev + 1;                  % como no slide: chamadas a phi + 1
info.nfora = Pbar('fora');
info.nfev_efetivo = info.nPev - info.nfora + 1;
gx = g(x);
info.lambda = -mu ./ gx(:);
info.mu = mu;
info.ngev = 0;
info.nhev = 0;
info.history = hist;
cols = {'k', 'mu', 'phi(ciclo)', 'fora(ciclo)', 'phi(acum)'};
for i = 1:n, cols{end + 1} = sprintf('x%d', i); end
for j = 1:m, cols{end + 1} = sprintf('lambda%d', j); end
info.cols = cols;
info.flag = flag;
if flag == 0
  info.message = sprintf('m*mu <= tol e passo relativo <= tolx no ciclo %d (mu = %g)', ...
                         info.nit, mu);
else
  info.message = sprintf('atingiu kmax = %d ciclos (mu = %g)', kmax, mu);
end

if verbose
  fprintf('%3s %9s %10s %11s %9s', cols{1:5});  fprintf(' %10s', cols{6:end});  fprintf('\n');
  for i = 1:size(hist, 1)
    if isnan(hist(i, 2)), mus = sprintf('%9s', '-'); else, mus = sprintf('%9.1e', hist(i, 2)); end
    fprintf('%3d %s %10d %11d %9d', hist(i, 1), mus, hist(i, 3), hist(i, 4), hist(i, 5));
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
