% EX04_3_1_EXTERIOR_PENALTY  Reproduz os exemplos do deck 4.3.1 (penalização exterior).
%
%   Notação de 4.3 (a das aulas): g_j(x) <= 0, h_i(x) = 0,
%   phi(x,mu) = f(x) + mu [ sum_j (max{0, g_j(x)})^2 + sum_i h_i(x)^2 ]; x(mu) minimiza phi(., mu).
%
%   1. «Ideia»: min x^2 s.a. 1 - x <= 0; x(mu) = mu/(1+mu): 1/2, 0.909 (mu = 1, 10).
%   2. «O exemplo nas contas» e «As KKT reaparecem»: min x1^2 + x2^2 s.a.
%      1 - x1 - x2 <= 0, mu = 1, 10, 100, 1000: x(mu), g(x(mu)), ||x(mu) - x*|| = O(1/mu),
%      lambda(mu) = 2 mu max{0, g(x(mu))}.
%   3. Restrição inativa: min (x1-1)^2 + (x2-1)^2 s.a. x1^2 + x2^2 - 9 <= 0:
%      x(mu) = (1,1) e lambda(mu) = 0 para todo o mu.
%   4. «A escala das restrições importa»: g1 = x1 - 1, g2 = 100(x2 - 1), mu = 1, 10, 100.
%   5. «E com igualdades?»: min 2x1^2 + x2^2 s.a. x1 + x2 - 1 = 0: x(mu), h(x(mu)),
%      lambda(mu) = 2 mu h(x(mu)) (o multiplicador lambda de 4.1, L = f + lambda h: lambda* = -4/3).
%   6. A chamada do slide «No computador» (tolviol = tolx = 1e-6, kmax = 12):
%      com o fminsearch (o do slide; informativo) e com NelderMeadComp.
%   7. A comparação do deck 4.3.2 (lado exterior): de (0,0), 6 ciclos, n_f = 844;
%      de (1,1), 6 ciclos, n_f = 864 (até ||x_{k+1} - x*|| <= 1e-4, sem a avaliação final).
%
%   Minimizador interno dos exemplos: o Nelder–Mead da UC na versão do script
%   da comparação (NelderMeadComp, tolx = 1e-10, tolf = 1e-12, kmax = 2000;
%   ver help NelderMeadComp e o README). Com ele, os números são iguais aos do
%   exemplo Python. As tabelas 2-5 são uma única corrida com arranque a quente
%   (mu_1 = 1, c = 10), lida em info.history (linha k + 1: mu_k e x_{k+1} = x(mu_k)).
%   Os slides usam vírgula decimal; aqui usa-se o ponto.
%
%   Otimização — deck 4.3.1.  J. F. A. Madeira — Licença MIT.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); uc_setup;   % caminhos do código da UC

% v confere com o valor s do slide, mostrado com d casas decimais?
confere = @(v, s, d) all(abs(v(:) - s(:)) <= 0.5*10.^(-d(:))*(1 + 1e-6));
simnao = {'não', 'sim'};
ok = true;
NM = @(phi, x) NelderMeadComp(phi, x, 1e-10, 1e-12, 2000);    % interno dos exemplos
sem = @(x) [];                                                 % sem restrições deste tipo

fprintf('Otimização — deck 4.3.1: penalização exterior\n');

% ------------------------------------------------------------ 1. Ideia (1D)
[~, ~, info] = PenaltyExterior(@(x) x^2, @(x) 1 - x, sem, 0, 1, 10, 0, 0, 2, NM);
xm = info.history(2:end, 6);
fprintf('\n1. min x^2 s.a. 1 - x <= 0: x(mu) = mu/(1+mu) (mu = 0: x(mu) = 0, o mínimo livre)\n');
for i = 1:2
  mui = info.history(i + 1, 2);
  fprintf('   mu = %4g: x(mu) = %.4f  (exato %.4f)\n', mui, xm(i), mui/(1 + mui));
end
c = confere(xm, [0.5; 0.909], 3);
fprintf('  x(mu) = 1/2, 0.909: %s\n', simnao{c + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 2. O exemplo nas contas
f = @(x) x(1)^2 + x(2)^2;
g = @(x) 1 - (x(1) + x(2));     % 1 - x1 - x2 <= 0 (com os parênteses: ver «Arredondamentos» no README)
xs = [0.5 0.5];
[~, ~, info] = PenaltyExterior(f, g, sem, [0 0], 1, 10, 0, 0, 4, NM);
H = info.history(2:end, :);
muv = H(:, 2);  X = H(:, 6:7);  lam = H(:, 8);
gv = 1 - sum(X, 2);  err = sqrt(sum((X - repmat(xs, 4, 1)).^2, 2));
fprintf('\n2. min x1^2 + x2^2 s.a. 1 - x1 - x2 <= 0, de (0,0), mu_1 = 1, c = 10 (x* = (1/2,1/2), lambda* = 1)\n');
fprintf('  %6s %18s %10s %14s %16s %11s %6s\n', 'mu', 'x(mu)', 'g(x(mu))', '||x(mu)-x*||', ...
        'mu*||x(mu)-x*||', 'lambda(mu)', 'n_f');
for i = 1:4
  fprintf('  %6g  (%.4f; %.4f) %10.4f %14.5f %16.4f %11.4f %6d\n', ...
          muv(i), X(i, 1), X(i, 2), gv(i), err(i), muv(i)*err(i), lam(i), H(i, 3));
end
fprintf('  erro O(1/mu): mu*||x(mu) - x*|| -> 1/(2 sqrt 2) = %.4f;  lambda(mu) = 2mu/(1+2mu) -> 1\n', 1/(2*sqrt(2)));
c = [confere(X, repmat([0.333; 0.476; 0.4975; 0.4998], 1, 2), repmat([3; 3; 4; 4], 1, 2)), ...
     confere(gv, [0.333; 0.0476; 0.0050; 0.0005], [3; 4; 4; 4]), ...
     confere(err, [0.236; 0.0337; 0.0035; 0.00035], [3; 4; 4; 5]), ...
     confere(lam, [0.667; 0.952; 0.995; 0.9995], [3; 3; 3; 4])];
fprintf('  x(mu): %s | g(x(mu)): %s | ||x(mu) - x*||: %s | lambda(mu): %s\n', simnao{c + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 3. Restrição inativa
[~, ~, info] = PenaltyExterior(@(x) (x(1) - 1)^2 + (x(2) - 1)^2, @(x) x(1)^2 + x(2)^2 - 9, ...
                               sem, [0 0], 1, 10, 0, 0, 4, NM);
H = info.history(2:end, :);
fprintf('\n3. Restrição inativa: min (x1-1)^2 + (x2-1)^2 s.a. x1^2 + x2^2 - 9 <= 0\n');
for i = 1:size(H, 1)
  fprintf('   mu = %4g: x(mu) = (%.4f; %.4f), g = %.4f, lambda(mu) = %.4f\n', ...
          H(i, 2), H(i, 6), H(i, 7), H(i, 6)^2 + H(i, 7)^2 - 9, H(i, 8));
end
fprintf('   (%s: x não mudou e a violação é 0)\n', info.message);
c = [confere(H(:, 6:7), ones(size(H, 1), 2), 4), confere(H(:, 8), zeros(size(H, 1), 1), 4)];
fprintf('  x(mu) = (1,1): %s | lambda(mu) = 0: %s\n', simnao{c + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 4. Escala das restrições
fe = @(x) (x(1) - 2)^2 + (x(2) - 2)^2;
[~, ~, info] = PenaltyExterior(fe, @(x) [x(1) - 1; 100*(x(2) - 1)], sem, [0 0], 1, 10, 0, 0, 3, NM);
H = info.history(2:end, :);
kap = (2 + 2e4*H(:, 2)) ./ (2 + 2*H(:, 2));    % Hessiana de phi em x(mu): diag(2+2mu, 2+2e4 mu)
fprintf('\n4. Escala: min (x1-2)^2 + (x2-2)^2 s.a. x1 - 1 <= 0 e 100(x2 - 1) <= 0 (x* = (1,1))\n');
fprintf('  %6s %10s %12s %10s\n', 'mu', 'x1(mu)', 'x2(mu)', 'kappa');
for i = 1:3
  fprintf('  %6g %10.4f %12.7f %10.0f\n', H(i, 2), H(i, 6), H(i, 7), kap(i));
end
x2 = PenaltyExterior(fe, @(x) [x(1) - 1; x(2) - 1], sem, [0 0], 1, 10, 0, 0, 1, NM);
fprintf('  com g2 = x2 - 1 e mu = 1: x(mu) = (%.4f; %.4f) = ((2+mu)/(1+mu), (2+mu)/(1+mu)), kappa = 1\n', x2);
c = [confere(H(:, 6), [1.50; 1.091; 1.0099], [2; 3; 4]), ...
     confere(H(:, 7), [1.0001; 1.00001; 1.000001], [4; 5; 6]), ...
     confere(kap, [5000; 9091; 9901], 0), confere(x2, [1.5 1.5], 4)];
fprintf('  x1(mu): %s | x2(mu): %s | kappa: %s | com g2: %s\n', simnao{c + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 5. Igualdades
[~, ~, info] = PenaltyExterior(@(x) 2*x(1)^2 + x(2)^2, sem, @(x) x(1) + x(2) - 1, ...
                               [0 0], 1, 10, 0, 0, 4, NM);
H = info.history(2:end, :);
X = H(:, 6:7);  hv = sum(X, 2) - 1;  lam_eq = H(:, 8);
fprintf('\n5. Igualdade: min 2x1^2 + x2^2 s.a. x1 + x2 - 1 = 0 (x* = (1/3, 2/3), lambda* = -4/3, L = f + lambda h)\n');
for i = 1:4
  fprintf('   mu = %4g: x(mu) = (%.4f; %.4f), h = %.4f, lambda(mu) = 2 mu h = %.3f\n', ...
          H(i, 2), X(i, 1), X(i, 2), hv(i), lam_eq(i));
end
c = [confere(X, [0.2000 0.4000; 0.3125 0.6250; 0.3311 0.6623; 0.3331 0.6662], 4), ...
     confere(hv, [-0.4000; -0.0625; -0.0066; -0.0007], 4), ...
     confere(lam_eq, [-0.800; -1.250; -1.325; -1.332], 3)];
fprintf('  x(mu): %s | h(x(mu)): %s | lambda(mu): %s\n', simnao{c + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 6. Chamada do slide
fprintf('\n6. Chamada do slide: PenaltyExterior(f, g, h, [0 0], 0.1, 10, 1e-6, 1e-6, 12)\n');
fprintf('   (a) interno por omissão, o do slide: fminsearch (TolX = TolFun = 1e-10) — informativo\n');
h = @(x) [];
[x, fx, info] = PenaltyExterior(f, g, h, [0 0], 0.1, 10, 1e-6, 1e-6, 12, [], true);
nfc = info.history(2:end, 3);
fprintf('   nit = %d (mu = %g), lambda = %.4f, n_f por ciclo %d-%d, nfev = %d (inclui f(x) final)\n', ...
        info.nit, info.mu, info.lambda(1), min(nfc), max(nfc), info.nfev);
fprintf('   %s\n', info.message);
fprintf('   slide (fminsearch do MATLAB): nit = 10 (mu = 1e8); lambda ~ 1; nfev ~ 130-210 por ciclo\n');
fprintf('   (o fminsearch do Octave não é o do MATLAB e o slide não mostra as opções. Com x(mu) exatos\n');
fprintf('    o critério vale no ciclo 9: viol = 5e-8 e passo = %.1e <= 1e-6; nit = 10 acontece quando\n', ...
        norm([1 1]*(1e7/(1 + 2e7) - 1e6/(1 + 2e6))));
fprintf('    o erro do minimizador interno ao longo de g = 0 (phi mal condicionada) passa 1e-6, como em (b))\n');
fprintf('   (b) com NelderMeadComp (os mesmos números que o exemplo Python):\n');
[x, fx, info] = PenaltyExterior(f, g, h, [0 0], 0.1, 10, 1e-6, 1e-6, 12, NM, true);
nfc = info.history(2:end, 3);
fprintf('   nit = %d (mu = %g), lambda = %.4f, n_f por ciclo %d-%d, nfev = %d (inclui f(x) final)\n', ...
        info.nit, info.mu, info.lambda(1), min(nfc), max(nfc), info.nfev);
fprintf('   %s\n', info.message);
H = info.history;
fprintf('   nota: com x(mu) exatos o critério valeria no ciclo 9 (viol = 5e-8, passo = %.1e); aqui o passo\n', ...
        sqrt(2)*(1e7/(1 + 2e7) - 1e6/(1 + 2e6)));
fprintf('         no ciclo 9 é %.1e > 1e-6 (erro do interno ao longo de g = 0, phi mal condicionada)\n', ...
        norm(H(10, 6:7) - H(9, 6:7))/max(1, norm(H(9, 6:7))));
c = abs(info.lambda(1) - 1) <= 0.01;
fprintf('  lambda ~ 1 (a menos de 1 %%): %s | nit = 10: %s (informativo: depende do minimizador interno)\n', ...
        simnao{c + 1}, simnao{(info.nit == 10) + 1});
ok = ok && all(c);

% ------------------------------------------------------------ 7. Comparação (deck 4.3.2)
fprintf('\n7. Comparação exterior vs. interior (deck 4.3.2), lado exterior: mu_1 = 0.1, c = 10,\n');
fprintf('   tolerâncias internas 1e-10; para no 1.º ciclo k com ||x_{k+1} - x*|| <= 1e-4 (lido em history)\n');
x1s = [0 0; 1 1];
res = zeros(2, 3);
for s = 1:2
  [~, ~, info] = PenaltyExterior(f, g, h, x1s(s, :), 0.1, 10, 0, 0, 12, NM);
  H = info.history;
  e = sqrt(sum((H(2:end, 6:7) - repmat(xs, size(H, 1) - 1, 1)).^2, 2));
  k = find(e <= 1e-4, 1);
  res(s, :) = [k, H(k + 1, 4), floor(median(H(2:k + 1, 3)))];
  fprintf('   de x_1 = (%g,%g):\n', x1s(s, :));
  for i = 2:k + 1
    fprintf('     k = %d  mu = %8.1e  x_{k+1} = (%.5f, %.5f)  ||x_{k+1} - x*|| = %.1e  n_f = %3d  acum. = %d\n', ...
            H(i, 1), H(i, 2), H(i, 6), H(i, 7), e(i - 1), H(i, 3), H(i, 4));
  end
  fprintf('     -> %d ciclos, n_f = %d, mediana por ciclo = %d\n', res(s, :));
end
c = [isequal(res(1, 1:2), [6 844]), res(1, 3) == 140, isequal(res(2, 1:2), [6 864])];
fprintf('  (0,0): 6 ciclos, n_f = 844: %s | mediana 140 (~140 por ciclo): %s | (1,1): 6 ciclos, n_f = 864: %s\n', ...
        simnao{c + 1});
ok = ok && all(c);

% informativo: o mesmo com o NelderMead do deck 3.2.3 (contração exterior aceite com <=)
NM3 = @(phi, x) NelderMead(phi, x, 1e-10, 1e-12, 2000);
v = zeros(2, 2);
for s = 1:2
  [~, ~, info] = PenaltyExterior(f, g, h, x1s(s, :), 0.1, 10, 0, 0, 12, NM3);
  H = info.history;
  e = sqrt(sum((H(2:end, 6:7) - repmat(xs, size(H, 1) - 1, 1)).^2, 2));
  k = find(e <= 1e-4, 1);  v(s, :) = [k, H(k + 1, 4)];
end
fprintf('   informativo — com NelderMead do deck 3.2.3 (aceita a contração exterior com <=):\n');
fprintf('   (0,0): %d ciclos, n_f = %d;  (1,1): %d ciclos, n_f = %d\n', v(1, :), v(2, :));

fprintf('\nconfere com os slides: %s\n', simnao{ok + 1});
