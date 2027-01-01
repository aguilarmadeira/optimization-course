function [pbest, fbest, info] = SAPermutations(f, p0, T0, alpha, n, Ts, tipo, nfmax)
%SAPERMUTATIONS  Simulated annealing para permutações: min f(p), p uma ordem de 1, 2, ..., m.
%
%   [pbest, fbest, info] = SAPermutations(f, p0, T0, alpha, n, Ts)
%   [pbest, fbest, info] = SAPermutations(f, p0, T0, alpha, n, Ts, tipo, nfmax)
%
%   É o algoritmo das aulas (ver SimulatedAnnealing.m), com os mesmos passos
%   e a mesma regra de aceitação. Só muda o passo 2, a vizinhança:
%     'troca'    trocar duas posições:            (1,2,3,4,5) -> (1,4,3,2,5)
%     'inverte'  inverter um troço da permutação: (1,2,3,4,5) -> (1,4,3,2,5)
%                (numa volta, muda só duas ligações: é o movimento 2-opt)
%
%   Entradas
%     f        função (handle) de uma permutação (vetor linha)
%     p0       permutação inicial
%     T0, alpha, n, Ts   como em SimulatedAnnealing (n aceites por temperatura)
%     tipo     (opcional, 'inverte') vizinhança
%     nfmax    (opcional, 100000) limite de avaliações de f
%
%   Saídas
%     pbest, fbest   melhor permutação visitada e o seu valor
%     info     estrutura com .p e .fp (ponto final), .nfev, .nacc, .T e
%              .flag (0: T < Ts; 1: atingiu nfmax)
%
%   Usa rand: para repetir uma corrida, fixar a semente antes com rng(s).
%
%   Otimização — deck 5.2 (Simulated annealing), «Permutações».
%   Exemplo: ver ex05_2_tsp.m (problema do caixeiro-viajante).
%
%   J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).

if nargin < 7 || isempty(tipo), tipo = 'inverte'; end
if nargin < 8 || isempty(nfmax), nfmax = 100000; end
if ~any(strcmp(tipo, {'troca', 'inverte'})), error('vizinhança desconhecida: %s', tipo); end
m = numel(p0);
p = p0;  fp = f(p);  nfev = 1;                           % passo 1
pbest = p;  fbest = fp;  T = T0;  t = 0;  flag = 1;
while nfev < nfmax
    i = ceil(m*rand);  j = mod(i - 1 + ceil((m - 1)*rand), m) + 1;   % j ~= i
    a = min(i, j);  b = max(i, j);  q = p;               % passo 2: vizinho
    if strcmp(tipo, 'troca')
        q([a b]) = p([b a]);
    else
        q(a:b) = p(b:-1:a);
    end
    fq = f(q);  df = fq - fp;  nfev = nfev + 1;
    if df < 0 || rand < exp(-df/T)                       % passo 3: Metropolis
        p = q;  fp = fq;  t = t + 1;
        if fp < fbest, pbest = p; fbest = fp; end
        if T < Ts, flag = 0; break, end                  % passo 4
        if mod(t, n) == 0, T = alpha*T; end
    end
end
info = struct('p', p, 'fp', fp, 'nfev', nfev, 'nacc', t, 'T', T, 'flag', flag);
end
