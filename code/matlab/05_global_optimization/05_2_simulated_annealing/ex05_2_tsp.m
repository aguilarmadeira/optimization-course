% EX05_2_TSP  Simulated annealing com permutações: o problema do caixeiro-viajante (TSP).
%
%   Complemento do deck 5.2, sem slide próprio. Retoma a aplicação «Logística
%   — rotas de entrega» do deck 1.2, com um só veículo: sair do depósito,
%   visitar 12 clientes uma vez cada e voltar, pelo caminho mais curto. A
%   decisão é uma ordem, e há 12!/2 = 239 500 800 voltas diferentes.
%
%   1. Referências: o ótimo exato (programação dinâmica), a heurística do
%      vizinho mais próximo e a mesma volta melhorada por 2-opt. São os
%      mesmos valores do exemplo em Python.
%   2. Simulated annealing com duas vizinhanças, 30 corridas de voltas
%      aleatórias (rng(s), s = 1..30): trocar duas posições ou inverter um
%      troço. O gerador não é o do Python, por isso as taxas são parecidas,
%      mas não iguais.
%
%   A última linha confirma que nenhuma volta é mais curta do que o ótimo
%   exato e que o simulated annealing o encontra em mais de metade das
%   corridas, com as duas vizinhanças. O exemplo Python tem ainda um caso
%   com 60 clientes.
%
%   Não usa toolboxes. No MATLAB demora segundos; no GNU Octave, mais.
%
%   Otimização — deck 5.2.  J. F. A. Madeira — Licença MIT.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); uc_setup;   % caminhos do código da UC

% Depósito (primeiro ponto) e 12 clientes, em km. Dados fictícios.
XY = [50 50; 12 80; 25 15; 88 30; 70 90; 35 62; 60 20; 95 70; 8 40; 45 88; 78 55; 40 35; 20 58];
m = size(XY, 1);
D = sqrt((XY(:,1) - XY(:,1)').^2 + (XY(:,2) - XY(:,2)').^2);
comp = @(v) sum(D(v + m*(v([2:end 1]) - 1)));            % comprimento da volta fechada

fprintf('1. Depósito e 12 clientes\n');
[vo, fo] = HeldKarp(D);
vn = 1;  livres = 2:m;                                   % vizinho mais próximo
while ~isempty(livres)
    [~, k] = min(D(vn(end), livres));
    vn(end + 1) = livres(k);  livres(k) = []; %#ok<SAGROW>
end
fn = comp(vn);  f2 = comp(DoisOpt(vn, D));
fprintf('   ótimo exato          %8.3f km   volta %s\n', fo, sprintf('%d ', vo));
fprintf('   vizinho mais próximo %8.3f km   (+%.1f %%)\n', fn, 100*(fn/fo - 1));
fprintf('   idem, com 2-opt      %8.3f km   (+%.1f %%)\n', f2, 100*(f2/fo - 1));

fprintf('\n2. Simulated annealing: T0 = 50, alpha = 0.9, n = 20, Ts = 3, 30 corridas\n');
fprintf('   vizinhança   chega ao ótimo   mediana      pior     n_f mediano\n');
tipos = {'troca', 'inverte'};  sucesso = zeros(1, 2);  menor = f2;
for k = 1:2
    fs = zeros(1, 30);  nf = zeros(1, 30);
    for s = 1:30
        rng(s);
        [~, fs(s), info] = SAPermutations(comp, randperm(m), 50, 0.9, 20, 3, tipos{k});
        nf(s) = info.nfev;
    end
    sucesso(k) = mean(fs < fo + 1e-6);  menor = min([menor, fs]);
    fprintf('   %-10s   %10.0f %%   %8.3f  %8.3f   %10.0f\n', ...
            tipos{k}, 100*sucesso(k), median(fs), max(fs), median(nf));
end

ok = menor > fo - 1e-6 && all(sucesso > 0.5);
simnao = {'não', 'sim'};
fprintf('\nconfere com o ótimo exato: %s\n', simnao{ok + 1});
