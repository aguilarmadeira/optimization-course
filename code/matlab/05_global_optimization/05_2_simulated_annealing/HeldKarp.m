function [volta, fbest] = HeldKarp(D)
%HELDKARP  Ótimo exato do caixeiro-viajante por programação dinâmica (poucos pontos).
%
%   [volta, fbest] = HeldKarp(D), com D a matriz das distâncias entre os pontos.
%   C(S, j): menor caminho que sai do ponto 1, visita o conjunto S e acaba em j.
%   Custa da ordem de m^2 * 2^m operações: m = 13 demora segundos, m = 30 é
%   impossível.
%
%   Otimização — deck 5.2. Exemplo: ver ex05_2_tsp.m.
%   J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).

m = size(D, 1) - 1;                 % pontos 2..m+1; o bit j representa o ponto j+1
E = D(2:end, 2:end);
C = Inf(2^m, m);  ant = zeros(2^m, m);      % a linha S+1 guarda o conjunto S
for j = 1:m, C(2^(j-1) + 1, j) = D(1, j + 1); end
for S = 1:2^m - 1
    for j = find(bitget(S, 1:m))
        R = S - 2^(j-1);                    % o conjunto S sem o ponto j
        if R > 0
            [C(S + 1, j), ant(S + 1, j)] = min(C(R + 1, :) + E(:, j)');
        end
    end
end
S = 2^m - 1;
[fbest, j] = min(C(S + 1, :) + D(2:end, 1)');
volta = [];
while S > 0
    volta = [j + 1, volta];  k = ant(S + 1, j);  S = S - 2^(j-1);  j = k; %#ok<AGROW>
end
volta = [1, volta];
end
