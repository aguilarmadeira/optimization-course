function v = DoisOpt(v, D)
%DOISOPT  Pesquisa local 2-opt: inverte troços da volta v enquanto a encurta.
%
%   v = DoisOpt(v, D), com v uma permutação (vetor linha) e D a matriz das
%   distâncias. Aceita logo a primeira inversão que melhora.
%
%   Otimização — deck 5.2. Exemplo: ver ex05_2_tsp.m.
%   J. F. A. Madeira — Licença MIT (ver LICENSE na raiz do repositório).

m = numel(v);  melhorou = true;
while melhorou
    melhorou = false;
    for i = 2:m - 1
        for j = i + 1:m
            a = v(i - 1);  b = v(i);  c = v(j);  d = v(mod(j, m) + 1);
            if D(a, c) + D(b, d) < D(a, b) + D(c, d) - 1e-10
                v(i:j) = v(j:-1:i);  melhorou = true;
            end
        end
    end
end
end
