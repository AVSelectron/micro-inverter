function [Ii, Vnodes] = solar_stage_model(Ipv, omega, params)
%SOLAR_STAGE_MODEL Voltage-node model matched to circuit.png topology.
arguments
    Ipv (:,1) double
    omega (1,:) double
    params.Llt (1,1) double {mustBePositive}
    params.Rlt (1,1) double = 0
    params.Lfb (1,1) double {mustBePositive}
    params.Rfb (1,1) double = 0
    params.Lf1 (1,1) double {mustBePositive}
    params.Rf1 (1,1) double = 0
    params.Cfb (1,1) double {mustBePositive}
    params.Rcfb (1,1) double = 0
    params.Cf (1,1) double {mustBePositive}
    params.Rcf (1,1) double = 0
    params.Lg (1,1) double {mustBePositive}
    params.Rg (1,1) double = 0
    params.Zac (1,1) double = inf
end

omega = omega(:).';
Ipv = Ipv(:);
numNodes = 8;
numFreq = numel(omega);
Vnodes = zeros(numNodes, numFreq);

Z_lt = params.Rlt + 1i .* omega .* params.Llt;
Z_fb = params.Rfb + 1i .* omega .* params.Lfb;
Z_f1 = params.Rf1 + 1i .* omega .* params.Lf1;
Z_grid = params.Rg + 1i .* omega .* params.Lg + params.Zac;
Y_cfb = 1 ./ (params.Rcfb + 1 ./ (1i .* omega .* params.Cfb));
Y_cf = 1 ./ (params.Rcf + 1 ./ (1i .* omega .* params.Cf));

for idx = 1:numFreq
    G = zeros(numNodes);
    addBranch(G, 1, 2, 1/Z_lt(idx));
    addBranch(G, 2, 3, 1/Z_fb(idx));
    addBranch(G, 3, 4, 1/Z_f1(idx));
    addBranch(G, 4, 5, 1/Z_f1(idx));
    addBranch(G, 5, 6, 1/Z_f1(idx));
    addBranch(G, 6, 7, 1/Z_f1(idx));
    addBranch(G, 7, 8, 1/Z_fb(idx));
    addBranch(G, 8, 0, 1/Z_lt(idx));
    addBranch(G, 5, 0, Y_cfb(idx) + Y_cf(idx) + 1/Z_grid(idx));

    Ivec = zeros(numNodes, 1);
    Ivec(1) = Ipv; % PV current into node n1
    Vnodes(:, idx) = G \ Ivec;
end

Ii = Vnodes(8, :) ./ Z_lt;
end

function addBranch(G, n1, n2, Y)
    if n1 > 0
        G(n1,n1) = G(n1,n1) + Y;
    end
    if n2 > 0
        G(n2,n2) = G(n2,n2) + Y;
    end
    if n1 > 0 && n2 > 0
        G(n1,n2) = G(n1,n2) - Y;
        G(n2,n1) = G(n2,n1) - Y;
    end
end
