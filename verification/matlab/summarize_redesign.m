function summarize_redesign(savedResult, newResult, outJson)
%SUMMARIZE_REDESIGN Compare a fresh lpv_design.m run with the saved design.
%   summarize_redesign(savedResult, newResult, outJson) loads two
%   lpv_design_result.mat files (LPVTools must be on the path, e.g. after
%   setup.m) and writes gamma values, pointwise H-infinity norms, the
%   asymmetric-morphing column of the lateral plants, and frozen closed-loop
%   norms of the saved and the new controllers on the new plants to outJson.
%
%   Used by .github/workflows/redesign.yml; it changes nothing on disk except
%   outJson.

S = load(savedResult);
N = load(newResult);

loops = {'lon2', 'lat3', 'lon5', 'lat4'};
out = struct();
for k = 1:numel(loops)
    L = loops{k};
    out.(L).saved = loopSummary(S, L);
    out.(L).new = loopSummary(N, L);
    % Frozen closed loops on the NEW generalized plant: new controllers, and
    % the saved controllers (what the nonlinear simulation of the saved
    % design sees once the plant model is right).
    OL = N.(['OL' L]);
    out.(L).frozen_new_K_on_new_plant = frozenNorms(OL, N.(['K' L 'lpvu']));
    out.(L).frozen_saved_K_on_new_plant = frozenNorms(OL, S.(['K' L 'lpvu']));
    out.(L).frozen_saved_hinf_on_new_plant = frozenNorms(OL, S.(['K' L 'hinf']));
end

% Asymmetric-morphing column (input 3) of the lateral plants, all grid points.
for L = {'lat3', 'lat4'}
    P = ['P' L{1}];
    out.(['etaa_column_' L{1}]).saved = columnOverGrid(S.(P), 3);
    out.(['etaa_column_' L{1}]).new = columnOverGrid(N.(P), 3);
end

% Trim values over the grid (sch_param fields are pss of static gains).
f = {'sch_alp_trim', 'sch_elevator_trim', 'sch_throttle_trim', 'sch_aileron_trim', 'sch_rudder_trim'};
for k = 1:numel(f)
    if isfield(S, 'sch_param') && isfield(N, 'sch_param') && isfield(S.sch_param, f{k})
        out.trim.(f{k}).saved = gainOverGrid(S.sch_param.(f{k}));
        out.trim.(f{k}).new = gainOverGrid(N.sch_param.(f{k}));
    end
end

out.matlab_version = version;
fid = fopen(outJson, 'w');
fprintf(fid, '%s', jsonencode(out));
fclose(fid);
fprintf('wrote %s\n', outJson);
for k = 1:numel(loops)
    L = loops{k};
    fprintf('%s: gamma_LPV saved %.5g -> new %.5g | MinGamma %.5g -> %.5g | Hinf %.4g-%.4g -> %.4g-%.4g | saved K on new plant max %.4g (stable %d)\n', ...
        L, out.(L).saved.gamma_lpv, out.(L).new.gamma_lpv, out.(L).saved.min_gamma, out.(L).new.min_gamma, ...
        out.(L).saved.hinf_min, out.(L).saved.hinf_max, out.(L).new.hinf_min, out.(L).new.hinf_max, ...
        max(out.(L).frozen_saved_K_on_new_plant.norm), all(out.(L).frozen_saved_K_on_new_plant.stable));
end
end

function s = loopSummary(D, L)
s.gamma_lpv = D.(['gam' L 'lpvu']);
info = D.(['info' L 'lpvu']);
s.min_gamma = info.MinGamma;
g = D.(['gam' L 'hinf_grid']);
s.hinf_min = min(g(:));
s.hinf_max = max(g(:));
s.hinf_grid = g(:).';
end

function r = frozenNorms(OL, K)
% Pointwise closed loops lft(OL, K) on the common grid (sas x alt x mor).
OLd = OL.Data;
Kd = K.Data;
sz = size(OLd);
n = prod(sz(3:end));
r.norm = zeros(1, n);
r.stable = false(1, n);
for idx = 1:n
    cl = lft(OLd(:, :, idx), Kd(:, :, idx));
    r.stable(idx) = all(real(pole(cl)) < 0);
    if r.stable(idx)
        r.norm(idx) = norm(cl, inf);
    else
        r.norm(idx) = Inf;
    end
end
end

function c = columnOverGrid(P, col)
Pd = P.Data;
sz = size(Pd);
n = prod(sz(3:end));
c = cell(1, n);
for idx = 1:n
    B = Pd(:, :, idx).B;
    c{idx} = B(:, col).';
end
end

function v = gainOverGrid(G)
Gd = G.Data;
sz = size(Gd);
n = prod(sz(3:end));
v = zeros(1, n);
for idx = 1:n
    v(idx) = Gd(:, :, idx).D;
end
end
