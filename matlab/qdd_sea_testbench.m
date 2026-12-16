function out = qdd_sea_testbench(mode, varargin)
%QDD_SEA_TESTBENCH  Systematic, literature-grounded comparison of a
%quasi-direct-drive (QDD) and a series elastic actuator (SEA) knee for the
%rail-constrained single leg, both built on the CubeMars AK70-9 V3 KV60.
%
%   qdd_sea_testbench                 run everything, then score and report
%   qdd_sea_testbench('bench')        actuator-alone bench tests only (seconds)
%   qdd_sea_testbench('run', G, idx)  robot runs of group G for designs idx,
%                                     saved to tb_<G>_d<idx>.mat (lets you run
%                                     groups in parallel MATLAB sessions)
%   qdd_sea_testbench('report')       load saved runs, score, plot, recommend
%
%   Designs: QDD, and SEA with spring k = 150 ... 4800 Nm/rad (the
%   spring is sized for 1.5 x motor peak torque; its mass is included).
%
%   Groups of robot runs (G):
%     'nominal'     client tests: drop 0.30 m, hops >= 0.10 m, 60 s crouch
%     'drop_height' robustness: drop from 0.20 m and 0.40 m
%     'floor'       robustness: drop on a soft (5e4) and hard (1.5e6 N/m^1.5) floor
%     'hop_height'  robustness: hops >= 0.15 m
%   Robustness cases are use-case variations, not changes to the client spec.
%
%   Bench tests (actuator alone, analytical):
%     B1 large-force bandwidth, locked output   (Robinson et al. 1999)
%     B2 output impedance / backdrivability     (Pratt & Williamson 1995)
%     B3 impact mitigation factor at touchdown  (Wensing et al. 2017)
%   Thermal criterion: RMS current / rated current (copper loss ~ i^2 R,
%   the "thermal cost of torque", Seok et al. 2015).
%
%   Decision: must-pass gates (mass <= 0.80 kg, all three client tests
%   passed, no spring hard-stop contact), then a weighted score over nine
%   criteria with min-max normalisation, then a weight-sensitivity check
%   (5000 random weight sets).
%
%   The robot, contact and actuator models are the same as stage1_knee.m
%   (copied here so the file is self-contained). MATLAB R2019b+ or Octave 8+.

if nargin < 1, mode = 'all'; end
switch mode
    case 'all'
        for g = run_groups()
            run_group(g{1}, 1:numel(designs()));
        end
        out = report();
    case 'bench'
        out = bench(true);
    case 'run'
        idx = 1:numel(designs());
        if numel(varargin) > 1, idx = varargin{2}; end
        run_group(varargin{1}, idx);
        out = [];
    case 'report'
        out = report();
    otherwise
        error('unknown mode %s', mode);
end
end

%% ======================================================================
%% Test definitions
%% ======================================================================
function D = designs()
D = struct('name', {'QDD', 'SEA k=150', 'SEA k=300', 'SEA k=600', 'SEA k=1200', 'SEA k=2400', 'SEA k=4800'}, ...
           'kind', {'QDD', 'SEA', 'SEA', 'SEA', 'SEA', 'SEA', 'SEA'}, ...
           'k',    {NaN, 150, 300, 600, 1200, 2400, 4800}, ...
           'short', {'QDD', 'k150', 'k300', 'k600', 'k1200', 'k2400', 'k4800'});
end

function G = run_groups()
G = {'nominal', 'drop_height', 'floor', 'hop_height'};
end

function C = group_cases(g)
mk = @(test, label, clr, kg, req) struct('test', test, 'label', label, ...
        'clearance', clr, 'ground_k', kg, 'hop_req', req);
switch g
    case 'nominal'
        C = [mk('drop', 'drop 0.30 m', 0.30, NaN, NaN), ...
             mk('hop', 'hops 0.10 m', NaN, NaN, 0.10), ...
             mk('crouch', 'crouch 60 s', NaN, NaN, NaN)];
    case 'drop_height'
        C = [mk('drop', 'drop 0.20 m', 0.20, NaN, NaN), ...
             mk('drop', 'drop 0.40 m', 0.40, NaN, NaN)];
    case 'floor'
        C = [mk('drop', 'drop, soft floor', 0.30, 5e4, NaN), ...
             mk('drop', 'drop, hard floor', 0.30, 1.5e6, NaN)];
    case 'hop_height'
        C = mk('hop', 'hops 0.15 m', NaN, NaN, 0.15);
    otherwise
        error('unknown group %s', g);
end
end

function run_group(g, idx)
D = designs(); C = group_cases(g);
for d = idx
    act = actuator_params(D(d).kind, D(d).k);
    res = struct('design', D(d), 'mass', act.mass, 'group', g, 'm', {cell(1, numel(C))});
    for c = 1:numel(C)
        cs = C(c);
        r = robot_params();
        if ~isnan(cs.ground_k), r.k = cs.ground_k; end
        mp = motion_params(); mp.act = act;
        if ~isnan(cs.clearance), mp.drop_clearance = cs.clearance; end
        if ~isnan(cs.hop_req)
            mp.hop_apex_target = cs.hop_req + 0.010;
            mp.hop_com_target  = cs.hop_req + 0.005;
        end
        fprintf('[%s] %s: %s ... ', g, D(d).name, cs.label); tic;
        try
            switch cs.test
                case 'drop',   segs = simulate_drop(r, mp);
                case 'hop',    segs = simulate_hop(r, mp);
                case 'crouch', segs = simulate_crouch(r, mp);
            end
            m = metrics(outputs(segs, r, mp), cs, act, mp);
        catch err
            m = metrics([], cs, act, mp); m.error = err.message;
        end
        fprintf('%.0f s, pass = %d\n', toc, m.pass);
        res.m{c} = m;
    end
    save(sprintf('tb_%s_d%d.mat', g, d), 'res');
end
end

function m = metrics(o, cs, act, mp)
nanf = {'peak_req', 'peak_act', 'peak_flange', 'track_rms', 'sat_ms', 'peak_v', ...
        'peak_grf', 'peak_defl', 'imp_grf', 'imp_flange', 'rebounds', 'min_hip', ...
        'valid_hops', 'E_hop', 'I_rms_ratio', 'cu_W', 'hop_freq', 'height_err'};
m = struct('test', cs.test, 'label', cs.label, 'pass', false, 'hard_stop', false, 'error', '');
for f = nanf, m.(f{1}) = NaN; end
if isempty(o), return; end
m.peak_req    = max(abs(o.tau));
m.peak_act    = max(abs(o.tau_act));
m.peak_flange = max(abs(o.flange));
m.track_rms   = rms_t(o.t, o.tau_act - o.tau);
m.sat_ms      = 1000*trapz(o.t, double(abs(o.i) >= act.Imax - 1e-6));
m.peak_v      = max(abs(o.v));
m.peak_grf    = max(o.Fn);
if strcmp(act.kind, 'SEA')
    m.peak_defl = max(abs(o.defl));
    m.hard_stop = m.peak_defl > act.dmax;
end
switch cs.test
    case 'drop'
        itd = find(o.Fn > 0, 1);
        w = o.t >= o.t(itd) & o.t <= o.t(itd) + 0.02;       % first 20 ms of contact
        m.imp_grf = max(o.Fn(w));
        m.imp_flange = max(abs(o.flange(w)));
        sub = struct('t', o.t(itd:end), 'z', o.z(itd:end), 'q', o.q(itd:end));
        m.rebounds = numel(hop_flights(sub));
        m.min_hip = min(o.z);
        m.pass = m.rebounds == 0 && m.min_hip > 0.12 && ~m.hard_stop;
    case 'hop'
        [apex, rise, tto] = hop_flights(o);
        ok = apex >= cs.hop_req & rise >= cs.hop_req;
        run = 0; best = 0;
        for x = ok, if x, run = run + 1; else, run = 0; end, best = max(best, run); end
        m.valid_hops = best;
        m.pass = best >= 5 && ~m.hard_stop;
        if numel(tto) >= 5
            t1 = tto(end-4); t2 = tto(end); nh = 4;          % steady hops
        else
            t1 = o.t(1); t2 = o.t(end); nh = max(numel(tto), 1);
        end
        w = o.t >= t1 & o.t <= t2;
        m.E_hop = trapz(o.t(w), 1.5*o.v(w).*o.i(w))/nh;      % net electrical energy per hop
        irms = rms_t(o.t(w), o.i(w));
        m.I_rms_ratio = irms/act.i_rated;
        m.cu_W = 1.5*act.R*irms^2;
        m.hop_freq = nh/(t2 - t1);
    case 'crouch'
        w = o.t >= 2;                                        % after the initial settling
        irms = rms_t(o.t(w), o.i(w));
        m.I_rms_ratio = irms/act.i_rated;
        m.cu_W = 1.5*act.R*irms^2;
        m.height_err = abs(o.z(end) - mp.crouch_height);
        m.pass = m.height_err < 0.005 && m.I_rms_ratio <= 1;
end
end

%% ======================================================================
%% Bench tests (actuator alone)
%% ======================================================================
function B = bench(show)
D = designs(); nd = numel(D);
r = robot_params(); mp = motion_params();
% B3: impact mitigation factor at the touchdown posture (Wensing et al. 2017),
% scalar form for the vertical foot direction: IMF = 1 - Lambda / Lambda_locked
q = knee_for_hip_height(mp.touchdown_height, r);
[a, h1] = hip_map(q, r);
M = full_dynamics(a, q, 0, 0, r);
T = [1 0; 0 h1; 0 1]; Mr = T'*M*T;                 % mass matrix in [z, q]
[~, l1] = leg_height(q, r); Jv = [1, -l1];         % foot vertical velocity = dz - l' dq
lam = @(Mx) 1/(Jv*(Mx\Jv'));
lam_locked = r.m;                                  % knee locked: whole robot
f = logspace(-0.3, 2, 300); w = 2*pi*f;
B.f = f; B.lfb = zeros(nd, numel(f)); B.Z = zeros(nd, numel(f));
B.imf = zeros(1, nd); B.fcl = zeros(1, nd); B.lambda = zeros(1, nd);
for d = 1:nd
    act = actuator_params(D(d).kind, D(d).k);
    if strcmp(D(d).kind, 'QDD')
        B.lambda(d) = lam(Mr + diag([0, act.J]));  % rotor rigidly coupled
        B.lfb(d, :) = act.tau_pk;                  % locked output: no motion needed
        B.Z(d, :) = act.J*w.^2;                    % passive reflected inertia (plus 0.8 Nm breakaway)
        B.fcl(d) = NaN;                            % set by the current loop (not modelled)
    else
        B.lambda(d) = lam(Mr);                     % rotor decoupled by the spring at impact
        g = abs(1 - act.J*w.^2/act.k);             % motor torque needed per unit output torque
        cap_i = act.tau_pk ./ max(g, 1e-9);
        cap_v = (act.vmax - act.R*act.tbd/act.k_eff) ./ (act.R*g/act.k_eff + act.ke*act.N*w/act.k);
        B.lfb(d, :) = min(cap_i, cap_v);
        B.Z(d, :) = act.k*act.J*w.^2 ./ sqrt(((1 + act.K)*act.k - act.J*w.^2).^2 + (act.B*w).^2);
        B.fcl(d) = act.fcl;
    end
    B.imf(d) = 1 - B.lambda(d)/lam_locked;
end
B.lambda_locked = lam_locked;
if ~show, return; end
fprintf('\nBench tests (actuator alone)\n');
fprintf('%-12s %14s %16s %12s %12s\n', 'Design', 'torque BW [Hz]', 'foot eff. mass', 'IMF', 'LFB@10Hz');
for d = 1:nd
    [~, i10] = min(abs(f - 10));
    fprintf('%-12s %14s %13.3f kg %12.3f %9.1f Nm\n', D(d).name, num2str(B.fcl(d), '%.1f'), ...
            B.lambda(d), B.imf(d), B.lfb(d, i10));
end
fprintf('(QDD torque bandwidth is set by the current loop, typically far above 100 Hz; not modelled.)\n');
col = lines(nd);
figure('Name', 'B1: large-force bandwidth', 'Color', 'w');
for d = 1:nd
    loglog(f, B.lfb(d, :), 'Color', col(d, :), 'LineWidth', 1.4); hold on;
end
loglog(f([1 end]), 25.2*[1 1], 'k--');
grid on; ylim([1 200]); xlabel('Frequency [Hz]'); ylabel('Max sinusoidal output torque [Nm]');
legend([{D.name}, {'Stage 1 drop requirement 25.2 Nm'}], 'Location', 'southwest');
title({'B1: large-force bandwidth, locked output (Robinson et al. 1999)', ...
       'Torque amplitude the actuator can produce before current or voltage saturate'});
figure('Name', 'B2: output impedance', 'Color', 'w');
for d = 1:nd
    loglog(f, B.Z(d, :), 'Color', col(d, :), 'LineWidth', 1.4); hold on;
end
grid on; xlabel('Frequency [Hz]'); ylabel('|torque / imposed knee angle| [Nm/rad]');
legend({D.name}, 'Location', 'northwest');
title({'B2: output impedance with zero torque command (lower = more backdrivable)', ...
       'QDD: reflected rotor inertia N^2 J_m; SEA: torque-controlled spring'});
end

%% ======================================================================
%% Report: gates, scores, sensitivity, recommendation
%% ======================================================================
function out = report()
D = designs(); nd = numel(D);
B = bench(true);
runs = cell(1, nd); mass = zeros(1, nd);
for d = 1:nd
    runs{d} = {};
    for g = run_groups()
        fn = sprintf('tb_%s_d%d.mat', g{1}, d);
        if ~exist(fn, 'file'), error('missing %s: run qdd_sea_testbench(''run'', ''%s'', %d)', fn, g{1}, d); end
        S = load(fn); runs{d} = [runs{d}, S.res.m]; mass(d) = S.res.mass;
    end
end
labels = cellfun(@(m) m.label, runs{1}, 'UniformOutput', false);
get = @(d, lab, fld) runs{d}{strcmp(labels, lab)}.(fld);

% ---------------- per-run table
fprintf('\nRobot runs (AK70-9 V3 KV60). flange = torque carried by the gearbox output\n');
fprintf('%-18s %-11s %5s %8s %8s %8s %8s %8s %8s\n', 'Run', 'Design', 'pass', 'pk req', 'pk act', ...
        'pk flng', 'imp flng', 'pk GRF', 'Isat ms');
for c = 1:numel(labels)
    for d = 1:nd
        m = runs{d}{c};
        fprintf('%-18s %-11s %5d %8.1f %8.1f %8.1f %8.1f %8.0f %8.1f\n', labels{c}, D(d).name, m.pass, ...
                m.peak_req, m.peak_act, m.peak_flange, m.imp_flange, m.peak_grf, m.sat_ms);
    end
end

% ---------------- gates
nominal = {'drop 0.30 m', 'hops 0.10 m', 'crouch 60 s'};
drops = labels(cellfun(@(m) strcmp(m.test, 'drop'), runs{1}));
gate = true(1, nd); why = repmat({''}, 1, nd);
for d = 1:nd
    if mass(d) > 0.80 + 1e-9, gate(d) = false; why{d} = [why{d} sprintf('mass %.3f kg > 0.80; ', mass(d))]; end
    for c = 1:3
        if ~get(d, nominal{c}, 'pass'), gate(d) = false; why{d} = [why{d} nominal{c} ' failed; ']; end
        if get(d, nominal{c}, 'hard_stop'), gate(d) = false; why{d} = [why{d} 'spring hard stop; ']; end
    end
end

% ---------------- criteria (see the literature review for the source of each)
names = {'Torque margin', 'Landing force', 'Impact mitigation (IMF)', 'Gearbox shock', ...
         'Thermal (RMS current)', 'Energy per hop', 'Torque tracking', 'Mass', 'Robustness'};
better = [1, -1, 1, -1, -1, -1, -1, -1, 1];          % +1 higher is better
W0 = [0.15, 0.10, 0.05, 0.10, 0.15, 0.10, 0.10, 0.10, 0.15];
X = zeros(nd, 9);
act0 = actuator_params('QDD', NaN);
for d = 1:nd
    pk = max([get(d, 'drop 0.30 m', 'peak_flange'), get(d, 'hops 0.10 m', 'peak_flange')]);
    X(d, 1) = (act0.tau_pk - pk)/act0.tau_pk;
    X(d, 2) = mean([get(d, 'drop 0.30 m', 'peak_grf'), max(get(d, 'drop, soft floor', 'peak_grf'), get(d, 'drop, hard floor', 'peak_grf'))]);
    X(d, 3) = B.imf(d);
    X(d, 4) = max(cellfun(@(lab) get(d, lab, 'imp_flange'), drops));
    X(d, 5) = max(get(d, 'hops 0.10 m', 'I_rms_ratio'), get(d, 'crouch 60 s', 'I_rms_ratio'));
    X(d, 6) = get(d, 'hops 0.10 m', 'E_hop');
    X(d, 7) = mean([get(d, 'drop 0.30 m', 'track_rms'), get(d, 'hops 0.10 m', 'track_rms')]);
    X(d, 8) = mass(d);
    X(d, 9) = mean(cellfun(@(m) double(m.pass), runs{d}));
end
fprintf('\nCriteria (raw values)\n%-24s', ''); fprintf('%12s', D.name); fprintf('\n');
units = {'[-]', '[N]', '[-]', '[Nm]', '[-]', '[J]', '[Nm]', '[kg]', '[-]'};
for j = 1:9
    fprintf('%-24s', [names{j} ' ' units{j}]); fprintf('%12.3f', X(:, j)); fprintf('\n');
end
fprintf('%-24s', 'Passes gates'); fprintf('%12d', gate); fprintf('\n');
for d = find(~gate), fprintf('  %s fails gates: %s\n', D(d).name, why{d}); end

ok = find(gate);
S = nan(nd, 9);
for j = 1:9
    x = X(ok, j)*better(j);
    if max(x) - min(x) < 1e-12, S(ok, j) = 1; else, S(ok, j) = (x - min(x))/(max(x) - min(x)); end
end
score = S*W0';
[~, ib] = max(score); 
fprintf('\nWeighted score (default weights; only designs that pass the gates)\n');
for d = 1:nd
    if gate(d), fprintf('  %-11s %.3f\n', D(d).name, score(d)); else, fprintf('  %-11s excluded\n', D(d).name); end
end

% ---------------- weight sensitivity
rng(1);
NW = 5000; Wr = -log(rand(NW, 9)); Wr = Wr./sum(Wr, 2);
[~, win] = max(S(ok, :)*Wr', [], 1);
share = zeros(1, nd);
for k = 1:numel(ok), share(ok(k)) = mean(win == k); end
fprintf('\nWinner share over %d random weight sets:\n', NW);
for d = ok, fprintf('  %-11s %5.1f %%\n', D(d).name, 100*share(d)); end
fprintf('One-at-a-time (each weight doubled):\n');
for j = 1:9
    w2 = W0; w2(j) = 2*w2(j); w2 = w2/sum(w2);
    [~, k] = max(S(ok, :)*w2');
    fprintf('  %-24s -> %s\n', names{j}, D(ok(k)).name);
end

% ---------------- normalisation check: ratio to best instead of min-max
Sr = nan(nd, 9);
for j = 1:9
    x = X(ok, j);
    if better(j) > 0
        x = x - min(0, min(x)); Sr(ok, j) = x/max(max(x), 1e-12);
    else
        Sr(ok, j) = min(x)./x;
    end
end
[~, kr] = max(Sr(ok, :)*W0');
fprintf('Check with ratio-to-best normalisation instead of min-max: winner %s\n', D(ok(kr)).name);

% ---------------- recommendation
iq = 1; sea = ok(ok > 1);
fprintf('\nPRELIMINARY RECOMMENDATION: %s (score %.3f, wins %.0f %% of random weightings).\n', ...
        D(ib).name, score(ib), 100*share(ib));
if ~isempty(sea) && gate(iq)
    [~, k] = max(score(sea)); bs = sea(k);
    fprintf('Best SEA: %s (score %.3f). QDD vs best SEA: landing force %.0f vs %.0f N, mass %.2f vs %.2f kg,\n', ...
            D(bs).name, score(bs), X(iq, 2), X(bs, 2), X(iq, 8), X(bs, 8));
    fprintf('  torque margin %.0f %% vs %.0f %%, RMS current / rated %.2f vs %.2f, energy per hop %.1f vs %.1f J.\n', ...
            100*X(iq, 1), 100*X(bs, 1), X(iq, 5), X(bs, 5), X(iq, 6), X(bs, 6));
end

% ---------------- figures
col = lines(nd);
figure('Name', 'Testbench: weighted score', 'Color', 'w');
subplot(1, 2, 1);
contrib = S(ok, :).*W0;
hb = bar(contrib, 'stacked'); cm = [lines(7); 0.5 0.5 0.5; 0 0 0];
for j = 1:9, set(hb(j), 'FaceColor', cm(j, :)); end
set(gca, 'XTick', 1:numel(ok), 'XTickLabel', {D(ok).short});
ylabel('Weighted score'); title('Score by criterion');
legend(names, 'Location', 'southoutside', 'FontSize', 7); grid on;
subplot(1, 2, 2);
bar(100*share(ok)); set(gca, 'XTick', 1:numel(ok), 'XTickLabel', {D(ok).short});
ylabel('% of random weight sets won'); title(sprintf('Wins over %d weight sets', NW)); grid on;

figure('Name', 'Testbench: use cases', 'Color', 'w');
P1 = zeros(numel(drops), nd); P2 = P1;
dl = strrep(strrep(strrep(drops, 'drop, ', ''), 'drop ', ''), ' floor', '');
for c = 1:numel(drops)
    for d = 1:nd, P1(c, d) = get(d, drops{c}, 'peak_grf'); P2(c, d) = get(d, drops{c}, 'imp_flange'); end
end
subplot(2, 2, 1); bar(P1); set(gca, 'XTick', 1:numel(drops), 'XTickLabel', dl);
ylabel('Peak ground force [N]'); title('Landing force'); legend({D.short}, 'FontSize', 6, 'Location', 'northwest'); grid on;
subplot(2, 2, 2); bar(P2); hold on; plot([0.5 numel(drops)+0.5], act0.tau_pk*[1 1], 'k--');
set(gca, 'XTick', 1:numel(drops), 'XTickLabel', dl);
ylabel('Gearbox torque, first 20 ms [Nm]'); title('Gearbox shock (- - motor peak)'); grid on;
subplot(2, 2, 3);
T3 = [arrayfun(@(d) get(d, 'hops 0.10 m', 'I_rms_ratio'), 1:nd); arrayfun(@(d) get(d, 'crouch 60 s', 'I_rms_ratio'), 1:nd)];
bar(T3); hold on; plot([0.5 2.5], [1 1], 'k--');
set(gca, 'XTick', 1:2, 'XTickLabel', {'steady hopping', 'crouch 60 s'});
ylabel('RMS current / rated current'); title('Thermal (- - rated)'); grid on;
subplot(2, 2, 4);
bar(1:nd, X(:, 6)); ylabel('Net electrical energy per hop [J]');
set(gca, 'XTick', 1:nd, 'XTickLabel', {D.short}); grid on;
title('Energy per hop');
ylim([0.9*min(X(:, 6)) 1.05*max(X(:, 6))]);

% ---------------- CSV summary
fid = fopen('tb_summary.csv', 'w');
fprintf(fid, 'design,passes_gates,%s,score,win_share\n', strjoin(strrep(names, ',', ''), ','));
for d = 1:nd
    fprintf(fid, '%s,%d,%s,%.4f,%.4f\n', D(d).name, gate(d), strjoin(arrayfun(@(x) sprintf('%.5g', x), X(d, :), 'UniformOutput', false), ','), score(d), share(d));
end
fclose(fid);
out = struct('designs', D, 'criteria', {names}, 'X', X, 'gate', gate, 'score', score, ...
             'share', share, 'weights', W0, 'bench', B, 'runs', {runs});
end

%% ======================================================================
%% Parameters
%% ======================================================================
function r = robot_params()
% CLIENT values (fixed by the task)
r.mb = 3.00; r.mt = 0.35; r.ms = 0.12; r.mf = 0.03;      % kg
r.L1 = 0.22; r.L2 = 0.22;                                 % m link lengths
r.lt = 0.08; r.ls = 0.09;                                 % m hip->thigh CoM, knee->shank CoM
r.rf = 0.02;                                              % m foot radius
r.It = 0.002; r.Is = 0.0006;                              % kg m^2 centroidal inertias
% ASSUMED values (see ASSUMPTIONS.md)
r.If = 0.4 * r.mf * r.rf^2;    % foot as a solid sphere
r.k  = 1.5e5;                  % Hunt-Crossley stiffness [N/m^1.5]
r.d  = 0.6;                    % Hunt-Crossley damping [s/m]
r.mu = 0.7;                    % friction coefficient
r.vs = 0.03;                   % tanh friction regularisation [m/s]
r.g  = 9.81;
% lumped inertial constants
r.m = r.mb + r.mt + r.ms + r.mf;
distal = r.ms + r.mf;
r.D = r.mt * r.lt + distal * r.L1;
r.A = r.ms * r.ls + r.mf * r.L2;
r.C = r.It + r.mt * r.lt^2 + distal * r.L1^2;
r.B = r.Is + r.ms * r.ls^2 + r.mf * r.L2^2 + r.If;
r.E = r.L1 * r.A;
end

function mp = motion_params()
mp.drop_clearance   = 0.30;   % CLIENT initial foot clearance [m]
mp.touchdown_height = 0.32;   % hip height at touchdown [m]
mp.drop_stroke      = 0.12;   % hip travel touchdown -> stop in the drop [m]
mp.stand_height     = 0.30;   % hip height recovered to after landing [m]
mp.force_ramp       = 0.010;  % ramp of support force after touchdown [s]
mp.recover_freq     = 1.5;    % recovery law natural frequency [Hz]
mp.hop_apex_target  = 0.11;   % foot clearance target (0.10 required + margin) [m]
mp.hop_com_target   = 0.105;  % CoM rise target (0.10 required + margin) [m]
mp.hop_stroke       = 0.08;   % stance compression in hopping [m]
mp.hop_count        = 8;
mp.swing_time       = 0.08;   % posture reset after liftoff [s]
mp.apex_gain        = 0.8;    % hop-to-hop energy regulation gain
mp.crouch_height    = 0.18;   % CLIENT hip height [m]
mp.crouch_duration  = 60;     % CLIENT duration [s]
mp.hold_freq        = 3.0;    % crouch hold law natural frequency [Hz]
mp.max_accel        = 60;     % cap on planned body acceleration [m/s^2]
mp.act = actuator_params('ideal');
end

%% ======================================================================
%% Kinematics
%% ======================================================================
function [a, h1, h2] = hip_map(q, r)
% alpha = h(q) keeps the foot sphere rolling without slip under the hip.
a = -0.5 * q;
for it = 1:30
    b = a + q;
    F  = r.L1*sin(a) + r.L2*sin(b) + r.rf*b;
    Fa = r.L1*cos(a) + r.L2*cos(b) + r.rf;
    st = F / Fa; a = a - st;
    if abs(st) < 1e-15, break; end
end
b = a + q;
Fa = r.L1*cos(a) + r.L2*cos(b) + r.rf;
Fq = r.L2*cos(b) + r.rf;
h1 = -Fq / Fa;
Faa = -r.L1*sin(a) - r.L2*sin(b);
Faq = -r.L2*sin(b); Fqq = Faq;
h2 = -(Faa*h1^2 + 2*Faq*h1 + Fqq) / Fa;
end

function [l, l1, l2] = leg_height(q, r)
% vertical hip -> foot-centre distance and its q-derivatives
[a, h1, h2] = hip_map(q, r); b = a + q;
l  = r.L1*cos(a) + r.L2*cos(b);
l1 = -r.L1*sin(a)*h1 - r.L2*sin(b)*(1 + h1);
l2 = -r.L1*cos(a)*h1^2 - r.L1*sin(a)*h2 - r.L2*cos(b)*(1 + h1)^2 - r.L2*sin(b)*h2;
end

function p = points(z, q, r)
a = hip_map(q, r); b = a + q;
p.hip   = [0, z];
p.thigh = p.hip  + r.lt * [sin(a), -cos(a)];
p.knee  = p.hip  + r.L1 * [sin(a), -cos(a)];
p.shank = p.knee + r.ls * [sin(b), -cos(b)];
p.foot  = p.knee + r.L2 * [sin(b), -cos(b)];
p.com   = (r.mb*p.hip + r.mt*p.thigh + r.ms*p.shank + r.mf*p.foot) / r.m;
end

function c = clearance(z, q, r)
p = points(z, q, r); c = p.foot(2) - r.rf;
end

function q = knee_for_hip_height(z, r, pen)
% flexed-branch knee angle that puts the foot centre at height rf - pen
if nargin < 3, pen = 0; end
target = z - (r.rf - pen);
qs = linspace(-3.1, -1e-3, 3101);
err = arrayfun(@(x) leg_height(x, r), qs) - target;
idx = find(sign(err(1:end-1)) ~= sign(err(2:end)), 1, 'last');
if isempty(idx), error('hip height %.3f m not reachable', z); end
lo = qs(idx); hi = qs(idx+1); s0 = sign(err(idx));
for it = 1:80
    mid = 0.5*(lo + hi);
    if sign(leg_height(mid, r) - target) == s0, lo = mid; else, hi = mid; end
    if hi - lo < 1e-12, break; end
end
q = 0.5*(lo + hi);
end

%% ======================================================================
%% Dynamics
%% ======================================================================
function [M, c, g] = full_dynamics(alpha, q, da, dq, r)
b = alpha + q; db = da + dq;
sa = sin(alpha); ca = cos(alpha); sb = sin(b); cb = cos(b);
M = [r.m,             r.D*sa + r.A*sb,           r.A*sb;
     r.D*sa + r.A*sb, r.C + r.B + 2*r.E*cos(q),  r.B + r.E*cos(q);
     r.A*sb,          r.B + r.E*cos(q),          r.B];
c = [r.D*ca*da^2 + r.A*cb*db^2;
     -r.E*sin(q)*dq*(2*da + dq);
     r.E*sin(q)*da^2];
g = r.g * [r.m; r.D*sa + r.A*sb; r.A*sb];
end

function con = contact(z, q, dz, dq, r)
[a, h1] = hip_map(q, r); b = a + q;
da = h1*dq; db = da + dq;
zf  = z - r.L1*cos(a) - r.L2*cos(b);
vzf = dz + r.L1*sin(a)*da + r.L2*sin(b)*db;
vx  = r.L1*cos(a)*da + r.L2*cos(b)*db + r.rf*db;   % contact-point slip
pen = r.rf - zf;
if pen > 0
    Fn = r.k * pen^1.5 * max(0, 1 - r.d*vzf);
else
    Fn = 0;
end
Fx = -r.mu * Fn * tanh(vx / r.vs);
con.Jz = [1; r.L1*sin(a) + r.L2*sin(b); r.L2*sin(b)];
con.Jx = [0; r.L1*cos(a) + r.L2*cos(b) + r.rf; r.L2*cos(b) + r.rf];
con.Q = con.Jz*Fn + con.Jx*Fx;
con.Fn = Fn; con.Fx = Fx; con.slip = vx; con.pen = max(pen, 0);
end

function [R, rz, rq, con] = reduced(z, q, dz, dq, r)
% Equations in the free coordinates [z, q] after alpha = h(q):
%   R(1,:)*[zdd; qdd] = rz            (passive rail)
%   R(2,:)*[zdd; qdd] = tau_knee + rq (knee)
[a, h1, h2] = hip_map(q, r);
[M, c, g] = full_dynamics(a, q, h1*dq, dq, r);
T = [1 0; 0 h1; 0 1];
MT = M*T;
c = c + M(:,2)*h2*dq^2;
con = contact(z, q, dz, dq, r);
R = MT([1 3], :);
rz = con.Q(1) - c(1) - g(1);
rq = con.Q(3) - c(3) - g(3);
end

function [zdd, qdd, con] = forward_accel(z, q, dz, dq, tau, r, J_extra)
% J_extra: inertia rigidly geared to the knee (QDD reflected rotor inertia)
[R, rz, rq, con] = reduced(z, q, dz, dq, r);
if nargin > 6, R(2,2) = R(2,2) + J_extra; end
acc = R \ [rz; rq + tau];
zdd = acc(1); qdd = acc(2);
end

function tau = inverse_knee(z, q, dz, dq, qdd, r)
% knee acceleration prescribed, rail row solved for zdd
[R, rz, rq] = reduced(z, q, dz, dq, r);
zdd = (rz - R(1,2)*qdd) / R(1,1);
tau = R(2,:)*[zdd; qdd] - rq;
end

function [tau, qdd] = stance_torque(z, q, dz, dq, zdd_d, r)
% Rigid-foot inverse dynamics: the commanded body acceleration fixes qdd via
% z = z_foot + l(q); the torque uses the ground force the rigid model expects,
% so an impact is resisted only by inertia (no knowledge of the pad force).
zdd_d = max(zdd_d, -r.g);
[~, l1, l2] = leg_height(q, r);
qdd = (zdd_d - l2*dq^2) / l1;
[R, rz, rq, con] = reduced(z, q, dz, dq, r);
acc = [zdd_d; qdd];
cg_z = con.Q(1) - rz; cg_q = con.Q(3) - rq;
Fn = max(R(1,:)*acc + cg_z, 0);
Fx = -r.mu * Fn * tanh(con.slip / r.vs);
Qq = con.Jz(3)*Fn + con.Jx(3)*Fx;
tau = R(2,:)*acc + cg_q - Qq;
end

function [tau, qdd] = flight_torque(z, q, dz, dq, qr, wr, ar, r)
wn = 60;
qdd = ar + wn^2*(qr - q) + 2*wn*(wr - dq);
tau = inverse_knee(z, q, dz, dq, qdd, r);
end

function [p, v, a] = quintic(t, T, p0, v0, p1)
s = min(max(t, 0), T);
Mx = [0 0 0 0 0 1; 0 0 0 0 1 0; 0 0 0 2 0 0;
      T^5 T^4 T^3 T^2 T 1; 5*T^4 4*T^3 3*T^2 2*T 1 0; 20*T^3 12*T^2 6*T 2 0 0];
cf = Mx \ [p0; v0; 0; p1; 0; 0];
p = polyval(cf, s); v = polyval(polyder(cf), s); a = polyval(polyder(polyder(cf)), s);
if t > T, p = p1; v = 0; a = 0; end
end

function [tau, qdd] = control(t, s, phase, P, r, mp)
% tau: requested knee torque; qdd: knee acceleration the law expects
% (used by the actuators as an inertia feed-forward)
z = s(1); q = s(2); dz = s(3); dq = s(4); g0 = r.g;
switch phase
    case {'flight', 'lift', 'fall'}
        if isfield(P, 'swing')
            [qr, wr, ar] = quintic(t - P.t0, P.swing(1), P.swing(2), P.swing(3), P.swing(4));
        else
            qr = P.q_hold; wr = 0; ar = 0;
        end
        [tau, qdd] = flight_torque(z, q, dz, dq, qr, wr, ar, r);
        return
end
ramp = 1;
if P.ramp > 0, ramp = min(1, (t - P.t0)/P.ramp); end
switch phase
    case 'compress'      % constant deceleration that stops at z_stop
        gap = max(z - P.z_stop, 2e-3);
        a = min(dz^2/(2*gap), mp.max_accel);
    case 'thrust'        % constant acceleration to the take-off speed
        gap = max(P.z_to - z, 2e-3);
        a = min(max(P.v_to^2 - dz*abs(dz), 0)/(2*gap), mp.max_accel);
    case {'recover', 'hold'}
        wn = 2*pi*P.freq;
        a = wn^2*(P.z_hold - z) - 2*wn*dz;
end
[tau, qdd] = stance_torque(z, q, dz, dq, -g0 + ramp*(a + g0), r);
end

function ds = rhs(t, s, phase, P, r, mp)
[tau_req, qdd_ff] = control(t, s, phase, P, r, mp);
a = actuator(s, tau_req, qdd_ff, mp.act);
[zdd, qdd] = forward_accel(s(1), s(2), s(3), s(4), a.tau_knee, r, a.J_knee);
ds = [s(3); s(4); zdd; qdd; a.dx_extra];
end

%% ======================================================================
%% Actuators (Stage 2)
%% ======================================================================
function act = actuator_params(kind, k_spring)
% kind: 'ideal' (Stage 1), 'QDD' or 'SEA'. Motor: CubeMars AK70-9 V3 KV60.
% PUBLISHED values: cubemars.com product page (spec table). Others as marked.
act.kind = kind;
act.crouch_step = 0.02;
if strcmp(kind, 'ideal'), return; end
act.crouch_step = 0.05;      % crouch is quasi-static; stiff solver below
act.name = 'AK70-9 V3 KV60';
N = 9;              % PUBLISHED gear ratio
tau_pk = 29.2;      % PUBLISHED peak torque [Nm]
i_pk = 23.8;        % PUBLISHED peak current [A]
act.tau_rated = 8.5;% PUBLISHED rated (continuous) torque [Nm]
act.i_rated = 6.25; % PUBLISHED rated current [A]
act.tau_pk = tau_pk;
act.tbd = 0.8;      % PUBLISHED back-drive torque [Nm]
act.eta = 0.90;     % ASSUMED gearbox efficiency
act.N = N;
act.kt = (tau_pk + act.tbd) / (act.eta * N * i_pk);  % DERIVED, calibrated to the peak point
act.ke = act.kt / 1.5;                                % DERIVED (FOC peak-current convention)
act.R = 0.475 / 2;  % DERIVED from PUBLISHED 475 mOhm line-to-line
Jm = 866.307e-7;    % PUBLISHED rotor inertia 866.307 g cm^2
act.J = N^2 * Jm + 2e-5;            % reflected inertia + ASSUMED output inertia [kg m^2]
act.Imax = min(40, i_pk);           % CLIENT 40 A cap or motor peak, whichever is lower
act.vmax = 48 / sqrt(3);            % CLIENT 48 V bus, max phase voltage amplitude
act.wf = 0.05;                      % friction smoothing speed [rad/s]
act.k_eff = N * act.kt * act.eta;   % nominal output torque per amp
act.mass = 0.540 + 0.030;          % PUBLISHED module mass + ASSUMED 30 g mounting [kg]
if strcmp(kind, 'SEA')
    act.k = k_spring;               % spring stiffness [Nm/rad]
    act.bs = 0.02;                  % ASSUMED spring damping [Nm s/rad]
    act.dmax = 1.5 * tau_pk / k_spring;  % spring sized for 1.5 x motor peak torque
    wc = 2*pi*30;                   % torque-loop bandwidth target 30 Hz
    act.K = max(act.J*wc^2/act.k - 1, 0);
    wcl = sqrt((1 + act.K)*act.k/act.J);
    act.B = 2*0.7*act.J*wcl;        % damping ratio 0.7
    act.fcl = wcl/(2*pi);           % closed-loop torque bandwidth [Hz]
    % spring mass from strain energy, maraging steel planar spring (ASSUMED):
    % m = rho*E*tau^2/(eta_u*sigma^2*k), tau = 1.5 x peak, plus 70 g encoder/carrier
    rho = 8000; E = 190e9; sig = 900e6; eta_u = 0.15;
    act.m_spring = rho*E*(1.5*tau_pk)^2/(eta_u*sig^2*k_spring);
    act.mass = act.mass + act.m_spring + 0.070;
end
end

function x0 = actuator_init(s, r, act)
x0 = [];
if strcmp(act.kind, 'SEA')
    % spring pre-deflected to carry the static knee torque
    tau0 = inverse_knee(s(1), s(2), 0, 0, 0, r);
    x0 = [s(2) + tau0/act.k; 0];
end
end

function [i, v] = drive(i_cmd, w_m, act)
% current saturation by the current limit and by the bus voltage (back-EMF)
emf = act.ke * w_m;
lo = max(-act.Imax, (-act.vmax - emf)/act.R);
hi = min( act.Imax, ( act.vmax - emf)/act.R);
if lo > hi
    i = min(max(-emf/act.R, -act.Imax), act.Imax);
else
    i = min(max(i_cmd, lo), hi);
end
v = act.R*i + emf;
end

function tau = gear_out(i, w_out, act)
tau_em = act.N * act.kt * i;
tau = tau_em - (act.tbd + (1 - act.eta)*abs(tau_em)) * tanh(w_out/act.wf);
end

function a = actuator(s, tau_req, qdd_ff, act)
% Returns the torque the actuator applies to the knee (tau_knee), the inertia
% it adds rigidly to the knee (J_knee), extra state derivatives, current and
% gearbox-output speed.
a.J_knee = 0; a.dx_extra = zeros(0, 1); a.i = NaN; a.v = NaN; a.defl = NaN;
dq = s(4); a.w_out = dq;
switch act.kind
    case 'ideal'
        a.tau_knee = tau_req;
    case 'QDD'
        tau_cmd = tau_req + act.J*qdd_ff;              % reflected-inertia feed-forward
        [a.i, a.v] = drive(tau_cmd/act.k_eff, act.N*dq, act);
        a.tau_knee = gear_out(a.i, dq, act);
        a.J_knee = act.J;
    case 'SEA'
        q = s(2); x = s(5); dx = s(6);
        d = x - q;
        tau_s = act.k*d + act.bs*(dx - dq);
        if abs(d) > act.dmax                            % hard stop
            tau_s = tau_s + sign(d)*20*act.k*(abs(d) - act.dmax);
        end
        tau_cmd = tau_req + act.K*(tau_req - tau_s) - act.B*(dx - dq) + act.J*qdd_ff;
        [a.i, a.v] = drive(tau_cmd/act.k_eff, act.N*dx, act);
        tau_gear = gear_out(a.i, dx, act);
        a.defl = d;
        a.tau_knee = tau_s;
        a.w_out = dx;
        a.dx_extra = [dx; (tau_gear - tau_s)/act.J];
end
end

function [w, tau] = envelope(act)
% motoring torque-speed envelope at the gearbox output (current and voltage limits)
wnl = act.vmax / (act.ke*act.N);
w = linspace(0, wnl, 200);
I = min(act.Imax, (act.vmax - act.ke*act.N*w)/act.R);
tau = max(act.N*act.kt*I - (act.tbd + (1 - act.eta)*act.N*act.kt*I), 0);
end

%% ======================================================================
%% Scenarios
%% ======================================================================
function seg = run_segment(t0, t1, s0, phase, P, r, mp, evfun, max_step)
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', max_step);
if ~strcmp(mp.act.kind, 'ideal')
    opts = odeset(opts, 'RelTol', 1e-7, 'AbsTol', 1e-9);   % as in the Python Stage 2
end
if ~isempty(evfun)
    opts = odeset(opts, 'Events', @(t, s) evfun(t, s, P, r));
end
if strcmp(phase, 'hold') && ~strcmp(mp.act.kind, 'ideal')
    % Stage 2 crouch: gearbox friction near zero speed makes the
    % problem stiff, so use the stiff Rosenbrock solver (ode45 takes ~30x longer here)
    opts = odeset(opts, 'RelTol', 1e-5, 'AbsTol', 1e-7);
    [t, y] = ode23s(@(t, s) rhs(t, s, phase, P, r, mp), [t0 t1], s0, opts);
    te = [];
else
    [t, y, te] = ode45(@(t, s) rhs(t, s, phase, P, r, mp), [t0 t1], s0, opts);
end
seg = struct('phase', phase, 'P', P, 't', t, 'y', y, 'hit', ~isempty(te));
end

% ---- events: [value, isterminal, direction]
function [v, term, dir] = ev_touchdown(~, s, ~, r)
v = clearance(s(1), s(2), r); term = 1; dir = -1;
end
function [v, term, dir] = ev_bottom(~, s, ~, ~)
v = s(3) + 0.02; term = 1; dir = 1;      % descent has (almost) stopped
end
function [v, term, dir] = ev_apex(~, s, ~, ~)
v = s(3); term = 1; dir = -1;
end
function [v, term, dir] = ev_takeoff_height(~, s, P, ~)
v = s(1) - P.z_to; term = 1; dir = 1;
end

function s = standing_state(z, r)
eq = static_crouch(z, r);
s = [z; eq.q; 0; 0];
end

function eq = static_crouch(z, r)
% analytical static equilibrium on the compliant pad
delta = (r.m*r.g/r.k)^(2/3);
eq.q = knee_for_hip_height(z, r, delta);
a = hip_map(eq.q, r); b = a + eq.q;
Fn = r.m*r.g;
eq.tau_knee = r.g*r.A*sin(b) - r.L2*sin(b)*Fn;
end

function segs = simulate_drop(r, mp)
T = 1.5; hstep = 5e-4;
q_td = knee_for_hip_height(mp.touchdown_height, r);
s = [mp.touchdown_height + mp.drop_clearance; q_td; 0; 0];
s = [s; actuator_init(s, r, mp.act)];
P = struct('t0', 0, 'q_hold', q_td, 'ramp', 0);
segs = run_segment(0, T, s, 'flight', P, r, mp, @ev_touchdown, hstep);
if segs(end).hit
    t = segs(end).t(end); s = segs(end).y(end,:)';
    P = struct('t0', t, 'z_stop', mp.touchdown_height - mp.drop_stroke, 'ramp', mp.force_ramp);
    segs(end+1) = run_segment(t, T, s, 'compress', P, r, mp, @ev_bottom, hstep);
    t = segs(end).t(end); s = segs(end).y(end,:)';
    if t < T
        P = struct('t0', t, 'z_hold', mp.stand_height, 'freq', mp.recover_freq, 'ramp', 0);
        segs(end+1) = run_segment(t, T, s, 'recover', P, r, mp, [], hstep);
    end
end
end

function segs = simulate_hop(r, mp)
Tmax = 6; hstep = 5e-4;
z_td = mp.touchdown_height;
q_td = knee_for_hip_height(z_td, r);
z_bot = z_td - mp.hop_stroke;
s = standing_state(z_bot, r);
s = [s; actuator_init(s, r, mp.act)];
v_to = sqrt(2*r.g*mp.hop_apex_target)*1.05;
t = 0; n = 0; segs = [];
while n < mp.hop_count && t < Tmax
    ramp = 0; if t == 0, ramp = mp.force_ramp; end
    P = struct('t0', t, 'z_to', z_td, 'v_to', v_to, 'ramp', ramp);
    sg = run_segment(t, Tmax, s, 'thrust', P, r, mp, @ev_takeoff_height, hstep);
    segs = [segs, sg]; t = sg.t(end); s = sg.y(end,:)'; %#ok<AGROW>
    if ~sg.hit, break; end
    P = struct('t0', t, 'swing', [mp.swing_time, s(2), s(4), q_td], 'ramp', 0);
    sg = run_segment(t, Tmax, s, 'lift', P, r, mp, @ev_apex, hstep);
    segs = [segs, sg]; t = sg.t(end); s = sg.y(end,:)'; %#ok<AGROW>
    if ~sg.hit, break; end
    % apex reached: measure foot clearance and CoM rise since liftoff
    apex = clearance(s(1), s(2), r);
    pa = points(s(1), s(2), r);
    com_lo = NaN;
    for i = 1:numel(sg.t)
        if clearance(sg.y(i,1), sg.y(i,2), r) > 0
            pl = points(sg.y(i,1), sg.y(i,2), r); com_lo = pl.com(2); break
        end
    end
    rise = pa.com(2) - com_lo;
    n = n + 1;
    % hop-to-hop energy regulation on the binding metric
    err = min(apex - mp.hop_apex_target, rise - mp.hop_com_target);
    v_to = min(max(v_to - mp.apex_gain*err*r.g/max(v_to, 0.3), 0.3), 4.0);
    P = struct('t0', t, 'swing', [0.05, s(2), s(4), q_td], 'ramp', 0);
    sg = run_segment(t, Tmax, s, 'fall', P, r, mp, @ev_touchdown, hstep);
    segs = [segs, sg]; t = sg.t(end); s = sg.y(end,:)'; %#ok<AGROW>
    if ~sg.hit, break; end
    P = struct('t0', t, 'z_stop', z_bot, 'ramp', mp.force_ramp);
    sg = run_segment(t, Tmax, s, 'compress', P, r, mp, @ev_bottom, hstep);
    segs = [segs, sg]; t = sg.t(end); s = sg.y(end,:)'; %#ok<AGROW>
    if ~sg.hit, break; end
end
end

function segs = simulate_crouch(r, mp)
s = standing_state(mp.crouch_height, r);
s = [s; actuator_init(s, r, mp.act)];
P = struct('t0', 0, 'z_hold', mp.crouch_height, 'freq', mp.hold_freq, 'ramp', 0);
segs = run_segment(0, mp.crouch_duration, s, 'hold', P, r, mp, [], mp.act.crouch_step);
end

%% ======================================================================
%% Outputs
%% ======================================================================
function o = outputs(segs, r, mp)
% Samples every solver point. tau = requested knee torque, tau_act = torque
% the actuator applies to the knee, flange = torque carried by the gearbox
% output (QDD: tau_act minus the reflected-rotor inertial torque; SEA: spring
% torque), w_out = gearbox output speed, i/v = phase current and voltage.
act = mp.act;
n = sum(arrayfun(@(g) numel(g.t), segs));
[t, z, q, dz, dq, tau, tau_act, flange, w_out, cur, volt, defl, Fn] = deal(zeros(n, 1));
j = 0;
for k = 1:numel(segs)
    sg = segs(k);
    for i = 1:numel(sg.t)
        s = sg.y(i,:)'; j = j + 1;
        [tk, qff] = control(sg.t(i), s, sg.phase, sg.P, r, mp);
        a = actuator(s, tk, qff, act);
        [~, qdd, c] = forward_accel(s(1), s(2), s(3), s(4), a.tau_knee, r, a.J_knee);
        t(j) = sg.t(i); z(j) = s(1); q(j) = s(2); dz(j) = s(3); dq(j) = s(4);
        tau(j) = tk; tau_act(j) = a.tau_knee; w_out(j) = a.w_out; cur(j) = a.i; volt(j) = a.v;
        defl(j) = a.defl; Fn(j) = c.Fn;
        flange(j) = a.tau_knee - a.J_knee*qdd;
    end
end
[t, iu] = unique(t, 'last');
o = struct('t', t, 'z', z(iu), 'q', q(iu), 'dz', dz(iu), 'dq', dq(iu), 'tau', tau(iu), ...
           'tau_act', tau_act(iu), 'flange', flange(iu), 'w_out', w_out(iu), 'i', cur(iu), ...
           'v', volt(iu), 'defl', defl(iu), 'Fn', Fn(iu));
end

function v = rms_t(t, x)
% time-weighted RMS (solver steps are not uniform)
v = sqrt(trapz(t, x.^2) / (t(end) - t(1)));
end

function [apex, rise, t_to] = hop_flights(o)
% complete flights after the first sample: foot apex, CoM rise since liftoff, takeoff time
r = robot_params();
c = arrayfun(@(i) clearance(o.z(i), o.q(i), r), 1:numel(o.t))';
air = c > 0; e = find(diff(air) ~= 0);
apex = []; rise = []; t_to = [];
for k = 1:numel(e)-1
    a = e(k) + 1; b = e(k+1);
    if ~air(a) || max(c(a:b)) < 0.002, continue; end
    [cm, i] = max(c(a:b)); i = a + i - 1;
    p0 = points(o.z(a), o.q(a), r); p1 = points(o.z(i), o.q(i), r);
    apex(end+1) = cm; rise(end+1) = p1.com(2) - p0.com(2); t_to(end+1) = o.t(a); %#ok<AGROW>
end
end
