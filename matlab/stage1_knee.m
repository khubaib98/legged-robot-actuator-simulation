function results = stage1_knee(make_gifs)
%STAGE1_KNEE  Stage 1 (actuator-independent) knee requirements for the
%rail-constrained single leg: drop, continuous hops and 60 s crouch.
%
%   results = stage1_knee        solves the three cases, plots knee torque,
%                                knee speed and ground reaction force, and
%                                plays an animation of each case.
%   results = stage1_knee(true)  also writes the animations to GIF files
%                                (stage1_drop.gif, stage1_hop.gif, stage1_crouch.gif).
%
%   The knee is an ideal torque source (no motor, gearbox or spring). The
%   hip is an ideal actuator that keeps the foot rolling under the hip.
%   Ground contact is a compliant Hunt-Crossley sphere-on-plane model.
%
%   Model summary
%     Coordinates u = [z, alpha, q]: hip height, thigh angle from the
%     downward vertical, relative knee angle (q < 0 = flexed). beta = alpha+q.
%     Hip posture law alpha = h(q) from the rolling constraint
%         L1 sin(alpha) + L2 sin(beta) + rf*beta = 0.
%     Lagrange equations  M(u) u'' + c(u,u') + g(u) = [0; tau_hip; tau_knee] + J'F
%     reduced to the two free coordinates [z, q].
%     The knee torque in each phase comes from inverse dynamics of a simple
%     motion law:
%       flight   : hold the touchdown knee posture
%       compress : constant deceleration that stops the body 0.12 m (drop)
%                  or 0.08 m (hop) below touchdown
%       thrust   : constant acceleration to the take-off speed (hop)
%       recover / hold : critically damped return to a set hip height
%
%   Written for MATLAB R2019b or later (also runs in GNU Octave 8+).
%   Mirrors the Python model in the repository (physics.py, inverse_dynamics.py).

if nargin < 1, make_gifs = false; end

r = robot_params();
mp = motion_params();

fprintf('Stage 1: solving drop...\n');   drop   = simulate_drop(r, mp);
fprintf('Stage 1: solving hops...\n');   hop    = simulate_hop(r, mp);
fprintf('Stage 1: solving crouch...\n'); crouch = simulate_crouch(r, mp);

cases = {drop, hop, crouch};
names = {'Drop from 0.30 m', 'Continuous hops', 'Crouch at 0.18 m for 60 s'};
for k = 1:3
    cases{k} = outputs(cases{k}, r);
end
results = struct('drop', cases{1}, 'hop', cases{2}, 'crouch', cases{3});

% ---------------------------------------------------------------- summary
fprintf('\n%-28s %12s %12s %12s\n', 'Case', 'peak tau', 'peak |w|', 'peak GRF');
fprintf('%-28s %12s %12s %12s\n', '', '[Nm]', '[rad/s]', '[N]');
for k = 1:3
    o = cases{k};
    fprintf('%-28s %12.2f %12.2f %12.1f\n', names{k}, max(abs(o.tau)), max(abs(o.dq)), max(o.Fn));
end
fprintf('Crouch static knee torque (analytical): %.2f Nm\n', abs(static_crouch(mp.crouch_height, r).tau_knee));
[apex, rise] = hop_flights(cases{2});
fprintf('Hops: %d flights, foot apex [m]: %s\n', numel(apex), mat2str(round(apex*1000)/1000));
fprintf('      CoM rise after liftoff [m]:  %s\n', mat2str(round(rise*1000)/1000));

% ---------------------------------------------------------------- plots
qty   = {'tau', 'dq', 'Fn'};
ylab  = {'Knee torque [Nm]', 'Knee angular velocity [rad/s]', 'Ground reaction force [N]'};
ttl   = {'Required knee torque', 'Knee angular velocity', 'Vertical ground reaction force'};
for j = 1:3
    figure('Name', ttl{j}, 'Color', 'w');
    for k = 1:3
        o = cases{k};
        subplot(3, 1, k);
        plot(o.t, o.(qty{j}), 'LineWidth', 1.2); grid on;
        ylabel(ylab{j}); title(sprintf('%s: %s', ttl{j}, names{k}));
        if k == 3, xlim([0 2]); end   % crouch is static after the first second
        if k == 3, xlabel('Time [s]  (crouch: first 2 s of 60 s shown)'); end
    end
end

% ---------------------------------------------------------------- animations
gifnames = {'stage1_drop.gif', 'stage1_hop.gif', 'stage1_crouch.gif'};
speed = [0.25, 0.5, 6];          % playback speed (slow motion for impacts)
for k = 1:3
    out = '';
    if make_gifs, out = gifnames{k}; end
    animate_case(cases{k}, r, names{k}, speed(k), out);
end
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

function [zdd, qdd, con] = forward_accel(z, q, dz, dq, tau, r)
[R, rz, rq, con] = reduced(z, q, dz, dq, r);
acc = R \ [rz; rq + tau];
zdd = acc(1); qdd = acc(2);
end

function tau = inverse_knee(z, q, dz, dq, qdd, r)
% knee acceleration prescribed, rail row solved for zdd
[R, rz, rq] = reduced(z, q, dz, dq, r);
zdd = (rz - R(1,2)*qdd) / R(1,1);
tau = R(2,:)*[zdd; qdd] - rq;
end

function tau = stance_torque(z, q, dz, dq, zdd_d, r)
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

function tau = flight_torque(z, q, dz, dq, qr, wr, ar, r)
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

function tau = control(t, s, phase, P, r, mp)
z = s(1); q = s(2); dz = s(3); dq = s(4); g0 = r.g;
switch phase
    case {'flight', 'lift', 'fall'}
        if isfield(P, 'swing')
            [qr, wr, ar] = quintic(t - P.t0, P.swing(1), P.swing(2), P.swing(3), P.swing(4));
        else
            qr = P.q_hold; wr = 0; ar = 0;
        end
        tau = flight_torque(z, q, dz, dq, qr, wr, ar, r);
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
tau = stance_torque(z, q, dz, dq, -g0 + ramp*(a + g0), r);
end

function ds = rhs(t, s, phase, P, r, mp)
tau = control(t, s, phase, P, r, mp);
[zdd, qdd] = forward_accel(s(1), s(2), s(3), s(4), tau, r);
ds = [s(3); s(4); zdd; qdd];
end

%% ======================================================================
%% Scenarios
%% ======================================================================
function seg = run_segment(t0, t1, s0, phase, P, r, mp, evfun, max_step)
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', max_step);
if ~isempty(evfun)
    opts = odeset(opts, 'Events', @(t, s) evfun(t, s, P, r));
end
[t, y, te] = ode45(@(t, s) rhs(t, s, phase, P, r, mp), [t0 t1], s0, opts);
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
P = struct('t0', 0, 'z_hold', mp.crouch_height, 'freq', mp.hold_freq, 'ramp', 0);
segs = run_segment(0, mp.crouch_duration, s, 'hold', P, r, mp, [], 0.02);
end

%% ======================================================================
%% Outputs
%% ======================================================================
function o = outputs(segs, r)
mp = motion_params();
t = []; z = []; q = []; dz = []; dq = []; tau = []; Fn = [];
for k = 1:numel(segs)
    sg = segs(k);
    for i = 1:numel(sg.t)
        s = sg.y(i,:)';
        tk = control(sg.t(i), s, sg.phase, sg.P, r, mp);
        c = contact(s(1), s(2), s(3), s(4), r);
        t(end+1) = sg.t(i); z(end+1) = s(1); q(end+1) = s(2); %#ok<AGROW>
        dz(end+1) = s(3); dq(end+1) = s(4); tau(end+1) = tk; Fn(end+1) = c.Fn; %#ok<AGROW>
    end
end
[t, iu] = unique(t, 'last');
o = struct('t', t(:), 'z', z(iu)', 'q', q(iu)', 'dz', dz(iu)', 'dq', dq(iu)', ...
           'tau', tau(iu)', 'Fn', Fn(iu)');
end

function [apex, rise] = hop_flights(o)
r = robot_params();
c = arrayfun(@(i) clearance(o.z(i), o.q(i), r), 1:numel(o.t))';
air = c > 0; e = find(diff(air) ~= 0);
apex = []; rise = [];
for k = 1:numel(e)-1
    a = e(k) + 1; b = e(k+1);
    if ~air(a) || max(c(a:b)) < 0.002, continue; end
    [cm, i] = max(c(a:b)); i = a + i - 1;
    p0 = points(o.z(a), o.q(a), r); p1 = points(o.z(i), o.q(i), r);
    apex(end+1) = cm; rise(end+1) = p1.com(2) - p0.com(2); %#ok<AGROW>
end
end

function animate_case(o, r, name, speed, gifname)
fps = 25;
tf = o.t(1):speed/fps:o.t(end);
if numel(tf) > 400, tf = linspace(o.t(1), o.t(end), 400); end
fig = figure('Name', ['Animation: ' name], 'Color', 'w');
first = true;
for tk = tf
    z = interp1(o.t, o.z, tk); q = interp1(o.t, o.q, tk);
    Fn = interp1(o.t, o.Fn, tk); tau = interp1(o.t, o.tau, tk);
    p = points(z, q, r);
    clf(fig); hold on; axis equal; axis([-0.25 0.25 -0.03 0.70]); box on;
    fill([-0.25 0.25 0.25 -0.25], [-0.03 -0.03 0 0], [0.75 0.75 0.75], 'EdgeColor', 'none');
    plot([-0.06 -0.06], [0 0.70], 'Color', [0.6 0.6 0.6], 'LineWidth', 1);   % rail
    rectangle('Position', [-0.06 z-0.02 0.12 0.06], 'FaceColor', [0.30 0.45 0.70], 'EdgeColor', 'k');
    plot([p.hip(1) p.knee(1)], [p.hip(2) p.knee(2)], 'k-', 'LineWidth', 5);
    plot([p.knee(1) p.foot(1)], [p.knee(2) p.foot(2)], '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 4);
    plot(p.knee(1), p.knee(2), 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
    th = linspace(0, 2*pi, 40);
    fill(p.foot(1) + r.rf*cos(th), p.foot(2) + r.rf*sin(th), [0.2 0.2 0.2]);
    if Fn > 1
        L = Fn/1000;                                  % 0.1 m of arrow per 100 N
        xa = p.foot(1) + 0.04;                        % drawn beside the foot
        plot([xa xa], [0 L], 'Color', [0 0.6 0], 'LineWidth', 2.5);
        fill(xa + [-0.008 0.008 0], L + [-0.015 -0.015 0], [0 0.6 0], 'EdgeColor', 'none');
    end
    title(sprintf('%s   t = %.3f s', name, tk));
    text(-0.24, 0.66, sprintf('knee torque %6.1f Nm', tau));
    text(-0.24, 0.62, sprintf('GRF %6.0f N  (green arrow)', Fn));
    text(-0.24, 0.58, sprintf('hip height %5.3f m', z));
    text(-0.24, 0.54, sprintf('playback %.2gx', speed));
    drawnow;
    if ~isempty(gifname)
        rgb = frame2im(getframe(fig));
        try
            [im, map] = rgb2ind(rgb, 256);   % MATLAB
        catch
            [im, map] = rgb2ind(rgb);        % GNU Octave
        end
        if first
            imwrite(im, map, gifname, 'gif', 'LoopCount', Inf, 'DelayTime', 1/fps);
            first = false;
        else
            imwrite(im, map, gifname, 'gif', 'WriteMode', 'append', 'DelayTime', 1/fps);
        end
    else
        pause(1/fps);
    end
end
end
