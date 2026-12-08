"""Plots (Plotly) and animations (Matplotlib -> GIF) built only from simulated data."""
import io
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

from physics import points

COLORS = dict(ref='#555555', QDD='#1f77b4', SEA='#d62728', Ideal='#2ca02c', alt='#9467bd')
PHASE_COLORS = {'flight': '#eeeeee', 'lift': '#e8f0ff', 'fall': '#eeeeee', 'compress': '#ffe9e0',
                'thrust': '#e6ffe6', 'recover': '#fff8d8', 'hold': '#f5f5f5', 'legacy': '#ffffff'}


def _layout(fig, title, height=380):
    fig.update_layout(title=title, height=height, template='plotly_white', margin=dict(l=60, r=20, t=50, b=45),
                      legend=dict(orientation='h', y=-0.2))
    return fig


def line(df, x, ys, title, ylab, xlab='Time [s]', names=None, dash=None):
    fig = go.Figure()
    for k, y in enumerate(ys):
        fig.add_trace(go.Scatter(x=df[x], y=df[y], mode='lines', name=(names or ys)[k],
                                 line=dict(dash=(dash or [None] * len(ys))[k])))
    fig.update_xaxes(title=xlab); fig.update_yaxes(title=ylab)
    return _layout(fig, title)


def stage1_figures(df, title_prefix=''):
    """The 11 Stage 1 plots of brief section 24 for one test."""
    t = df.time
    figs = {}
    figs['position'] = line(df, 'time', ['hip_z', 'foot_clearance', 'com_z'], f'{title_prefix}Hip height, foot clearance and CoM', 'Height [m]',
                            names=['Hip height', 'Foot clearance (lowest point)', 'System CoM'])
    figs['knee_angle'] = line(df, 'time', ['knee_q'], f'{title_prefix}Knee angle q (relative, flexion negative)', 'Angle [rad]', names=['q'])
    figs['knee_velocity'] = line(df, 'time', ['knee_w'], f'{title_prefix}Knee angular velocity', 'Velocity [rad/s]', names=['dq/dt'])
    figs['knee_accel'] = line(df, 'time', ['knee_acc'], f'{title_prefix}Knee angular acceleration', 'Acceleration [rad/s²]', names=['d²q/dt²'])
    figs['knee_torque'] = line(df, 'time', ['knee_torque'], f'{title_prefix}Required knee torque (ideal source)', 'Torque [Nm]', names=['τ knee'])
    figs['grf'] = line(df, 'time', ['normal_force', 'tangential_force'], f'{title_prefix}Ground reaction force', 'Force [N]',
                       names=['Normal Fn', 'Tangential Fx'])
    figs['knee_reaction'] = line(df, 'time', ['knee_reaction_x', 'knee_reaction_z'], f'{title_prefix}Knee joint reaction force on shank', 'Force [N]',
                                 names=['x component', 'z component'])
    figs['power'] = line(df, 'time', ['knee_power', 'hip_power'], f'{title_prefix}Mechanical power (positive = motoring)', 'Power [W]',
                         names=['Knee τ·dq/dt', 'Ideal hip'])
    tt = t.to_numpy(); P = df.knee_power.to_numpy()
    dt = np.diff(tt, prepend=tt[0])
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=t, y=np.cumsum(np.maximum(P, 0) * dt), name='Positive work (motoring)'))
    fig.add_trace(go.Scatter(x=t, y=-np.cumsum(np.maximum(-P, 0) * dt), name='Negative work (absorbed)'))
    fig.update_xaxes(title='Time [s]'); fig.update_yaxes(title='Work [J]')
    figs['work'] = _layout(fig, f'{title_prefix}Cumulative knee work')
    E = (df.kinetic_energy + df.potential_energy).to_numpy()
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=t, y=df.kinetic_energy, name='Kinetic'))
    fig.add_trace(go.Scatter(x=t, y=df.potential_energy - df.potential_energy.iloc[0], name='Potential (relative to start)'))
    fig.add_trace(go.Scatter(x=t, y=E - E[0], name='Total change'))
    fig.add_trace(go.Scatter(x=t, y=np.cumsum((df.knee_power + df.hip_power).to_numpy() * dt), name='Actuator work in', line=dict(dash='dot')))
    fig.update_xaxes(title='Time [s]'); fig.update_yaxes(title='Energy [J]')
    figs['energy'] = _layout(fig, f'{title_prefix}Mechanical energy balance')
    figs['torque_speed'] = torque_speed(df, f'{title_prefix}Four-quadrant torque-speed operating points')
    return figs


def torque_speed(df, title, capability=None):
    fig = go.Figure()
    w, tau = df.knee_w.to_numpy(), df.knee_torque.to_numpy()
    P = w * tau
    fig.add_trace(go.Scatter(x=w[P >= 0], y=tau[P >= 0], mode='markers', marker=dict(size=4, color='#d62728'), name='Motoring (P > 0)'))
    fig.add_trace(go.Scatter(x=w[P < 0], y=tau[P < 0], mode='markers', marker=dict(size=4, color='#1f77b4'), name='Braking (P < 0)'))
    if capability is not None:
        for name, (ww, tt) in capability.items():
            fig.add_trace(go.Scatter(x=ww, y=tt, mode='lines', name=name))
    fig.add_hline(y=0, line_color='#999'); fig.add_vline(x=0, line_color='#999')
    fig.update_xaxes(title='Knee speed dq/dt [rad/s]'); fig.update_yaxes(title='Knee torque [Nm]')
    return _layout(fig, title, 420)


def envelope_plot(env, capability=None):
    fig = go.Figure()
    for c, col in zip(['drop', 'hop', 'crouch'], ['#ff7f0e', '#2ca02c', '#8c564b']):
        d = env[env.case == c]
        fig.add_trace(go.Scatter(x=d.knee_w, y=d.knee_torque, mode='markers', marker=dict(size=4, color=col), name=c))
    if capability:
        for name, (ww, tt) in capability.items():
            fig.add_trace(go.Scatter(x=ww, y=tt, mode='lines', name=name))
    fig.add_hline(y=0, line_color='#999'); fig.add_vline(x=0, line_color='#999')
    fig.update_xaxes(title='Knee speed [rad/s]'); fig.update_yaxes(title='Knee torque [Nm]')
    return _layout(fig, 'Combined Stage 1 operating envelope (accepted duty cycles)', 460)


def capability_curve(p, label):
    """Output torque available vs output speed (all four quadrants), from the current and
    voltage limits of the adopted electrical model, including transmission friction."""
    w = np.linspace(-1.2 * p['no_load_speed_model'], 1.2 * p['no_load_speed_model'], 241)
    vmax = p['voltage'] / np.sqrt(3)
    up, lo = [], []
    for wi in w:
        wm = p['ratio'] * wi
        imax = min(p['current_limit'], max((vmax - p['ke'] * wm) / p['resistance'], -p['current_limit']))
        imin = max(-p['current_limit'], min((-vmax - p['ke'] * wm) / p['resistance'], p['current_limit']))
        f = lambda i: p['ratio'] * p['kt'] * i - (p['backdrive'] + (1 - p['gear_efficiency']) * abs(p['ratio'] * p['kt'] * i)) * np.tanh(wi / p['friction_speed'])
        up.append(f(imax)); lo.append(f(imin))
    return {f'{label} max': (w, np.array(up)), f'{label} min': (w, np.array(lo))}


def compare_figures(results, ref=None):
    """Side-by-side Stage 2 plots. results: {label: df}."""
    figs = {}
    spec = [('knee_q', 'Knee angle', 'rad'), ('hip_z', 'Hip height', 'm'), ('knee_torque', 'Actual knee torque', 'Nm'),
            ('knee_torque_desired', 'Requested knee torque', 'Nm'), ('normal_force', 'Ground reaction force', 'N'),
            ('motor_torque', 'Motor electromagnetic torque', 'Nm'), ('motor_speed', 'Motor angular velocity', 'rad/s'),
            ('phase_current', 'Phase current (q-axis peak)', 'A'), ('phase_voltage', 'Required q-axis voltage', 'V'),
            ('electrical_power', 'Electrical power (dq)', 'W'), ('copper_loss', 'Copper loss', 'W'),
            ('spring_deflection', 'SEA spring deflection', 'rad'), ('spring_torque', 'SEA spring torque', 'Nm'),
            ('spring_energy', 'SEA stored elastic energy', 'J'), ('foot_clearance', 'Foot clearance', 'm')]
    for col, title, unit in spec:
        fig = go.Figure()
        if ref is not None and col in ('knee_q', 'hip_z', 'knee_torque', 'normal_force', 'foot_clearance'):
            fig.add_trace(go.Scatter(x=ref.time, y=ref[col], name='Stage 1 ideal reference', line=dict(color=COLORS['ref'], dash='dash')))
        for k, (lab, df) in enumerate(results.items()):
            if col in df and np.isfinite(df[col]).any():
                fig.add_trace(go.Scatter(x=df.time, y=df[col], name=lab))
        fig.update_xaxes(title='Time [s]'); fig.update_yaxes(title=f'{title} [{unit}]')
        figs[col] = _layout(fig, title)
    fig = go.Figure()
    for lab, df in results.items():
        dt = np.diff(df.time.to_numpy(), prepend=df.time.iloc[0])
        fig.add_trace(go.Scatter(x=df.time, y=np.cumsum(df.copper_loss * dt), name=f'{lab} copper'))
        fig.add_trace(go.Scatter(x=df.time, y=np.cumsum(df.electrical_power * dt), name=f'{lab} net electrical', line=dict(dash='dot')))
    fig.update_xaxes(title='Time [s]'); fig.update_yaxes(title='Energy [J]')
    figs['energy'] = _layout(fig, 'Cumulative electrical and copper energy')
    return figs


# ----------------------------------------------------------------------------- animation

def animate(dfs, r, title='', fps=25, playback=0.25, max_frames=160, labels=None, mark_torque=True):
    """GIF animation of one or more simulations side by side (synchronised in time).

    dfs: list of DataFrames with time, hip_z, knee_q, normal_force and knee_torque columns.
    playback: real-time factor (0.25 = 4x slow motion); shown on the frames.
    Returns GIF bytes.
    """
    labels = labels or [''] * len(dfs)
    T = min(df.time.iloc[-1] for df in dfs)
    n = int(min(max_frames, T / playback * fps))
    times = np.linspace(0, T, max(n, 2))
    fig, axes = plt.subplots(1, len(dfs), figsize=(3.6 * len(dfs), 4.6), squeeze=False)
    artists = []
    for ax, df, lab in zip(axes[0], dfs, labels):
        ax.set_aspect('equal'); ax.set_xlim(-0.3, 0.3)
        ax.set_ylim(-0.03, max(0.7, df.hip_z.max() + 0.08))
        ax.axhline(0, color='k', lw=1.5); ax.fill_between([-0.3, 0.3], -0.03, 0, color='#ddd')
        ax.plot([0, 0], [0, 1], color='#bbb', lw=6, alpha=0.5, zorder=0)  # rail
        body = plt.Rectangle((-0.05, 0), 0.1, 0.05, color='#444')
        ax.add_patch(body)
        thigh, = ax.plot([], [], '-', lw=5, color='#1f77b4')
        shank, = ax.plot([], [], '-', lw=4, color='#ff7f0e')
        joints, = ax.plot([], [], 'o', color='k', ms=5)
        com, = ax.plot([], [], 'x', color='m', ms=8, mew=2)
        foot = plt.Circle((0, 0), r.foot_radius, color='#2ca02c')
        ax.add_patch(foot)
        grf = ax.annotate('', xy=(0, 0), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color='r', lw=2))
        txt = ax.text(-0.29, ax.get_ylim()[1] - 0.02, '', va='top', fontsize=7, family='monospace')
        ax.set_title(lab, fontsize=9); ax.set_xlabel('x [m]'); ax.set_ylabel('z [m]')
        artists.append((df, body, thigh, shank, joints, com, foot, grf, txt))
    fig.suptitle(f'{title}  (playback {playback:g}x real time)', fontsize=9)

    def frame(k):
        out = []
        t = times[k]
        for df, body, thigh, shank, joints, com, foot, grf, txt in artists:
            i = min(np.searchsorted(df.time.to_numpy(), t), len(df) - 1)
            row = df.iloc[i]
            p = points(row.hip_z, row.knee_q, r)
            body.set_xy((-0.05, row.hip_z)); thigh.set_data([p['hip'][0], p['knee'][0]], [p['hip'][1], p['knee'][1]])
            shank.set_data([p['knee'][0], p['foot'][0]], [p['knee'][1], p['foot'][1]])
            joints.set_data([p['hip'][0], p['knee'][0]], [p['hip'][1], p['knee'][1]])
            com.set_data([p['com'][0]], [p['com'][1]])
            foot.center = p['foot']
            Fn = row.normal_force
            c = p['contact']
            grf.xy = (c[0], c[1] + Fn / 1500.0); grf.set_position((c[0], c[1]))
            grf.set_visible(Fn > 0.5)
            tau = row.knee_torque
            state = 'CONTACT' if Fn > 0 else 'flight'
            txt.set_text(f't={t:5.3f}s {state}\nFn={Fn:6.1f} N\nτk={tau:6.1f} Nm\nz={row.hip_z:5.3f} m')
            out += [body, thigh, shank, joints, com, foot, grf, txt]
        return out
    anim = FuncAnimation(fig, frame, frames=len(times), blit=False)
    buf = io.BytesIO()
    import tempfile, os
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'a.gif')
        anim.save(path, writer=PillowWriter(fps=fps))
        data = open(path, 'rb').read()
    plt.close(fig)
    return data


def robot_schematic(r, z=0.30):
    """Static annotated schematic used on the overview/model pages."""
    from physics import knee_for_hip_height
    q = knee_for_hip_height(z, r)
    p = points(z, q, r)
    fig, ax = plt.subplots(figsize=(4, 4.6))
    ax.set_aspect('equal'); ax.set_xlim(-0.25, 0.25); ax.set_ylim(-0.03, 0.42)
    ax.axhline(0, color='k'); ax.plot([0, 0], [0, 0.42], color='#bbb', lw=8, alpha=0.5)
    ax.add_patch(plt.Rectangle((-0.06, z), 0.12, 0.06, color='#444'))
    ax.plot([p['hip'][0], p['knee'][0]], [p['hip'][1], p['knee'][1]], lw=6, color='#1f77b4', label='thigh L1 = 0.22 m')
    ax.plot([p['knee'][0], p['foot'][0]], [p['knee'][1], p['foot'][1]], lw=5, color='#ff7f0e', label='shank L2 = 0.22 m')
    ax.add_patch(plt.Circle(p['foot'], r.foot_radius, color='#2ca02c'))
    for k in ['thigh_com', 'shank_com', 'com']:
        ax.plot(*p[k], 'x', ms=8, mew=2, color='m' if k == 'com' else 'k')
    ax.annotate('body 3.0 kg on vertical rail', (0.065, z + 0.03), fontsize=7)
    ax.annotate('hip (ideal actuator)', p['hip'] + np.array([0.01, -0.02]), fontsize=7)
    ax.annotate('knee (actuator at hip, 1:1 linkage)', p['knee'] + np.array([0.01, 0.0]), fontsize=7)
    ax.annotate('foot sphere r = 0.02 m', p['foot'] + np.array([0.025, -0.01]), fontsize=7)
    ax.set_xlabel('x [m]'); ax.set_ylabel('z [m]'); ax.legend(fontsize=7, loc='upper left')
    ax.set_title(f'Leg at hip height {z:.2f} m ({r.hip_mode})', fontsize=9)
    fig.tight_layout()
    return fig
