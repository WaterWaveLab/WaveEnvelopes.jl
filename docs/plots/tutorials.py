# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Render each moving experiment and its printed views from the same samples."""
from pathlib import Path
import sys

from anim_helper import fig_to_rgb, save_gif
from style import curve, docs, hs, np, plt, save


def data(name):
    return np.loadtxt(Path(sys.argv[1]) / (name + '.csv'), delimiter=',')


def checked(fig, key):
    problems = hs.check_overlaps(fig)
    if problems:
        raise ValueError(f'{key} {problems}')


def drawing(fig, key, description):
    checked(fig, key)
    save(fig, key, description)


def line(ax, x, y, index, label=None, **kwargs):
    style = hs.series(index) | {'marker': None}
    return ax.plot(x, y, label=label, **style, **kwargs)[0]


def legend(fig, axes, **kwargs):
    handles = [h for ax in axes for h in ax.get_legend_handles_labels()[0]]
    fig.legend(handles=handles, ncol=len(handles), fontsize=9.4,
               handlelength=2, columnspacing=1.2, **kwargs)


def colorbar(fig, image, axes, ticks, label):
    bar = fig.colorbar(image, ax=axes, ticks=ticks, pad=.04, aspect=22)
    bar.outline.set_visible(False)
    bar.set_label(label)


def breathers():
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.54), sharey=True)
    times = data('times')
    for ax, name, title in zip(axes, ['periodic', 'isolated'],
                               ['Akhmediev train', 'Peregrine pulse']):
        x, *values = data(name).T
        image = ax.pcolormesh(x, times, values, shading='nearest', rasterized=True,
                              cmap='cavity', vmin=0, vmax=3)
        ax.set(title=title, xlabel='Position  $x$', xlim=(-6, 6), ylim=(-2, 2),
               xticks=[-4, 0, 4], yticks=[-2, -1, 0, 1, 2])
    axes[0].set_ylabel('Time  $t$')
    colorbar(fig, image, axes, [0, 1, 2, 3], 'Modulus  $|ψ|$')
    drawing(fig, 'tut_breathers',
            'The periodic wave has three visible peaks at time zero. The isolated pulse '
            'has one peak of height three on the same unit background.')


def cutoff():
    x, original, short, raised = data('cutoff').T[:, :121]
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.56))
    line(axes[0], x, original, 0, 'Input')
    axes[0].fill_between(x, original, color=hs.TEAL, alpha=.13, lw=0)
    line(axes[1], x, 100*(short-original), 1, 'Modes 1 to 79')
    curve(axes[1], 2, x, 100*(raised-original), 'Modes 1 to 120', every=(4, 12))
    axes[0].set(title='Prescribed surface', ylabel='Elevation  (m)', ylim=(-.7, .74))
    axes[1].set(title='Reconstruction minus input', ylabel='Difference  (cm)', ylim=(-5, 5))
    for ax in axes:
        ax.set(xlabel='Position  (m)', xlim=(0, 200), xticks=[0, 50, 100, 150, 200])
    legend(fig, axes, loc='outside upper center')
    drawing(fig, 'tut_cutoff',
            'The first 200 metres of the initial surface contain a short ripple. '
            'The 79-mode reconstruction loses it and the 120-mode reconstruction recovers it.')


def basin():
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.28), sharey=True)
    L, W = data('basin_extent')
    for ax, moment, title in zip(axes, ['start', 'end'], ['Initially', 'After 1000 s']):
        field = (data('basin_' + moment).T - .1)*1e6
        # Centred cells about the periodic nodes, including the far edges.
        x = np.linspace(0, L, field.shape[1]+1)
        y = np.linspace(0, W, field.shape[0]+1)
        image = ax.pcolormesh(x, y, np.pad(field, ((0, 1), (0, 1)), mode='wrap'),
                              cmap='cavity_diverging', vmin=-6, vmax=6,
                              shading='nearest', rasterized=True)
        ax.set(aspect='equal', xlim=(0, L), ylim=(0, W), title=title,
               xlabel='Along  $x$  (m)', xticks=[0, 20, 40, 60], yticks=[0, 25, 50, 75, 100])
    axes[0].set_ylabel('Across  $y$  (m)')
    colorbar(fig, image, axes, [-6, -3, 0, 3, 6], 'Modulus change from 0.1 m  (µm)')
    drawing(fig, 'tut_oblique',
            'The oblique modulation grows from two to about 5.56 micrometres. '
            'Both maps measure departures from the same uniform amplitude.')


def crossing():
    fig, (sea, sweep) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.02))
    grid = data('crossing')
    x = grid[:, 0]
    image = sea.pcolormesh(x, x, 100*grid[:, 1:].T, cmap='cavity_diverging',
                           rasterized=True, vmin=-22, vmax=22, shading='nearest')
    sea.set(aspect='equal', xlim=(0, 25), ylim=(0, 25), xticks=[0, 10, 20],
            yticks=[0, 10, 20], xlabel='Bisector  $x$  (m)', ylabel='Across  $y$  (m)',
            title='Trains crossing at 60°')
    bar = fig.colorbar(image, ax=sea, orientation='horizontal', aspect=23,
                       pad=.08, fraction=.07, ticks=[-20, -10, 0, 10, 20])
    bar.outline.set_visible(False)
    bar.set_label('Elevation  (cm)')
    angle, dispersion, coupling = data('angles').T
    sweep.axhline(0, color=hs.SLATE, lw=.75)
    curve(sweep, 0, angle, dispersion, 'Dispersion', every=5)
    curve(sweep, 1, angle, coupling, 'Coupling', every=(2, 5))
    sweep.set(xlim=(19, 61), ylim=(-.8, 1.5), xticks=[20, 30, 40, 50, 60],
              xlabel='Half-angle  (degrees)', ylabel='Scaled coefficient')
    sweep.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=2,
                 handlelength=1.55, columnspacing=1, borderaxespad=.15)
    drawing(fig, 'tut_crossing',
            'A plan view of two wave trains at a full angle of sixty degrees. '
            'Turning the trains makes dispersion change sign before coupling does.')


def wind():
    k, action, slow, fast = data('wind').T
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.74))
    left, right = axes
    left.vlines(k, 0, 1e6*action, colors=hs.NAVY, lw=2)
    left.plot(k, 1e6*action, **(hs.series(0) | {'linestyle': 'none'}), ms=5)
    left.set(title='Three occupied modes', ylabel='Squared amplitude  (mm²)',
             yticks=[0, 300, 600, 900], ylim=(-50, 965))
    right.axhline(0, color=hs.SLATE, lw=.7)
    curve(right, 0, k, 1e3*slow, 'Wind at 0.7 m/s')
    curve(right, 1, k, 1e3*fast, 'Wind at 6 m/s')
    right.set(ylabel='Net linear rate  (10⁻³ s⁻¹)', ylim=(-7.5, 6))
    right.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=2,
                 borderaxespad=.2, handlelength=1.3, columnspacing=.8, fontsize=9)
    for ax in axes:
        ax.set(xlim=(.66, 1.34), xticks=[.7, .9, 1.1, 1.3], xlabel='Wavenumber  (rad/m)')
    drawing(fig, 'tut_wind',
            'The central line starts at 900 square millimetres. At the higher '
            'wavenumbers slow wind leaves stronger damping and fast wind gives stronger growth.')


def stamp(ax, label, title=''):
    ax.set_title(title, loc='left', pad=6, fontsize=10)
    ax.set_title(label, loc='right', pad=6, fontsize=9.5,
                 bbox=dict(boxstyle='round,pad=.22', facecolor=hs.PAPER,
                           edgecolor=hs.MIST, linewidth=.65))


def movie(key, title, description, count, picks, widths, draw, *, periodic=False, keep_paper=False):
    """Use one drawing function for the GIF and the rows of the print view."""
    # The reader places its play button over the top right of either image.
    # Leave this corner empty even on a narrow phone screen.
    def heading(fig, axes):
        fig.text(.045, .98, title, fontsize=11.5, weight='bold', color=hs.NAVY, va='top')
        legend(fig, axes, loc='upper left', bbox_to_anchor=(.026, .98 - .21/fig.get_figheight()))

    fig, axes = plt.subplots(len(picks), len(widths), sharex='col', sharey='col',
                             squeeze=False, width_ratios=widths, figsize=(hs.WIDTH, 5.25))
    fig.get_layout_engine().set(rect=(0, 0, 1, .845))
    for row, j in zip(axes, picks):
        draw(row, j)
        if j != picks[-1]:
            for ax in row:
                ax.set_xlabel('')
    heading(fig, axes[0])
    drawing(fig, key, description)

    fig, axes = plt.subplots(1, len(widths), squeeze=False, width_ratios=widths,
                             figsize=(hs.WIDTH, 3.22), dpi=150, layout='none')
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.11, right=.97, top=.675, bottom=.18,
                        wspace=.47 if len(widths) == 3 else .37)
    frames = []
    for j in range(count):
        for ax in axes[0]:
            ax.clear()
            ax.set_facecolor(hs.PAPER)
        draw(axes[0], j)
        if not j:
            heading(fig, axes[0])
        checked(fig, f'{key} frame {j}')
        for left, right in zip(axes[0], axes[0][1:]):
            if right.get_ylabel() and right.yaxis.label.get_window_extent().x0 < left.bbox.x1 + 6:
                raise ValueError(f'{key} frame {j} has too little space for the vertical label')
        box = fig.get_tightbbox()
        if not all(fig.bbox_inches.contains(*point) for point in (box.min, box.max)):
            raise ValueError(f'{key} frame {j} exceeds the canvas')
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    path = save_gif(frames, docs / 'figures' / (key + '.gif'), fps=16,
                    end_hold_ms=0 if periodic else 500, max_colors=64, dither=False,
                    preserve_background=keep_paper)
    if path.stat().st_size >= 650_000:
        raise ValueError(f'{key} exceeds 650 kB. Check that gifsicle is on the search path.')
    print(key, count, 'frames,', path.stat().st_size, 'bytes, no overlaps')


def focus_movie():
    t = data('times')[::4]
    x, *field = data('isolated').T
    modulus = field[::4]
    stations = {}
    for model in ('nls', 'dysthe', 'zakharov'):
        nodes, *profiles = data(model).T
        # Resolve the smooth crests between the original 601 periodic samples.
        spectrum = np.fft.rfft(profiles, norm='forward')
        fine = np.fft.irfft(spectrum, n=4*len(nodes), norm='forward')
        np.testing.assert_allclose(fine[:, ::4], profiles, atol=1e-13)
        grid = np.arange(fine.shape[1]) * nodes[1]/4
        grid = grid[:np.searchsorted(grid, 150)+1]
        stations[model] = fine[:, :len(grid)]

    def draw(axes, j):
        pulse, sea = axes
        stamp(pulse, f't = {t[j]:.1f}', 'Peregrine')
        pulse.axhline(1, color=hs.MIST, lw=.8)
        pulse.fill_between(x, 1, modulus[j], color=hs.PLUM, alpha=.16, lw=0)
        pulse.plot(x, modulus[j], color=hs.PLUM, lw=1.6)
        pulse.set(xlim=(-4, 4), ylim=(0, 3.18), xticks=[-4, -2, 0, 2, 4],
                  yticks=[0, 1, 2, 3], xlabel='Position  $x$', ylabel='Modulus  $|ψ|$')
        stamp(sea, f'{j} T', 'Reconstructed surface')
        sea.fill_between(grid, stations['zakharov'][j], color=hs.TEAL, alpha=.14, lw=0)
        line(sea, grid, stations['zakharov'][j], 0, 'Zakharov', lw=1.55)
        line(sea, grid, stations['nls'][j], 2, 'Cubic NLS', lw=1.5)
        sea.plot(grid, stations['dysthe'][j], **(hs.series(1) | {'linestyle': 'none'}),
                 label='Dysthe', ms=3.3, markevery=(8, 20))
        sea.set(xlim=(0, 150), ylim=(-1.14, 1.26), xticks=[0, 50, 100, 150],
                yticks=[-1, 0, 1], xlabel='Position  (m)', ylabel='Elevation  (m)')

    movie('tut_focus_motion', 'Two focusing experiments',
          'The isolated pulse reaches three and decays. In a separate '
          'experiment sampled every carrier period the Dysthe markers follow Zakharov '
          'while cubic NLS drifts away.', len(t), (0, 20, 40), (1, 1.54), draw)


def flume_movie():
    times = data('clock')
    x, bed, *profiles = data('flume').T
    surface, modulus = np.split(np.asarray(profiles), 2)

    def draw(axes, j):
        ax, = axes
        stamp(ax, f't = {times[j]:.1f} s', 'Simultaneous gauge readings')
        ax.fill_between(x, -4.25, bed, color=hs.SAND, lw=0)
        ax.fill_between(x, bed, surface[j], color=hs.TEAL, alpha=.14, lw=0)
        line(ax, x, surface[j], 0, 'Elevation', lw=1.5)
        line(ax, x, modulus[j], 2, 'Envelope modulus', lw=1.3)
        line(ax, x, bed, 3, 'Bed', lw=1.5)
        ax.set(xlim=(0, 160), ylim=(-4.25, .6), xticks=[0, 40, 80, 120, 160],
               yticks=[-4, -3, -2, -1, 0], xlabel='Fetch  (m)', ylabel='Height  (m)')

    movie('tut_shoaling', 'A wave group crosses the slope',
          'Over the rising bed, crests travel to the right through a '
          'slower wave group. Each view samples every station at one time in the '
          'periodic forty-second record.', len(times), (0, 2, 25), (1,), draw, periodic=True)


def current_movie():
    x, bounded, linear = data('speeds').T
    t, *profiles = data('gauge').T
    surface, modulus = np.split(100*np.asarray(profiles), 2)

    def draw(axes, j):
        speed, gauge = axes
        stamp(speed, f'x = {x[j]:.0f} m', 'Transport')
        for i, values, name in [(0, bounded, 'Bounded flow'), (1, linear, 'Linear flow')]:
            curve(speed, i, x, values, name, every=[j])
        speed.set(xlim=(-2, 52), ylim=(-.04, .55), xticks=[0, 25, 50],
                  yticks=[0, .25, .5], xlabel='Fetch  (m)', ylabel='Group speed  (m/s)')
        gauge.set_title('Gauge in the bounded current', loc='left', pad=6, fontsize=10)
        gauge.fill_between(t, surface[j], color=hs.TEAL, alpha=.16, lw=0)
        line(gauge, t, surface[j], 0, lw=1.3)
        line(gauge, t, modulus[j], 2, 'Modulus', lw=1.35)
        gauge.set(xlim=(20, 50), ylim=(-12, 14), xticks=[20, 30, 40, 50],
                  yticks=[-10, 0, 10], xlabel='Gauge time  (s)', ylabel='Elevation  (cm)')

    movie('tut_blocking', 'Waves in opposing currents',
          'The gauge signal grows with distance in the bounded current. '
          'The separate linear current drives the forward group speed to zero at fifty '
          'metres.', len(x), (0, 15, 50), (1, 1.56), draw)


def exchange_movie():
    wind_t, slow, fast, seconds, first, second = data('exchange').T
    x, *wave = data('ripple').T

    def draw(axes, j):
        wind, ripple, shares = axes
        stamp(wind, f'{wind_t[j]:.0f} s', 'Wind')
        wind.axhline(0, color=hs.MIST, lw=.8)
        for i, shift, name in [(0, slow, 'Wind at 0.7 m/s'), (1, fast, 'Wind at 6 m/s')]:
            curve(wind, i, wind_t[:j+1], 1000*shift[:j+1], name, every=[j])
        wind.set(xlim=(-2, 42), ylim=(-2.22, 1.45), xticks=[0, 20, 40], yticks=[-2, 0, 1],
                 xlabel='Time  (s)', ylabel='Shift  (10⁻³ rad/m)')
        stamp(ripple, f'{seconds[j]:.2f} s', 'Wilton ripples')
        ripple.fill_between(x, wave[j], color=hs.TEAL, alpha=.2, lw=0)
        line(ripple, x, wave[j], 0, lw=1.6)
        ripple.set(xlim=(0, x[-1]), ylim=(-.23, .26), xticks=[0, 2, 4], yticks=[-.2, 0, .2],
                   xlabel='Moving frame  (cm)', ylabel='Elevation  (mm)')
        shares.set_title('Intensity', pad=6, loc='left', fontsize=10)
        shares.bar([0, 1], [first[j], second[j]], width=.69, color=[hs.TEAL, hs.OCHRE])
        shares.set(xlim=(-.7, 1.7), ylim=(0, 1.08), yticks=[0, .5, 1], xticks=[0, 1],
                   xticklabels=['$|A|^2$', '$2|B|^2$'], xlabel='Units of $a^2$')

    movie('tut_exchange', 'Wind response and harmonic exchange',
          'Slow and fast winds shift the mean in opposite directions. '
          'In a separate experiment the ripples change shape as intensity passes to '
          'the second harmonic and returns.', len(wind_t), (0, 20, 40), (1.05, 1.47, .53), draw)


def mmt_balance():
    fig, (fill, trial) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.08))
    t, gain, loss, outer = data('mmt_fill').T
    for i, y, label in [(0, gain, 'Input'), (1, loss, 'Total'), (2, 500*outer, 'Outer × 500')]:
        # Divide the cumulative trapezoidal integral by the elapsed time.
        mean = np.cumsum((y[1:] + y[:-1])*np.diff(t)/2) / (t[1:] - t[0])
        fill.plot(t, 1000*y, color=hs.SERIES[i], lw=.68, alpha=.34)
        line(fill, t[1:], 1000*mean, i, label, lw=1.5)
    fill.set(xlabel='Time  $t$', ylabel='Action rate  ($10^{-3}$)', xlim=(0, 40),
             ylim=(0, 41), xticks=[0, 10, 20, 30, 40], yticks=[0, 10, 20, 30, 40])
    h, ratio, outer, se = data('mmt_steps').T
    x = np.arange(len(h))
    trial.axhline(1, color=hs.SLATE, lw=.65)
    curve(trial, 1, x-.085, ratio, 'Total / input')
    trial.errorbar(x+.085, outer/outer[-1], yerr=se/outer[-1], **hs.series(2),
                   label='Outer / fine', capsize=2.6, lw=1.45, elinewidth=.9)
    upper = max(1.15, 1.04 * max(ratio.max(), (outer + se).max() / outer[-1]))
    trial.set(xticks=x, xticklabels=['4', '2', '1', '1/2', '1/4'],
              xlim=(-.28, 4.28), ylim=(.36, upper), yticks=[.4, .6, .8, 1],
              xlabel='Time step  $h$', ylabel='Ratio of late means')
    for ax, columns in [(fill, 3), (trial, 2)]:
        ax.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=columns,
                  handlelength=1.3, columnspacing=.85, fontsize=8.7, handletextpad=.4)
    drawing(fig, 'tut_mmt_balance',
            'Pale curves give instantaneous rates and bold curves their cumulative means. '
            'Outer loss is enlarged 500 times at left. At right total loss nearly matches '
            'input even when the coarse step misses about half the outer loss.')


def mmt_box(ax, top):
    ax.set(xlim=(0, 2*np.pi), ylim=(0, top), xlabel='Position  $x$',
           ylabel='Modulus  $|ψ|$', xticks=[0, np.pi, 2*np.pi],
           xticklabels=['0', '$π$', '$2π$'])


def mmt_bands(ax, ticks, bottom):
    ax.set(xscale='log', yscale='log', xlim=(.92, 16), ylim=(bottom, 1),
           xlabel='Wavenumber  $|k|$', ylabel='Action per mode')
    ax.set_xticks([1, 2, 3, 5, 8, 15], ['1', '2', '3', '5', '8', '15'])
    ax.set_yticks([10.**v for v in ticks], [f'$10^{{{v}}}$' for v in ticks])
    ax.minorticks_off()
    hs.grid(ax)
    ax.axvspan(1.5, 3.5, color=hs.OCHRE, alpha=.17, lw=0)
    ax.axvspan(12.5, 15.5, color=hs.PLUM, alpha=.18, lw=0)


def mmt_signs():
    fig, (field, spectrum) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.10))
    x, plus, minus = data('mmt_event').T
    k, mean_plus, mean_minus = data('mmt_spectra').T
    field.set_title('At the largest focusing peak')
    mmt_box(field, 1.09*max(plus.max(), minus.max()))
    field.fill_between(x, minus, color=hs.WINE, alpha=.10, lw=0)
    line(field, x, plus, 0, 'Defocusing  $λ = +1$')
    line(field, x, minus, 1, 'Focusing  $λ = -1$')
    field.plot(x[minus.argmax()], minus.max(), **hs.series(1), ms=4)
    spectrum.set_title('Mean from time 20 to 60')
    # Random draws vary across Julia releases. Leave room for the weakest mode.
    bottom = min(3e-6, min(mean_plus.min(), mean_minus.min()) / 2)
    mmt_bands(spectrum, range(int(np.ceil(np.log10(bottom))), 1), bottom)
    curve(spectrum, 0, k, mean_plus, None)
    curve(spectrum, 1, k, mean_minus, None)
    legend(fig, [field], loc='outside upper center')
    drawing(fig, 'tut_mmt_focus_defocus',
            'The same noise produces a sharper peak and more short-wave action for the '
            'focusing sign in this pair. Ochre marks the driven modes, purple the short-wave sink.')


def mmt_movie():
    t = data('mmt_times')
    x, *field = data('mmt_wave').T
    k, *modes = data('mmt_modes').T
    instant, mean = np.split(np.asarray(modes), 2)
    assert len(t) == len(field) == len(instant) == 41
    assert np.all(instant[0] == 0) and np.all(mean[0] == 0)
    assert min(instant[1:].min(), mean[1:].min()) > 1e-19

    def draw(axes, j):
        sea, spectrum = axes
        stamp(sea, f't = {t[j]:.2f}', 'Envelope')
        mmt_box(sea, 1.65)
        sea.fill_between(x, field[j], color=hs.WINE, alpha=.13, lw=0)
        sea.plot(x, field[j], color=hs.WINE, lw=1.55)
        spectrum.set_title('Transfer to short waves', loc='left', pad=6, fontsize=10)
        mmt_bands(spectrum, [-18, -12, -6, 0], 1e-19)
        # Zero has no logarithm. The spectrum at rest is empty.
        active = slice(None) if j else slice(0)
        curve(spectrum, 0, k[active], instant[j, active], 'Instantaneous')
        line(spectrum, k[active], mean[j, active], 2, 'Trailing mean', lw=1.8)

    movie('tut_mmt_cascade', 'A random force feeds four waves',
          'The focusing envelope grows from rest. Compare times 0.50 and 8.00. '
          'The instantaneous and trailing spectra spread from the ochre band at '
          'two and three into the purple sink from thirteen onwards.',
          len(t), (2, 32), (1, 1), draw, keep_paper=True)


if __name__ == '__main__':
    breathers()
    cutoff()
    basin()
    crossing()
    wind()
    focus_movie()
    flume_movie()
    current_movie()
    exchange_movie()
    with plt.rc_context({'axes.unicode_minus': True}):
        mmt_balance()
        mmt_signs()
        mmt_movie()
