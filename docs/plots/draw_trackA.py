# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""Illustrate direction, the flume comparison and the averaged surface."""
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from style import docs, hs, np, plt, save, curve


def read(name):
    return np.loadtxt(docs / 'data' / (name + '.csv'), delimiter=',',
                      skiprows=2, unpack=True)


def growth_map(fig, ax, x, y, value, limit, ticks):
    x, y = np.unique(x), np.unique(y)
    layer = value.reshape(y.size, x.size)
    cmap = plt.colormaps['cavity'].with_extremes(bad=hs.MIST)
    pic = ax.pcolormesh(x, y, 1000*layer, shading='nearest', cmap=cmap,
                        vmin=0, vmax=limit, rasterized=True)
    ax.set(xlim=(x[0], x[-1]), ylim=(y[0], y[-1]))
    ax.grid(False)
    bar = fig.colorbar(pic, ax=ax, orientation='horizontal',
                       fraction=0.07, pad=0.07, aspect=23, ticks=ticks)
    bar.set_label('Growth  (10⁻³ s⁻¹)')
    bar.outline.set_visible(False)


def oblique():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.69),
                               layout='constrained')
    x, y, rate = read('trackA_oblique')
    growth_map(fig, a, x, y, rate, 2.8, [0, 0.7, 1.4, 2.1, 2.8])
    a.set(xlabel='Longitudinal  $K_x$  (rad/m)',
          ylabel='Transverse  $K_y$  (rad/m)',
          xticks=[0, .06, .12, .18, .24], yticks=[0, .06, .12, .18])
    a.set_title('(a)  Gravity at  κd = 1.2', loc='left')
    B, z, alpha, detuning, rate = read('trackA_capillary')
    growth_map(fig, b, B, z, rate, 34, [0, 8, 16, 24, 32])
    X, Y = np.unique(B), np.unique(z)
    b.contour(X, Y, alpha.reshape(Y.size, X.size), levels=[0],
              colors=[hs.WINE], linewidths=1.55, linestyles='dashed')
    b.set_title('(b)  Capillary–gravity', loc='left')
    b.set(xlabel='Tension ratio  $B$', ylabel='Relative depth  κd',
          xticks=[0, .4, .8, 1.2, 1.6], yticks=[.8, 1.4, 2, 2.6])
    fig.legend(handles=[Line2D([], [], color=hs.WINE, ls='--',
                               label='Group and long waves match'),
                        Patch(color=hs.MIST, label='Excluded bands')],
               loc='outside upper center', ncol=2)
    save(fig, 'oblique', 'Growth in inverse seconds. At relative depth 1.2 '
         'an oblique wedge grows while the horizontal axis is stable. '
         'The right map varies tension and depth at a fixed oblique angle. '
         'The dashed boundary separates elliptic and hyperbolic mean flow.')


def shoaling():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.54),
                               layout='constrained')
    x, cubic, fourth, *drift = read('trackA_flume')
    curve(a, 0, x, cubic, 'Cubic', 6)
    curve(a, 1, x, fourth, 'Fourth order', 6)
    for line in a.lines:
        line.set_markevery((6, 6))
    a.set(xlabel='Fetch  (m)', ylabel='Free-wave gap  (%)',
          xlim=(-.6, 30.6), ylim=(-.012, .40), xticks=[0, 10, 20, 30])
    a.set_title('(a)  Relative to Zakharov', loc='left')
    # Place the flux bound in the margin, separate from both curves.
    bound = np.max(np.asarray(drift).reshape(3, 3, -1), axis=(0, 2))
    assert np.all(bound < 1e-14)
    a.set_xlabel('Fetch  (m)\nAll three flux drifts < 10⁻¹⁴')
    x, depth, ratio, skew, kurt, *details = read('trackA_ramp')
    assert details[4][-1] == 63 and max(details[-1]) < 0.35
    b.axvspan(0, 200, color=hs.SAND, lw=0)
    curve(b, 2, x, ratio, 'Amplitude', 10)
    curve(b, 3, x, skew/skew[0], 'Skewness', 10)
    curve(b, 4, x, kurt/kurt[0], 'Kurtosis', 10)
    for i, line in enumerate(b.lines):
        line.set_markevery(((10, 8, 14)[i], 10))
    b.set(xlabel='Scaled fetch\nShading marks the slope',
          ylabel='Fraction of inlet value', xlim=(-12, 612),
          xticks=[0, 200, 400, 600], ylim=(.38, 1.04))
    b.set_title('(b)  Mild bed, steep waves', loc='left')
    # The two left-hand entries are the flume models.
    handles = a.lines + b.lines
    fig.legend(handles=[handles[i] for i in (0, 1, 2, 3, 4)],
               loc='outside upper center', ncol=3)
    save(fig, 'shoaling', 'Over thirty metres fourth-order Dysthe halves '
         'the free-wave difference from spatial Zakharov. Relative flux '
         'drifts stay below ten to the minus fourteen. On the ramp from depth '
         '10 to 1 the amplitude ratio approaches 0.913. Steepness exceeds '
         '0.35 in 63 of the 64 random records. Skewness dips '
         'near the end of the slope while kurtosis continues to fall.')


def flume():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.94),
                               layout='constrained')
    t, theory, signal = read('tut_flume_growth')
    a.plot(t, theory, lw=1.55, color=hs.NAVY, label='Linear prediction')
    a.plot(t[::5], signal[::5], marker='o', ms=4.5, ls='none',
           markerfacecolor='white', color=hs.WINE, label='Evolved beat')
    a.set(xlabel='Time  (s)', ylabel='Beat / initial beat',
          ylim=(.90, 2.95), xticks=[0, 500, 1000])
    a.set_title('(a)  Oblique sidebands', loc='left')
    t, _, _, difference = read('tut_flume_level')
    b.axhline(0, color=hs.SLATE, lw=.7)
    curve(b, 2, t, difference, 'Level difference', 9)
    b.set(xlabel='Time in record  (s)', ylabel='Zeng − Bernoulli  (mm)',
          xlim=(-.8, 40.8), xticks=[0, 10, 20, 30, 40])
    b.set_title('(b)  At 160 m of fetch', loc='left')
    fig.legend(handles=[*a.lines, b.lines[-1]], loc='outside upper center',
               ncol=3)
    save(fig, 'tut_flume', 'The oblique intensity beat grows by a factor '
         'of 2.78 in 1000 seconds. At 160 metres the two reconstructed '
         'surfaces differ by up to 2.16 millimetres in the same record.')


if __name__ == '__main__':
    oblique()
    shoaling()
    flume()
