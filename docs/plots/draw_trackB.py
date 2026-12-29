# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import curve, docs, hs, np, plt, save


def data(name):
    return np.loadtxt(docs / 'data' / (name + '.csv'), delimiter=',', skiprows=2).T


def panels():
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.83), layout='constrained')
    for ax in axes:
        ax.grid(axis='y', color=hs.MIST, alpha=.55, linewidth=.48)
        ax.tick_params(axis='both', pad=3)
    return fig, axes


def finish(fig, key, caption):
    handles = [line for ax in fig.axes for line in ax.lines
               if not line.get_label().startswith('_')]
    fig.legend(handles=handles, loc='outside upper center', ncol=len(handles),
               fontsize=9.2, handlelength=1.9, columnspacing=1.1)
    clashes = hs.check_overlaps(fig)
    if clashes:
        raise ValueError(key + ' ' + repr(clashes))
    save(fig, key, caption)


def crossing():
    fig, (left, right) = panels()
    angle, dispersion, coupling = data('trackB_angles')
    left.axhline(0, color=hs.SLATE, lw=.7)
    curve(left, 0, angle, dispersion, 'Dispersion', every=(8, 22))
    curve(left, 1, angle, coupling, 'Coupling', every=(8, 22))
    left.set(xlabel='Half-angle (degrees)', ylabel='Scaled coefficient',
             title='Crossing trains', xticks=range(0, 91, 15), xlim=(-2, 92))
    fraction, gain = data('trackB_current')
    curve(right, 2, fraction, gain, 'Amplitude ratio', every=10)
    right.set(xlabel='Fraction of blocking speed', ylabel='Amplitude ratio',
              title='Opposing current', xticks=np.arange(0, 1.01, .2),
              xlim=(-.03, 1.01), ylim=(.89, 3.65))
    finish(fig, 'crossing_current',
           'The scaled dispersion and coupling vanish at half-angles of 35.264 and '
           '46.017 degrees. The amplitude ratio grows beyond three at 95 percent '
           'of the blocking speed.')


def resonance():
    fig, (left, right) = panels()
    t, frequency, speed = data('trackB_gaps')
    left.axhline(0, color=hs.SLATE, lw=.7)
    curve(left, 0, t, frequency, 'Frequency gap', every=24)
    curve(left, 1, t, speed, 'Speed² gap', every=(12, 24))
    left.set(xlabel=r'Tension ratio  $\tau k^2/g$', ylabel='Relative gap',
             title='Two resonances', xticks=np.arange(0, 1.21, .3))
    phase, fundamental, harmonic = data('trackB_exchange')
    curve(right, 2, phase, fundamental, 'Fundamental', every=[0, 16, 40, 64, 88, 112, 128])
    curve(right, 3, phase, harmonic, 'Harmonic × 2', every=(8, 16))
    right.set(xlabel='Fraction of one cycle', ylabel='Relative intensity',
              title='Harmonic exchange', ylim=(-.02, 1.07))
    finish(fig, 'resonances',
           'At relative depth two the harmonic frequency matches first. On deep '
           'water the fundamental loses three quarters of its initial intensity '
           'to the second harmonic before recovering it.')


def ocean():
    fig, (left, right) = panels()
    shear, growth = data('tut_ocean_shear')
    curve(left, 0, shear, 1000 * growth, 'Sideband growth', every=30)
    left.set(xlabel=r'Vertical shear (s$^{-1}$)', ylabel=r'Growth ($10^{-3}$ s$^{-1}$)',
             xticks=[-1.5, -.75, 0, .75, 1.5], title='Linear shear')
    t, doppler, full = data('tut_ocean_jet')
    curve(right, 1, t, 100 * doppler, 'Doppler jet', every=4)
    curve(right, 2, t, 100 * full, 'Full jet', every=(2, 4))
    right.set(xlabel='Time (s)', ylabel='Action change (%)', title='Lateral jet',
              ylim=(-.061, .006), yticks=[-.06, -.04, -.02, 0])
    finish(fig, 'tut_ocean',
           'Negative vertical shear can suppress the sideband. For the lateral '
           'jet, unweighted action stays fixed in the Doppler equation but drops '
           'by about 0.049 percent after four seconds in the full equation.')


def pulses():
    fig, (left, right) = panels()
    t, slow, fast = data('tut_resonances_wind')
    left.axhline(0, color=hs.SLATE, lw=.7)
    curve(left, 0, t, 1000 * slow, 'Slow wind', every=10)
    curve(left, 1, t, 1000 * fast, 'Fast wind', every=(5, 10))
    left.set(xlabel='Time (s)', ylabel=r'Mean shift ($10^{-3}$ rad/m)',
             title='Viscous spectrum', yticks=[-2, -1, 0, 1])
    x, short, long = data('tut_resonances_pulse')
    keep = np.abs(x) <= 80
    right.axhline(0, color=hs.SLATE, lw=.7)
    curve(right, 2, x[keep], 1000 * short[keep], 'Short modulus', every=18)
    curve(right, 3, x[keep], 1000 * long[keep], 'Long level', every=18)
    right.set(xlabel='Distance from centre (m)', ylabel='Amplitude (mm)',
              title='Travelling pair at 10 s', xticks=[-80, -40, 0, 40, 80],
              ylim=(-3.25, 8.6), yticks=[-2, 0, 2, 4, 6, 8])
    finish(fig, 'tut_resonances',
           'The mean wavenumber falls in slow wind and rises in fast wind. The '
           'short wave peaks at 7.77 mm over the centre of the depression. '
           'The profiles show the central 160 metres of the periodic interval.')


if __name__ == '__main__':
    crossing()
    resonance()
    ocean()
    pulses()
