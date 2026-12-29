# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import csv
from style import docs, hs, np, plt, save, curve


def records(name):
    with (docs/'data'/(name+'.csv')).open() as stream:
        next(stream)
        return list(csv.DictReader(stream))


def groups(table, data):
    cases = ['Gentle', 'Steep', 'Sea', 'Bed']
    rows = records('choice')
    def errors(name, model):
        return np.array([(int(r['periods']), 100*float(r['relative error'])) for r in rows
                         if r['case'] == name and r['equation'] == model]).T
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.95), sharey=True, layout='constrained')
    for ax, name, ε in zip(axes, cases, ['0.06', '0.10']):
        for i, model in enumerate(['Zakharov', 'Dysthe', 'Schrödinger']):
            t, E = errors(name, model)
            curve(ax, i, t[1:], E[1:], model)
        ax.set(yscale='log', xlabel='Carrier periods', title=r'Group with $\kappa a='+ε+'$',
               xticks=[10, 30, 50, 70], ylim=(.03, 120))
        ax.set_yticks([.1, 1, 10, 100], ['0.1','1','10','100'])
    axes[0].set_ylabel('Elevation error (%)')
    f.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=3)
    save(f, 'choice', 'After 70 periods the cubic equation misses the elevation by 7.46 and 82.43 per cent. '
         'Dysthe and Zakharov stay close to one another on the logarithmic scale.')
    results = []
    for model in ['Zakharov', 'Super compact', 'Compact', 'Dysthe', 'Elevation',
                  'Schrödinger', 'Cubic exact', 'Linear']:
        def cell(name):
            z = errors(name, model)
            return f'{z[1,-1]:.3f}' if z.size else '·'
        results.append([model]+[cell(name) for name in cases])
    table('choice', ['Equation', 'Gentle', 'Steeper', 'Sea', 'Sea over 16 m'], results)

    z = data('profiles')
    f, axes = plt.subplots(2, 1, figsize=(hs.WIDTH, 3.55), sharex=True, sharey=True,
                           layout='constrained')
    for ax, t in zip(axes, (40, 70)):
        _, x, water, zak, dysthe, cubic = z[z[:,0] == t].T
        # Each of the four repeated groups fills 500 m. Show a single copy.
        x = (x-25*t+250) % 500 - 250
        order = np.argsort(x)
        for field, name, color, line in [(water, 'Water', hs.INK, '-'), (dysthe, 'Dysthe', hs.WINE, '--'),
                                         (cubic, 'Schrödinger', hs.TEAL, ':')]:
            ax.plot(x[order], field[order], label=name, color=color, ls=line, lw=1.25)
        ax.set(ylabel='Level (m)', xlim=(-170,170), title=f'After {t} periods')
    axes[1].set_xlabel('Position relative to the linear group (m)')
    f.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=3)
    save(f, 'profiles', 'In the steeper group the crests become asymmetric about the moving origin. '
         'The cubic equation increasingly misses the heights and positions of the largest crests.')


def cutoff(table, power):
    rows = records('cutoff')
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.9), layout='constrained')
    for i, case, label in [(0,'Sea','Deep water'), (1,'Bed','Depth of 16 m')]:
        t, err, diff = np.array([[float(v) for v in list(r.values())[1:]] for r in rows
                                 if r['case'] == case]).T
        curve(axes[0], i, t, 100*err, label)
        curve(axes[1], i, t[:-1], 100*diff[:-1], label)
    axes[0].set(title='Against the water', ylabel='Elevation error (%)', ylim=(0,3.6),
                xticks=[79,120,160,200])
    axes[1].set(title='Against 200 modes', yscale='log', xticks=[79,99,120,160])
    axes[1].set_yticks([.001, .01, .1, 1], ['0.001','0.01','0.1','1'])
    for ax in axes:
        ax.set_xlabel('Retained free waves')
    f.legend(*axes[0].get_legend_handles_labels(), loc='outside upper center', ncol=2)
    save(f, 'cutoff', 'As the upper cutoff of the Zakharov equation rises, the discrepancy with water '
         'levels off near 0.4 per cent. The difference from 200 modes continues to fall.')
    table('refinement', ['Case', 'Water grid', 'Water time', 'Energy', 'Model time', 'Surface'],
          [[r['case']]+[power(float(v)) for v in list(r.values())[1:]] for r in records('resolution')])


def meeting(data, table, power):
    z = data('encounter')
    t, field = z[:,0], 1000*z[:,1:]
    f, a = plt.subplots(figsize=(hs.WIDTH, 3.25), layout='constrained')
    dt, dx = t[1]-t[0], 2*np.pi/field.shape[1]
    m = a.imshow(field, extent=(-np.pi-dx/2,np.pi-dx/2,-dt/2,t[-1]+dt/2),
                 origin='lower', aspect='auto', cmap='cavity', interpolation='nearest', vmin=0)
    a.set(xlabel='Distance in the moving frame (m)', ylabel='Time (s)', xlim=(-3.1,3.1),
          ylim=(0,t[-1]), yticks=[0,225,450,675,900])
    f.colorbar(m, ax=a, label='Free amplitude (mm)')
    save(f, 'encounter', 'In a frame moving at the average of two group speeds, two packets meet '
         'near 450 seconds. Two separate peaks emerge and continue in opposite directions in this frame.')
    table('encounter', ['More modes', 'Tighter tolerance', 'Action drift'],
          [[power(x, 2) for x in np.ravel(data('encounter_checks'))]])


def projection(data, table, power):
    z = data('projection')
    w = data('data_packet')
    f, (a,b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), layout='constrained')
    for i, flag, name in [(0,1,'Positive'), (1,0,'All signs')]:
        r = z[(z[:,1]==1) & (z[:,2]==flag)]
        curve(a, i, r[:,0], r[:,4], name)
    a.set(xscale='log', title='Peak at each cutoff', xlabel='Cutoff  $J$', ylabel='Amplitude',
          ylim=(0,1.23))
    a.set_xticks([128,512,2048], ['128','512','2048'])
    a.minorticks_off()
    for i, flag, cutoff in [(0,1,4096), (1,0,256), (2,0,1024), (3,0,4096)]:
        _,_,x,h = w[(w[:,0]==cutoff) & (w[:,1]==flag)].T
        curve(b, i, x, h, 'Positive' if flag else str(cutoff), every=max(1, len(x)//6))
    b.set(title='From the centre out', xlabel='Slow position  $X$', ylim=(0,1.23), xlim=(-.025,1.4))
    for ax, n in [(a,2),(b,2)]:
        ax.legend(loc='upper center', bbox_to_anchor=(.5,-.28), ncol=n, fontsize=9, columnspacing=.75)
    save(f, 'projection', 'At frequency one the peak of a packet using only positive wavenumbers stays near '
         '1.128. The calculation allowing both signs returns successively lower, narrower profiles.')
    table('projection', ['Frequency', 'Waves', 'Peak', 'Excluded share', 'Tail', 'Residual'],
          [[str(Ω), 'Positive' if pos else 'All signs', f'{peak:.6f}', power(share) if share else '0',
            power(tail), power(res)] for J,Ω,pos,it,peak,res,share,tail in z if J==4096])


def transport():
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.0), layout='constrained')
    x = np.linspace(-1,1,1000)
    for i, ax in enumerate(axes):
        amp = np.exp(-4*x*x) if i else np.ones_like(x)
        level = -.18*amp**2 if i else np.zeros_like(x)
        surface = level + .22*amp*np.cos(10*np.pi*x)
        ax.fill_between(x,-1,surface,color=hs.NAVY,alpha=.055)
        ax.plot(x,surface,color=hs.NAVY,lw=1.25)
        ax.plot(x,level,ls='--',color=hs.WINE,lw=1.25)
        ax.hlines(-1,-1,1,color=hs.SLATE,lw=1.6)
        ax.annotate('', xy=(.42,.37), xytext=(-.42,.37),
                    arrowprops=dict(arrowstyle='-|>',color=hs.NAVY,lw=1.7))
        if i:
            ax.annotate('', xy=(-.45,-.6), xytext=(.45,-.6),
                        arrowprops=dict(arrowstyle='-|>',color=hs.WINE,lw=1.7))
        ax.text(0,-.83,'Return current' if i else 'Zero mean current',ha='center',
                va='center',color=hs.WINE if i else hs.SLATE)
        ax.set(title='Isolated group' if i else 'Uniform train',xlim=(-1,1),ylim=(-1.05,.52))
        ax.set_axis_off()
    save(f, 'return', 'Schematic. A train carries water forward throughout the interval. '
         'A group drives an opposing current and a local depression in the mean surface.')


def comparisons(data, table, power):
    groups(table, data)
    cutoff(table, power)
    meeting(data, table, power)
    projection(data, table, power)
    transport()
