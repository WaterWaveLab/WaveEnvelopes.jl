# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import docs, hs, np, plt, save, curve
import csv
from choice import comparisons
import json

numbers = {}


def data(key):
    return np.loadtxt(docs/'data'/(key+'.csv'), delimiter=',', skiprows=2)


def table(name, header, rows, digits=None):
    numbers[name] = dict(header=header, rows=rows, digits=digits or [0]*len(header))


superscript = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def power(x, digits=1):
    if .001 <= x < 1000:
        return f'{x:.2g}'
    head, tail = f'{x:.{digits}e}'.split('e')
    ten = '10' + str(int(tail)).translate(superscript)
    return ten if float(head) == 1 else f'{head} × {ten}'


def growth():
    f, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.7), layout='constrained')
    rows = []
    for ax, z, title in zip(axes, data('growth').reshape(2,24,5), ['Schrödinger','Fractional']):
        _, K, r, u, v = z.T
        h = np.linspace(0.,3.,801)
        if title == 'Schrödinger':
            D, B = h*h/2 - 1, -1.
        else:
            lo, hi = np.sqrt(4-h), np.sqrt(4+h)
            D = (lo+hi)/2 - 2.04 + .08*(1/lo+1/hi)
            B = .08/np.sqrt(lo*hi)
        rate = np.sqrt(np.maximum(0.,B*B-D*D))
        ax.plot(h,rate,color=hs.NAVY,lw=1.6,label='Prediction')
        ax.plot(K,v,'s',color=hs.WINE,ms=3.6,fillstyle='none',label='Measured')
        ax.set(xlim=(0,3.07), xlabel='Separation  $K$', title=title)
        gap = np.abs(v-r)
        rows.append([title, power(max(abs(u-r))),power(max(gap)),power(max(gap[K!=2]))])
    axes[0].set_ylabel('Growth per unit time')
    f.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=2)
    save(f,'growth','The measured growth follows the unstable band and falls to zero beyond it. The two vertical scales differ.')
    table('accuracy',['Equation','First run','Second run','Second without K = 2'],rows)


def breather():
    f, (wave, error) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.9), layout='constrained')
    x, start, peak = data('breather').T
    curve(wave, 0, x, start, r'$t=-2$', every=40)
    curve(wave, 1, x, peak, r'$t=0$', every=40)
    wave.set(xlabel='Position / period', ylabel='Exact modulus', xticks=[-.5, 0, .5],
             ylim=(0, 2.6), yticks=[0, .5, 1, 1.5, 2, 2.5])
    n, tol, err = data('focus_error').T
    for i, exponent in enumerate((6, 8, 10)):
        keep = tol == 10.**(-exponent)
        curve(error, i, n[keep], err[keep], rf'$10^{{-{exponent}}}$', every=2)
    error.set(xlabel='Grid points', ylabel='Maximum field error', yscale='log',
              xticks=[15, 31, 47, 63, 79, 95], yticks=[1e-12, 1e-9, 1e-6, 1e-3])
    for ax, count, title in ((wave, 2, 'Exact breather'), (error, 3, 'Relative tolerance')):
        ax.legend(loc='lower center', bbox_to_anchor=(.5, 1), ncol=count, title=title,
                  handlelength=1.8, columnspacing=.8, borderaxespad=0)
    save(f, 'breather', 'The breather sharpens from time −2 to its focus at zero. '
         'On coarse grids all three tolerances give nearly the same error. '
         'On fine grids each tolerance gives a different plateau.')


def focus():
    z = data('field')
    t, w = z[:,0], np.fft.fftshift(z[:,1:],axes=1)
    J = w.shape[1]//2
    x = np.arange(-J,J+1)*2*np.pi/w.shape[1]
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.95),width_ratios=(1.4,1),layout='constrained')
    levels = np.arange(0,2.81,.1)
    m = a.contourf(x,t,w,levels=levels,cmap='cavity')
    a.contour(x,t,w,levels=[1.5,2,2.5],colors='white',linewidths=.45)
    f.colorbar(m,ax=a,ticks=[0,1,2,2.8],shrink=.95)
    a.set(xlabel='Position  $x$',ylabel='Time  $t$',xticks=[-3,-1.5,0,1.5,3],title=r'Modulus  $|ψ\,|$')
    curve(b,0,t,w[:,J],'Centre',30)
    curve(b,1,t,w[:,-1],'Edge',30)
    b.set(xlabel='Time  $t$',ylabel='Modulus',xticks=[0,3,6,9,12],xlim=(0,12),ylim=(0,2.9))
    b.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=9)
    save(f,'focus','An initial modulation of one per cent concentrates the wave near the centre at time six. The outer part nearly vanishes.')
    i = np.argmax(w[:,J])
    numbers['time'] = dict(value=t[i],digits=2)
    numbers['height'] = dict(value=w[i,J],digits=5)
    # An error of a few units in the last digit depends on the machine.
    table('refine',['Points','rtol','Centre','Action drift','Error','Tail'],
          [[int(n),f'{r:.0e}'.replace('e-0','e-'),c,power(d),'< 10⁻¹⁴' if e < 1e-14 else power(e),power(q)]
           for n,r,_,c,d,e,q in data('refine')],
          [0,0,7,0,0,0])


def sem(x):
    return x.std(axis=0,ddof=1)/np.sqrt(len(x))


def balances():
    z = data('balance').reshape(2,32,10,-1)
    f,axes = plt.subplots(1,2,figsize=(hs.WIDTH,2.7),layout='constrained')
    for i,(a,name) in enumerate(zip(axes,['Action','Energy'])):
        for q,(colour,label,marker,ls) in enumerate([(hs.NAVY,'Gain','o','-'),(hs.WINE,'Loss','s','--')]):
            d = z[1,:,:,5+2*i+q]
            a.errorbar(z[1,0,:,2]+4+2*q,d.mean(axis=0),yerr=sem(d),color=colour,ls=ls,
                       marker=marker,fillstyle='none',ms=4,capsize=2,label=label)
        a.set(xlabel='Time',title=name,xticks=[0,25,50,75,100],xlim=(0,100))
        a.set_ylim(bottom=0)
    axes[0].set_ylabel('Mean rate')
    f.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=2)
    save(f,'balances','Mean gains and losses of action and energy over ten time units. The error bars give one standard error over 32 starts.')
    rows = []
    for path in z:
        a = path[:,2:,:].mean(axis=1)
        for i,name in enumerate(['Action','Energy']):
            gain,loss = a[:,5+2*i],a[:,6+2*i]
            residual = a[:,10+i] - gain + loss
            rows.append([f'1/{round(1/a[0,0])}',name,gain.mean(),loss.mean(),residual.mean(),sem(residual)])
    table('rates',['Step','Quantity','Gain','Loss','Residual','Std. error'],rows,[0,0,5,5,5,5])
    rows=[]
    for s in (slice(2,6),slice(6,10)):
        d=z[1,:,s,:].mean(axis=1)
        rows.append([f'{10*s.start} to {10*s.stop}',d[:,3].mean(),sem(d[:,3]),d[:,9].mean(),sem(d[:,9])])
    delta=z[1,:,6:,:].mean(axis=1)-z[1,:,2:6,:].mean(axis=1)
    rows.append(['Change',delta[:,3].mean(),sem(delta[:,3]),delta[:,9].mean(),sem(delta[:,9])])
    table('windows',['Interval','Action','Std. error','Outer loss','Std. error'],rows,[0,4,4,5,5])


def spectra():
    f,(a,b)=plt.subplots(1,2,figsize=(hs.WIDTH,2.85),layout='constrained')
    rows=[]
    k=np.arange(1,256)
    for i,sign in enumerate([-1,1]):
        pairs=[]
        for seed in [1,2]:
            _,m,n,r=data(f'spectrum{sign}_{seed}').reshape(4,511,4).mean(axis=0).T
            pair=(n[1:256]+n[:255:-1])/2
            pairs.append(pair)
            def slope(lo,hi):
                band=(k>=lo)&(k<=hi)
                return np.polyfit(np.log(k[band]),np.log(pair[band]),1)[0]
            rows.append(['−1' if i==0 else '+1',seed,slope(15,90),slope(30,100),
                         -r[abs(m)<5.5].sum(),-r[abs(m)<50.5].sum()])
        y=np.mean(pairs,axis=0)
        label=['$λ=-1$','$λ=+1$'][i]
        for ax,d in [(a,y),(b,y*k)]:
            ix=np.unique(np.round(np.geomspace(2,200,80)).astype(int))-1
            curve(ax,i,k[ix],d[ix],label,8)
    a.plot([15,100],[.003,.00045],ls=':',color=hs.TEAL,lw=2,label='$k^{-1}$')
    for ax in (a,b):
        ax.set(xlabel='Wavenumber  $k$',xscale='log',xlim=(1.9,210))
    a.set(yscale='log',ylabel='Mean per sign',ylim=(7e-5,.22))
    b.set(ylabel='Mean times $k$',ylim=(0,.30),xlim=(10,190))
    f.legend(*a.get_legend_handles_labels(),loc='outside upper center',ncol=3)
    save(f,'spectrum','Power per sign in two short seas. Multiplying by wavenumber would flatten an inverse first power. The falling ends feel the sink.')
    table('slopes',['λ','Seed','15 to 90','30 to 100','Flux at 5.5','Flux at 50.5'],rows,[0,0,3,3,4,4])
    # Keep printed precision and the two long runs in the same order as the comparison.
    with (docs/'data/long.csv').open() as f:
        runs = csv.reader(f)
        next(runs)
        next(runs)
        rows = [[name, minus, f'{a}, {b}', plus, f'{c}, {d}']
                for name, minus, a, b, plus, c, d in runs]
    assert [row[0] for row in rows] == ['Action', 'E', 'Q⁻', 'Q⁺', 'P⁻', 'P⁺']
    table('long',['Mean','Paper −','Runs −','Paper +','Runs +'],rows)


def packet():
    k,r,s=data('packet').T
    κ = 2*np.pi/100
    a = 1/(24*np.sqrt(2)*κ)
    x = np.linspace(-1200.,1200.,3601)
    u = (r+1j*s) @ np.exp(1j*np.outer(k,x*κ/24))
    t = numbers['time']['value']
    phase = κ*x - t*2*24**2
    eta = a*np.real(u.conj()*np.exp(1j*phase))
    f,ax=plt.subplots(figsize=(hs.WIDTH,1.95),layout='constrained')
    ax.plot(x,eta,color=hs.NAVY,lw=1.0,label='First harmonic')
    for sign in (1,-1):
        ax.plot(x,sign*a*abs(u),color=hs.WINE,lw=1.2,ls='--',label='Envelope' if sign==1 else None)
    ax.set(xlabel='Distance from group centre (m)',ylabel='Elevation (m)',xticks=np.arange(-1200,1201,400),xlim=(-1200,1200))
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2)
    save(f,'packet','A hundred-metre carrier reconstructed at the sampled focus, with the modulus of its dimensional envelope above and below.')

def depth():
    q,speed,dispersion,focusing = data('depth').T
    t,*crests = data('shallower').T
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.8),layout='constrained')
    for i,(y,name) in enumerate([(speed,'Crest speed'),(dispersion,'Dispersion'),(focusing,'Focusing')]):
        a.plot(q,y,label=name,lw=1.5,**{k:v for k,v in hs.series(i).items() if k in ('color','ls','linestyle')})
    a.set(xscale='log',xlim=(1.2,50),ylim=(-.35,2.1),xlabel='Depth  $κd$',ylabel='Ratio to deep water',
          xticks=[1.5,3,5,10,20,50],xticklabels=['1.5','3','5','10','20','50'])
    a.minorticks_off()
    a.axhline(0,color=hs.SLATE,lw=.65,zorder=0)
    a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=9)
    for i,(y,name) in enumerate(zip(crests,['Deep','10','5','3','2'])):
        curve(b,i,t,y,name if i==0 else f'$κd={name}$',(8*i,32))
    b.set(xlabel='Time  $t$',ylabel='Largest modulus',xlim=(0,16),ylim=(.8,2.9))
    b.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=3,fontsize=9)
    save(f,'depth','The focusing of a long group changes its sign at a relative depth of 1.36 and reaches its strength in deep water slowly. In shallower water the same disturbance focuses later, and at depth two it only oscillates.')
    rows = []
    for x in (1.5,2,3,5,10,20):
        i = np.argmin(abs(q-x))
        rows.append([f'{x:g}',x/2/np.pi,speed[i],dispersion[i],focusing[i],1-1/(x-.25)])
    table('depths',['κd','Wavelengths','Crest speed','Dispersion','Focusing','Rule'],rows,[0,2,3,3,3,3])
    numbers['depthTimes'] = dict(value=t[np.argmax(crests[2])],digits=1)
    numbers['deepTime'] = dict(value=t[np.argmax(crests[0])],digits=1)

def steepening():
    # One unit of the flow of Burgers' equation, with all orders in the steepness.
    e = .3
    n = 512
    x = np.arange(n)*2*np.pi/n
    y = x.copy()
    for _ in range(200):
        y = x + e*np.sin(y)
    surface = np.fft.irfft(1j*np.fft.rfft(e*np.sin(y)), n)
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.75),layout='constrained')
    q = np.linspace(-np.pi,3*np.pi,801)
    a.plot(q,e*np.sin(q),color=hs.WINE,lw=1.3,ls='--',label='Before')
    a.plot(q-e*np.sin(q),e*np.sin(q),color=hs.NAVY,lw=1.6,label='After')
    for p in np.pi*np.array([-.25,.25,.5,.75,1.25,1.5,1.75,2.25]):
        a.plot([p,p-e*np.sin(p)],[e*np.sin(p)]*2,color=hs.INK,lw=1.)
    wave = np.append(np.tile(surface,2),surface[0])
    b.plot(q,e*np.cos(q),color=hs.WINE,lw=1.3,ls='--')
    b.plot(np.arange(2*n+1)*2*np.pi/n-np.pi,np.roll(wave[:-1],n//2)[np.r_[0:2*n,0]],color=hs.NAVY,lw=1.6)
    for ax,name in [(a,'Conjugate field'),(b,'Surface')]:
        ax.set(xlabel='Phase  $θ$',title=name,xticks=[0,np.pi,2*np.pi],xticklabels=['0','$π$','$2π$'],
               xlim=(-.5*np.pi,2.5*np.pi),ylim=(-.36,.40))
    a.set_ylabel('Height times $k$')
    f.legend(*a.get_legend_handles_labels(),loc='outside upper center',ncol=2)
    save(f,'steepening','A sine wave and its image under the change of variables. The conjugate field leans, and the surface gets narrow crests and flat troughs.')


def interaction():
    q = np.linspace(0,1,401)
    s = 1-q*q
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.75),layout='constrained')
    for i,(y,name) in enumerate([(.5*(1-q)*(s**.75+s**.25),'Zakharov'),((1-q)*np.sqrt(s),'Super compact'),(1-q-q*q/2,'Compact')]):
        a.plot(q,y,label=name,lw=1.5,**{k:v for k,v in hs.series(i).items() if k in ('color','ls','linestyle')})
    a.axhline(0,color=hs.SLATE,lw=.65,zorder=0)
    a.set(xlabel='Separation  $q$',ylabel='Strength over $κ^3$',xlim=(0,1),ylim=(-.55,1.05),yticks=[-.5,0,.5,1])
    b.plot(q,np.sqrt(1-q)+np.sqrt(1+q)-2,color=hs.NAVY,lw=1.6)
    b.set(xlabel='Separation  $q$',ylabel='Frequency over $ω$',xlim=(0,1),ylim=(-.62,.02))
    f.get_layout_engine().set(wspace=.08)
    f.legend(*a.get_legend_handles_labels(),loc='outside upper center',ncol=3)
    save(f,'interaction','Three strengths of the interaction against the separation of two waves from the middle one. They agree near zero. The frequency left over by the four waves is negative except at zero.')


def jump():
    z = data('strength')
    names = ['Deep','$κd=5$','$κd=2$','$κd=1.363$','$κd=1$']
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,3.),layout='constrained')
    for i,name in enumerate(names):
        style = hs.series(i)
        a.plot(z[1:,0],z[1:,i+1],label=name,lw=1.5,color=style['color'],ls=style.get('ls',style.get('linestyle','-')))
        if i:
            a.plot(0,z[0,i+1],'o',ms=4.6,mfc='white',mec=style['color'],mew=1.3,clip_on=False,zorder=5)
    a.axhline(0,color=hs.SLATE,lw=.65,zorder=0)
    a.set(xlabel='Separation  $m/κ$',ylabel='Strength over $κ^3$',xlim=(-.012,.6),ylim=(-1.3,2.),xticks=[0,.2,.4,.6],yticks=[-1,0,1,2])
    x = np.linspace(.85,6,600)
    t = np.tanh(x)
    p = 1-t*t
    equal = (9*t**4-10*t*t+9)/(8*t**3)
    c = (t+x*p)/2/t                                 # group speed over ω/κ
    l = p/2/t                                       # change of the frequency with the depth, over ωκ
    near = equal-(1/t+2*c*l+x*l*l)/(x/t-c*c)*1.
    b.plot(x,equal,color=hs.NAVY,lw=1.6,label='Equal waves')
    b.plot(x,near,color=hs.WINE,lw=1.5,ls='--',label='Near neighbours')
    b.axhline(0,color=hs.SLATE,lw=.65,zorder=0)
    b.plot([1.36278275672642]*2,[-1.3,0],color=hs.SLATE,lw=.8,ls=':')
    b.text(1.47,-1.1,'$κd≈1.363$',color=hs.SLATE,fontsize=9)
    b.set(xlabel='Depth  $κd$',xlim=(.85,6),ylim=(-1.3,2.),xticks=[1,2,3,4,5,6],yticks=[-1,0,1,2])
    a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=3,fontsize=9)
    b.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=1,fontsize=9)
    save(f,'jump','Strength of the interaction at several depths against the separation of the waves. Hollow circles at zero stand above the curves. The gap grows as the water gets shallower, and near neighbours change their sign at a depth of approximately 1.363 over the wavenumber.')


def shallow():
    z, w = data('stokes'), data('shape')
    back = data('back')
    numbers['backRate'] = dict(value=back[-1,1]/back[-1,2],digits=3)
    f,(a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.9),layout='constrained')
    a.plot(w[:,0],w[:,1],color=hs.WINE,lw=1.3,ls='--',label='Free wave')
    a.plot(w[:,0],w[:,2],color=hs.NAVY,lw=1.6,label='Surface')
    a.set(xlabel='Position in wavelengths',ylabel='Height times $κ$',xlim=(0,2),ylim=(-.17,.2),xticks=[0,1,2],yticks=[-.1,0,.1,.2])
    a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=9)
    x = np.array([.015,.32])
    b.loglog(x,.3*x*x,color=hs.SLATE,lw=.9,label='$0.3\\,s^2$')
    for i,d in enumerate([1.5,1.,.75]):
        r = z[np.isclose(z[:,0],d)]
        style = {k:v for k,v in hs.series(i).items() if k not in ('ls','linestyle')}
        b.loglog(r[:,2],r[:,4],**style,ls='none',ms=5,label=f'$κd={d:g}$')
    b.set(xlabel='Share $s$ of the second harmonic',ylabel='Error of the rates',xlim=(.015,.32),ylim=(4e-5,3e-2))
    b.set_xticks([.02,.05,.1,.2],['0.02','0.05','0.1','0.2'])
    b.minorticks_off()
    b.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=9)
    save(f,'shallow','A wave in water of the depth one over its wavenumber gets sharp crests and flat troughs. The error of its motion grows with the square of the share of its second harmonic.')
    table('stokes',['κd','κa','Second harmonic','Free wave','Surface'],[[f'{r[0]:g}',f'{r[1]:g}',*map(power,r[2:])] for r in z])


def front():
    x, start, water, dysthe, cubic = data('front').T
    f,ax = plt.subplots(figsize=(hs.WIDTH,2.8),layout='constrained')
    ax.plot(x,start,color=hs.SLATE,lw=1.,ls=(0,(4,2)),label='Start')
    ax.plot(x,water,color=hs.NAVY,lw=1.9,label='Full equations of water')
    for y,i,name in ((dysthe,1,'Dysthe'),(cubic,2,'Schrödinger')):
        style = hs.series(i)
        ax.plot(x,y,color=style['color'],ls=style.get('ls',style.get('linestyle','-')),lw=1.6,label=name)
    ax.set(xlabel='Position in the moving frame (m)',ylabel='Amplitude (m)',xlim=(-600,600),ylim=(0,1.9),xticks=range(-600,601,200),yticks=[0,.5,1,1.5])
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=4,fontsize=9)
    save(f,'front','After a hundred periods the highest wave in the water has run 85 metres ahead of the group speed and the front is steep. The curve of Dysthe lies on that of the water. The curve of Schrödinger is symmetric and too high.')


def beneath():
    x, eta, level, formula, phase, turning, _ = data('beneath').T
    f = plt.figure(figsize=(hs.WIDTH,3.9),layout='constrained')
    grid = f.add_gridspec(2,2,height_ratios=(1,1.45))
    top, a, b = f.add_subplot(grid[0,:]), f.add_subplot(grid[1,0]), f.add_subplot(grid[1,1])
    top.plot(x,eta,color=hs.NAVY,lw=.8)
    top.set(ylabel='Surface (m)',xlim=(-1000,1000),ylim=(-.9,.9),yticks=[-.5,0,.5],xticks=[-1000,-500,0,500,1000])
    a.plot(x,1000*level,color=hs.NAVY,lw=1.7,label='In the water')
    a.plot(x,1000*formula,color=hs.WINE,lw=1.4,ls='--',label='Formula')
    a.set(ylabel='Mean level (mm)',ylim=(-10,4),yticks=[-8,-4,0,4])
    b.plot(x,100*phase,color=hs.NAVY,lw=1.7)
    b.plot(x,100*turning,color=hs.WINE,lw=1.4,ls='--')
    b.set(ylabel='Phase (0.01 rad)',ylim=(-1.5,1.5),yticks=[-1,0,1])
    for ax in (a,b):
        ax.axhline(0,color=hs.SLATE,lw=.65,zorder=0)
        ax.set(xlabel='Position (m)',xlim=(-1000,1000),xticks=[-1000,-500,0,500,1000])
    f.legend(*a.get_legend_handles_labels(),loc='outside upper center',ncol=2)
    save(f,'beneath','Beneath a group the mean level sinks by nine millimetres, and the phase of the crests falls by two hundredths of a radian from the back to the front of the group. The formulas follow both.')


def sidebands():
    z, c = data('sidebands'), data('sidecurves')
    f,axes = plt.subplots(1,2,figsize=(hs.WIDTH,2.9),sharey=True,layout='constrained')
    for ax,depth,title in zip(axes,(np.inf,2.),('Deep water','$κd=2$')):
        r = c[c[:,0]==depth]
        for j,(i,name) in enumerate(((0,'Zakharov'),(1,'Dysthe'),(2,'Schrödinger'))):
            style = hs.series(i)
            ax.plot(r[:,1],1000*r[:,j+2],color=style['color'],ls=style.get('ls',style.get('linestyle','-')),lw=1.5,label=name)
        w = z[(z[:,0]==depth)&(z[:,1]==.1)]
        rate = np.where(w[:,3]<2e-5,0,w[:,3])
        inside = w[:,2]<=.4
        ax.plot(w[inside,2],1000*rate[inside],'o',color=hs.INK,ms=5,mfc='white',mew=1.2,label='Full equations of water',clip_on=False,zorder=5)
        ax.set(xlabel='Separation  $q/κ$',title=title,xlim=(0,.41),ylim=(0,5.6),xticks=[0,.1,.2,.3,.4],yticks=[0,1,2,3,4,5])
    axes[0].set_ylabel('Growth rate over $ω$  (0.001)')
    f.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=4)
    save(f,'sidebands','Growth rates of the neighbours of a wave with the steepness 0.1. On deep water the measured rates rise to 0.004 near a separation of 0.17 and fall to zero before 0.25. The curves of Zakharov and Dysthe follow them. The curve of Schrödinger rises to 0.005 and ends at 0.28.')
    row = z[(z[:,0]==np.inf)&(z[:,1]==.1)&np.isclose(z[:,2],.2)][0]
    for name,value in zip(('rateWater','rateZakharov','rateDysthe','rateSchroedinger'),row[3:]):
        numbers[name] = dict(value=value,digits=5)


def steady():
    x, *w = data('steadyshape').T
    f,axes = plt.subplots(1,2,figsize=(hs.WIDTH,2.7),sharey=True,layout='constrained')
    for ax,start,stop,title in zip(axes,w[::2],w[1::2],('Schrödinger','Dysthe')):
        ax.plot(x,start,color=hs.WINE,lw=1.4,ls='--',label='Start')
        ax.plot(x,stop,color=hs.NAVY,lw=1.7,label='After a hundred periods in the water')
        ax.set(xlabel='Position in the moving frame (m)',title=title,xlim=(-400,400),ylim=(0,1.35),xticks=[-400,-200,0,200,400],yticks=[0,.4,.8,1.2])
    axes[0].set_ylabel('Amplitude (m)')
    f.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=2)
    save(f,'steady','Left, the soliton of Schrödinger has become lower, wider and leans forward after a hundred periods in the water. Right, the group of Dysthe has kept its height and its shape.')
    with (docs/'data'/'steady.csv').open() as file:
        rows = list(csv.reader(file))[2:]
    table('steady',['Equation','Input ε','Peak steepness','Change','Faster by'],
          [[name, f'{float(e):g}', f'{float(peak):.4f}', f'{100*float(change):.2g} %',
            f'{100*float(extra):.2g} %'] for name, e, peak, change, extra in rows])


def surface():
    table('surface',['Slope','Free','Two','Three','Whole','κd = 2','κd = 1'],
          [[f'{r[0]:.2f}',*map(power,[r[1],r[2],r[3],r[4],r[6],r[8]])] for r in data('surface')])


def methods():
    def rows(key):
        with (docs/'data'/(key+'.csv')).open() as f:
            return list(csv.reader(f))[2:]

    calls = []
    for method, i in zip(('Generalised', 'Plain', 'Exponential', 'Verner'), range(2,10,2)):
        row = [method]
        for values in rows('trials'):
            if values[i]:
                row += [int(values[i]), power(float(values[i+1]))]
            else:
                row += ['No', 'No']
        calls.append(row)
    table('calls',['Method','Focus','Error','Tight','Error','Sea','Error'],calls)
    table('close',['Carrier','Gap','Amplitude','Direct','Factored'],
          [[('10' + f'{np.log10(v):.0f}'.translate(superscript)) if i < 3 else power(v, 4)
            for i,v in enumerate(row)] for row in data('pairs')])
    for name,x in rows('examples'):
        value = float(x)
        numbers[name] = dict(value=power(value) if value < .001 else value,digits=5)


methods()
growth()
focus()
breather()
balances()
spectra()
packet()
depth()
steepening()
jump()
shallow()
front()
beneath()
sidebands()
steady()
interaction()
surface()
comparisons(data, table, power)
(docs/'numbers.json').write_text(json.dumps(numbers,indent=2,ensure_ascii=False)+'\n')
