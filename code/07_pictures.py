"""The two pictures of question 7: 07_mouth.png (the flow for equal resistivities, and the current density across the mouth) and 07_curve.png (n against rho'/rho).
Uses 07_end_correction.py for the trial currents.  Claude Opus 5.6 (Anthropic), 24 December 2026. CC0."""
import importlib, subprocess, sys
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.special import jv, jn_zeros, gamma
sys.path.insert(0, '.')
for f in ('Regular', 'Italic'): fm.fontManager.addfont(subprocess.run(['kpsewhich', 'EBGaramond-%s.otf' % f], capture_output=True, text=True).stdout.strip())
plt.rcParams.update({'font.family': 'EB Garamond', 'mathtext.fontset': 'custom', 'mathtext.rm': 'EB Garamond', 'mathtext.it': 'EB Garamond:italic', 'font.size': 9, 'axes.linewidth': .5, 'xtick.major.width': .5, 'ytick.major.width': .5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5})
INK, G, LG = '#781e16', '#555555', '#b8b8b8'
E = importlib.import_module('07_end_correction'); n1, co = E.solve(1, 6); mu = np.array([float(x) for x in E.exponents(1, 6)]); co = np.array([float(c) for c in co]); a = mu + 1
J = lambda r: sum(c*(m + 1)/np.pi*(1 - r*r)**m for c, m in zip(co, mu))
def j(k): return sum(c*2**(b - 1)*gamma(b)*b/np.pi*jv(b, k)/k**b for c, b in zip(co, a))
al = jn_zeros(1, 400); am = 2*j(al)/jv(0, al)**2
h = .02; k = np.arange(h/2, 160, h); jk = j(k)
r = np.linspace(0, 2.6, 261); zc = -np.linspace(0, 1.6, 161)[::-1]; zh = np.linspace(0, 1.7, 171); rc = r[r <= 1.0001]
Pc = np.array([rc**2 + 2*np.pi*rc*((am/al*np.exp(al*z))[:, None]*jv(1, np.outer(al, rc))).sum(0) for z in zc])
Vc = np.array([float(n1)/np.pi - z/np.pi - ((am/al*np.exp(al*z))[:, None]*jv(0, np.outer(al, rc))).sum(0) for z in zc])
J1, J0 = jv(1, np.outer(k, r)), jv(0, np.outer(k, r))
Ph = np.array([2*np.pi*r*h*((jk*np.exp(-k*z))[:, None]*J1).sum(0) for z in zh]); Vh = np.array([h*((jk*np.exp(-k*z))[:, None]*J0).sum(0) for z in zh])
print('n(1) =', float(n1), ' jump of the potential across the mouth at r = 0, .5, .9:', [round(float(Vc[-1][i] - Vh[0][i]), 4) for i in (0, 50, 90)], ' flow through the mouth', Pc[-1][-1], Ph[0][100])
fig, (A, B) = plt.subplots(1, 2, figsize=(7.05, 2.55), gridspec_kw={'width_ratios': [1.45, 1], 'wspace': .16})
lv = np.arange(.1, 1, .1)
for s in (1, -1):
    A.contour(zc, s*rc, Pc.T, levels=lv, colors=INK, linewidths=.8); A.contour(zh, s*r, Ph.T, levels=lv, colors=INK, linewidths=.8)
    A.contour(zc, s*rc, Vc.T, levels=np.arange(.05, 1.2, .05), colors=LG, linewidths=.6, linestyles='solid'); A.contour(zh, s*r, Vh.T, levels=np.arange(.05, 1.2, .05), colors=LG, linewidths=.6, linestyles='solid')
    A.fill_between([-1.6, 0], [s*1.0]*2, [s*1.75]*2, color='#e9e6e1', lw=0); A.plot([-1.6, 0, 0], [s, s, s*1.75], color='black', lw=1.1)
A.plot([0, 0], [-1, 1], color='black', lw=.7, ls=(0, (2, 2))); A.set_xlim(-1.6, 1.7); A.set_ylim(-1.55, 1.55); A.set_aspect('equal'); A.axis('off')
A.text(-1.52, 1.22, 'insulator', color=G); A.text(-1.52, -.06, 'wire, ρ', bbox=dict(fc='white', ec='none', pad=1)); A.text(.93, -.06, 'electrode, ρ′', bbox=dict(fc='white', ec='none', pad=1))
x = np.linspace(0, .9995, 900); u = np.pi
B.plot(x, .5/np.sqrt(1 - x*x), color=G, lw=1.1, ls=(0, (5, 2))); B.plot(x, 0*x + 1, color=G, lw=1.1, ls=(0, (1.2, 1.6))); B.plot(x, u*J(x), color=INK, lw=1.8)
B.set_xlim(0, 1); B.set_ylim(0, 2.6); B.set_xticks([0, .5, 1]); B.set_yticks([0, 1, 2]); B.spines[['top', 'right']].set_visible(False)
B.set_xlabel(r'distance from the axis, $r/a$', labelpad=1); B.set_title('current density through the mouth (mean 1)', fontsize=9, pad=5)
B.text(.05, 1.06, 'uniform (art. 309)', color=G, va='bottom'); B.text(.05, .47, 'thin conducting disk (art. 308)', color=G, va='top'); B.annotate('true, for ρ′ = ρ', (.955, u*J(.955)), (.42, 1.6), color=INK, va='center', arrowprops=dict(arrowstyle='-', color=INK, lw=.5))
fig.savefig('07_mouth.png', dpi=500, bbox_inches='tight', pad_inches=.02)
T = [(.01, .84834900374526), (.1, .84436353785189), (.25, .83875740071960), (.5, .83149203781383), (1, .82167423639960), (2, .81088286919650), (4, .80140176383397), (10, .79297060993492), (100, .78624951562608)]     # from 07_end_correction.py
ka, b = 8/(3*np.pi) - np.pi/4, .0863321464426357; s = np.logspace(-2, 2, 300)
fig, A = plt.subplots(figsize=(3.35, 1.95)); A.fill_between(s, np.pi/4 + ka/(1 + s), np.pi/4 + ka/(1 + ka/b*s), color='#e8d3cf', lw=0)
from scipy.interpolate import CubicSpline                                      # n = pi/4 + kappa/(1 + c s) with a slowly varying c between .735 and 1
c = CubicSpline([np.log(p) for p, q in T], [(ka/(q - np.pi/4) - 1)/p for p, q in T]); print('c =', c(np.log([p for p, q in T])).round(4))
A.plot(s, np.pi/4 + ka/(1 + c(np.log(s))*s), color=INK, lw=1.6)
for y, t, va in ((8/(3*np.pi), r'$8/3\pi$, art. 309', 'bottom'), (np.pi/4, r'$\pi/4$, art. 308', 'top')): A.axhline(y, color=G, lw=.7, ls=(0, (4, 2))); A.text(.011 if va == 'top' else 90, y + (.0015 if va == 'bottom' else -.0015), t, color=G, va=va, ha='left' if va == 'top' else 'right')
A.plot([1], [.821674], 'o', color=INK, ms=4.5, mec='white', mew=.8); A.annotate(r'$n(1)=0.82167\ldots$', (1, .821674), (1.7, .8255), color=INK)
A.set_xscale('log'); A.set_xlim(.01, 100); A.set_ylim(.776, .857); A.set_yticks([.78, .80, .82, .84]); A.set_xticks([.01, .1, 1, 10, 100]); A.set_xticklabels(['0.01', '0.1', '1', '10', '100']); A.minorticks_off(); A.spines[['top', 'right']].set_visible(False)
A.set_xlabel('s = ρ′/ρ', labelpad=1)
fig.savefig('07_curve.png', dpi=500, bbox_inches='tight', pad_inches=.02)
