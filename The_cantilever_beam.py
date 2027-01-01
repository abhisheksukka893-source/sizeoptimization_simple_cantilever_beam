import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
from scipy.integrate import quad

L      = 1000
b      = 20
E      = 70e3
P      = 1000
h_min  = 10
h_max  = 100
V0     = ((h_max+h_min)/2)*L*b
print(f"V0 = {V0: .4f} cubic millimeter")

x_pts  = np.linspace(0, L, 8)
x_grid = np.linspace(0, L, 200)
h_pts  = h_min + ((h_max-h_min)/L)*x_pts

def spline(z):
    return CubicSpline(x_pts, z)

def strain_energy(z):
    s = spline(z)
    integrand = lambda x: (6*(P**2)*(x**2))/(E*b*s(x)**3)
    return quad(integrand, 0, L)[0]

def volume(z):
    s = spline(z)
    return quad(lambda x: s(x)*b, 0, L)[0]

print("taper  :", strain_energy(h_pts), volume(h_pts))
print("uniform 55 mm:", strain_energy(np.full(8, 55.0)), volume(np.full(8, 55.0)))

x0 = np.full(8, 50.0)
U0 = strain_energy(x0)

cons = ({'type': 'ineq', 'fun': lambda z: (V0 - volume(z)) / V0},
        {'type': 'ineq', 'fun': lambda z: spline(z)(x_grid) - 0.1})
bnds = [(h_min, h_max)] * 8

res = minimize(lambda z: strain_energy(z)/U0, x0, method="SLSQP",
               bounds=bnds, constraints=cons,
               options={"maxiter": 500, "ftol": 1e-12})

z_opt = res.x
print(res.success, res.message, "iterations:", res.nit)
print("optimal heights (mm):", np.round(z_opt, 2))
print(f"minimum strain energy = {res.fun*U0:.4f} N.mm")

# ---------- plot ----------
from matplotlib.patches import Rectangle

h  = spline(z_opt)(x_grid)          # optimal depth along the beam
xp = L - x_grid                     # wall on the left, free tip on the right
order = np.argsort(xp)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7.5),
                               gridspec_kw={"height_ratios": [1.1, 1]})

# top: side view of the beam, symmetric about the neutral axis
ax1.add_patch(Rectangle((-60, -110), 60, 220, facecolor="#9a9a9a", edgecolor="none", hatch="////"))
ax1.fill_between(xp[order], -h[order]/2, h[order]/2, color="#8fb8de", edgecolor="#1f4e79", linewidth=1.6)
ax1.annotate("", xy=(L, h[0]/2), xytext=(L, h[0]/2 + 75),
             arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=2.2))
ax1.text(L-10, h[0]/2 + 82, "P = 1000 N", color="#c0392b", ha="right", fontsize=11)
ax1.set_xlim(-70, L+40); ax1.set_ylim(-140, 150)
ax1.set_aspect("equal"); ax1.axis("off")
ax1.set_title("Optimised cantilever beam (side view, true scale)")

# bottom: depth profile against the other designs
ax2.plot(x_grid, spline(np.full(8, 55.0))(x_grid), ":",  color="#888", label="uniform 55 mm")
ax2.plot(x_grid, spline(h_pts)(x_grid),             "--", color="#d98c2b", label="straight taper")
ax2.plot(x_grid, h, color="#1f4e79", lw=2.4, label="optimised")
ax2.plot(x_pts, z_opt, "o", color="#1f4e79")
ax2.axhline(h_min, color="#c0392b", lw=0.8, ls="-.", label="h_min")
ax2.set_xlabel("x from the free end (mm)"); ax2.set_ylabel("depth h (mm)")
ax2.legend(); ax2.grid(alpha=0.25)

plt.tight_layout()

plt.show()