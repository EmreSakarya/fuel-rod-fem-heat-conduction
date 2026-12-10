import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from nem493_p3 import fem, exact, Rf, Rci, Rco

plt.rcParams["font.family"] = "serif"
plt.rcParams["font.size"] = 10

rf = np.linspace(0, Rf, 300)
rc = np.linspace(Rci, Rco, 100)
r1, K1, F1, Q1, T1 = fem(4, 2, 1)
r2, K2, F2, Q2, T2 = fem(4, 2, 2)
r3, K3, F3, Q3, T3 = fem(16, 8, 1)

plt.figure(figsize=(6.3, 4.0))
plt.axvspan(Rf * 1e3, Rci * 1e3, color="0.85", lw=0, label="gap")
plt.axvspan(Rci * 1e3, Rco * 1e3, color="0.93", lw=0)
plt.plot(rf * 1e3, exact(rf, 1), color="#222222", lw=1.6, label="exact")
plt.plot(rc * 1e3, exact(rc, 1), color="#222222", lw=1.6)
plt.plot([Rf * 1e3, Rci * 1e3], exact(np.array([Rf, Rci]), 1), color="#222222", lw=1.0, ls=":")
plt.plot(r3 * 1e3, T3, ls="none", marker=".", ms=5, color="#2e8b57", label="FEM, Case 1 (16 + 8 elements)")
plt.plot(r1 * 1e3, T1, ls="none", marker="o", mfc="none", ms=7, color="#c8102e", label="FEM, Case 1 (4 + 2 elements)")
plt.plot(r2 * 1e3, T2, ls="none", marker="x", ms=6, color="#1f5fa8", label="FEM, Case 2 (4 + 2 elements)")
plt.xlabel("r (mm)")
plt.ylabel(r"T ($^\circ$C)")
plt.xlim(0, Rco * 1e3 * 1.01)
plt.text(2.0, 600, "fuel", ha="center")
plt.text((Rci + Rco) / 2 * 1e3, 1250, "clad", ha="center", rotation=90)
plt.grid(alpha=0.3)
plt.legend(loc="upper right", fontsize=8.5, framealpha=0.95)
plt.savefig("figures/fig_profile.png", dpi=300, bbox_inches="tight")
plt.close()

plt.figure(figsize=(6.3, 3.8))
meshes = [(4, 2, "#c8102e", "o"), (8, 4, "#1f5fa8", "s"), (16, 8, "#2e8b57", "^"), (32, 16, "0.35", "d")]
for Nf, Nc, col, mk in meshes:
    r, K, F, Q, T = fem(Nf, Nc, 1)
    e = abs(T - exact(r, 1))
    plt.semilogy(r[:-1] * 1e3, e[:-1], marker=mk, ms=4, lw=1, color=col, label=f"{Nf} + {Nc} elements")
plt.axvspan(Rf * 1e3, Rci * 1e3, color="0.85", lw=0)
plt.xlabel("r (mm)")
plt.ylabel(r"$|T_{FEM}-T_{exact}|$ (K)")
plt.grid(alpha=0.3)
plt.legend(fontsize=8.5)
plt.savefig("figures/fig_error_r.png", dpi=300, bbox_inches="tight")
plt.close()

Nlist = [2, 4, 8, 16, 32, 64, 128]
h = []
e0 = []
for Nf in Nlist:
    r, K, F, Q, T = fem(Nf, Nf // 2, 1)
    h.append(Rf / Nf * 1e3)
    e0.append(abs(T[0] - exact(r, 1)[0]))
h = np.array(h)
e0 = np.array(e0)

plt.figure(figsize=(5.4, 3.8))
plt.loglog(h, e0, "o-", color="#c8102e", label="center-line error (FEM)")
plt.loglog(h, e0[-1] * (h / h[-1])**2, "--", color="0.4", lw=1, label="slope 2 through finest point")
plt.xlabel(r"fuel element size $h_f$ (mm)")
plt.ylabel(r"$|T_{FEM}-T_{exact}|$ at $r=0$ (K)")
plt.grid(alpha=0.3)
plt.legend(fontsize=8.5)
plt.savefig("figures/fig_convergence.png", dpi=300, bbox_inches="tight")
plt.close()
