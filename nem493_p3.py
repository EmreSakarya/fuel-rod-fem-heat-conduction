import numpy as np

# --- veriler ---
Rf = 4.096e-3
tgap = 0.084e-3
tcl = 0.57e-3
Rci = Rf + tgap
Rco = Rci + tcl

kf = 2.163
kc = 13.85
hgap = 5700.0
hcool = 34000.0
q3 = 847e6
Tco = 365.4   
Tb = 321.4    


# Finite eleman çözümü
def fem(Nf, Nc, case):
    r = np.concatenate((np.linspace(0, Rf, Nf + 1), np.linspace(Rci, Rco, Nc + 1)))
    N = len(r)
    K = np.zeros((N, N))
    F = np.zeros(N)
    Q = np.zeros(N)

    # eleman döngüsü: yakıt, gap ve zarf
    for e in range(N - 1):
        rA = r[e]
        rB = r[e + 1]
        h = rB - rA
        if e < Nf:
            k = 2 * np.pi * kf * (rA + rB) / 2 / h
            f1 = 2 * np.pi * q3 * h * (2 * rA + rB) / 6
            f2 = 2 * np.pi * q3 * h * (rA + 2 * rB) / 6
        elif e == Nf:
            # sadecegap tek eleman
            k = 2 * np.pi * Rf * hgap
            f1 = 0
            f2 = 0
        else:
            k = 2 * np.pi * kc * (rA + rB) / 2 / h
            f1 = 0
            f2 = 0
        K[e, e] += k
        K[e, e + 1] -= k
        K[e + 1, e] -= k
        K[e + 1, e + 1] += k
        F[e] += f1
        F[e + 1] += f2

    # boundary condition
    if case == 1:
        T = np.zeros(N)
        T[-1] = Tco
        T[:-1] = np.linalg.solve(K[:-1, :-1], F[:-1] - K[:-1, -1] * Tco)
        Q[-1] = np.dot(K[-1, :], T) - F[-1]
    else:
        # K ve Q
        K[-1, -1] += 2 * np.pi * Rco * hcool
        Q[-1] = 2 * np.pi * Rco * hcool * Tb
        T = np.linalg.solve(K, F + Q)

    return r, K, F, Q, T


#### analitik çözüm
def exact(r, case):
    if case == 1:
        Ts = Tco
    else:
        Ts = Tb + q3 * Rf**2 / (2 * Rco * hcool)
    Tci = Ts + q3 * Rf**2 / (2 * kc) * np.log(Rco / Rci)
    Tfs = Tci + q3 * Rf / (2 * hgap)
    T = np.zeros(len(r))
    for i in range(len(r)):
        if r[i] <= Rf:
            T[i] = Tfs + q3 * (Rf**2 - r[i]**2) / (4 * kf)
        else:
            T[i] = Ts + q3 * Rf**2 / (2 * kc) * np.log(Rco / r[i])
    return T


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True, linewidth=200)

    # sıcaklık düşüşleri analitik
    ql = q3 * np.pi * Rf**2
    print("Rci =", Rci * 1e3, "mm   Rco =", Rco * 1e3, "mm")
    print("q' =", ql, "W/m")
    print("dT fuel =", q3 * Rf**2 / (4 * kf))
    print("dT gap  =", q3 * Rf / (2 * hgap))
    print("dT clad =", ql / (2 * np.pi * kc) * np.log(Rco / Rci))
    print("dT film =", ql / (2 * np.pi * Rco * hcool))
    print("dT gap with Rci =", ql / (2 * np.pi * Rci * hgap))
    print("Tco for case 2 =", Tb + q3 * Rf**2 / (2 * Rco * hcool))

    # 4 yakıt ve 2 zarf elemanı -> matrisler ve tablo
    Nf = 4
    Nc = 2
    for case in [1, 2]:
        r, K, F, Q, T = fem(Nf, Nc, case)
        Tex = exact(r, case)
        err = abs(T - Tex)
        pct = err / Tex * 100

        print("\n---------- CASE", case, "----------")
        print("K =")
        print(K)
        print("f =", F)
        print("Q =", Q)
        print("T =", T)

        print("\nnode  r[mm]   T_FEM      T_exact    abs_err    pct_err")
        for i in range(len(r)):
            print(f"{i+1:3d} {r[i]*1e3:7.3f} {T[i]:10.4f} {Tex[i]:10.4f} {err[i]:10.4f} {pct[i]:9.4f}")

        # enerji dengesi
        print("sum f =", sum(F))
        if case == 1:
            print("heat out =", -Q[-1])
            print("cond(K) =", np.linalg.cond(K[:-1, :-1]))
        else:
            print("heat out =", 2 * np.pi * Rco * hcool * (T[-1] - Tb))
            print("cond(K) =", np.linalg.cond(K))
        print("heat out from last element gradient =", 2 * np.pi * Rco * kc * (T[-2] - T[-1]) / (r[-1] - r[-2]))

    # mesh
    print("\nMESH REFINEMENT")
    for case in [1, 2]:
        print("case", case)
        print(" Nf  Nc   h_f[mm]   T_center    err_center   pct      order   err_Rci")
        old = 0
        for Nf in [2, 4, 8, 16, 32, 64, 128]:
            Nc = Nf // 2
            r, K, F, Q, T = fem(Nf, Nc, case)
            Tex = exact(r, case)
            e0 = abs(T[0] - Tex[0])
            eci = abs(T[Nf + 1] - Tex[Nf + 1])
            if old == 0:
                order = 0
            else:
                order = np.log(old / e0) / np.log(2)
            print(f"{Nf:3d} {Nc:3d} {Rf/Nf*1e3:9.4f} {T[0]:10.4f} {e0:10.4f} {e0/Tex[0]*100:8.4f} {order:7.3f} {eci:10.3e}")
            old = e0
