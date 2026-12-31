import glob, re, sys
import h5py, numpy as np
run = sys.argv[1]
fs = sorted(glob.glob(f"{run}/analysis/*.h5"), key=lambda p: int(re.search(r"_s(\d+)", p)[1]))
print(len(fs), "analysis files; first", fs[0].rsplit("/", 1)[1], "last", fs[-1].rsplit("/", 1)[1])
with h5py.File(fs[-1], "r") as f:
    def walk(name, obj):
        if isinstance(obj, h5py.Dataset) and name.startswith("scales"):
            print(f"  {name} {obj.shape}")
    f.visititems(walk)
    for k, d in f["tasks"].items():
        scl = [[s.name for s in d.dims[i].values()] for i in range(d.ndim)]
        print(f"  tasks/{k:12s} {str(d.shape):22s} dims {scl}")
    t = f["scales/sim_time"][:]
    print("sim_time", t[0], t[-1], "writes", t.size, "first steps", np.round(np.diff(t)[:3], 6))
    g = lambda k, n: np.asarray(f["tasks"][k][-n:], float)
    Ra, Pr = float(g("Ra", 1).ravel()[0]), float(g("Pr", 1).ravel()[0])
    n = min(500, t.size)
    wT, K = g("avg_wT", n).mean(), g("avg_K", n).mean()
    print(f"Ra {Ra:.4g} Pr {Pr:.4g}; mean over last {n} writes:")
    print(f"  avg_wT {wT:.6g}: 1+sqrt(Ra Pr) wT = {1 + np.sqrt(Ra * Pr) * wT:.5g}; 1+wT = {1 + wT:.5g}")
    print(f"  avg_K {K:.6g}: sqrt(Ra/Pr K) = {np.sqrt(Ra / Pr * K):.5g}; sqrt(2 Ra/Pr K) = {np.sqrt(2 * Ra / Pr * K):.5g}")
    prof = {k: g(k, n).mean(axis=0).ravel() for k in ("avg_T", "avg_u_sq", "avg_v_sq", "avg_w_sq", "h_avg_K") if k in f["tasks"]}
    d = f["tasks"]["avg_T"]
    z = None
    for i in range(d.ndim):
        for s in d.dims[i].values():
            if s.size == prof["avg_T"].size and s.size > 1:
                z = np.asarray(s[:], float)
    if z is None:
        print("  no z scale attached to avg_T; scales with that length:",
              [k for k in f["scales"] if getattr(f["scales"][k], "size", 0) == prof["avg_T"].size])
    else:
        o = np.argsort(z); z = z[o]; prof = {k: v[o] for k, v in prof.items()}
        print(f"  z: {z.size} points, {z[0]:.6g} .. {z[-1]:.6g}")
        from numpy.polynomial import Chebyshev
        lo, hi = 0.0, 1.0
        if z.min() < -0.1:
            lo, hi = -0.5, 0.5
        c = Chebyshev.fit(z, prof["avg_T"], deg=z.size - 1, domain=[lo, hi])
        gb, gt = np.abs(c.deriv()(np.array([lo, hi])))
        print(f"  avg_T at the end nodes {prof['avg_T'][0]:.5g}, {prof['avg_T'][-1]:.5g}; |dT/dz| at the walls {gb:.5g}, {gt:.5g}")
        if "h_avg_K" in prof:
            s = prof["avg_u_sq"] + prof["avg_v_sq"] + prof["avg_w_sq"]
            print(f"  h_avg_K / (u²+v²+w²) at mid-height: {prof['h_avg_K'][z.size // 2] / s[z.size // 2]:.4g}")
            cK = Chebyshev.fit(z, prof["h_avg_K"], deg=z.size - 1, domain=[lo, hi]).integ()
            print(f"  z-average of h_avg_K {(cK(hi) - cK(lo)) / (hi - lo):.6g} vs avg_K {K:.6g}")